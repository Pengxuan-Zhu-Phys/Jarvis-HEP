"""Opt-in file-pair commands and Worker-local Python Calculators."""

from __future__ import annotations

import importlib
import importlib.util
import json
from pathlib import Path
import shlex
import tempfile
import time


def validate_execution(execution, module):
    """Validate both loaded YAML and direct Python Calculator configurations."""
    batch = execution.get("batch_size")
    callback = execution.get("python_callable")
    commands = execution.get("commands") or []
    if batch is None and callback is None:
        if "@BatchFiles" in str(commands):
            raise ValueError("@BatchFiles requires execution.batch_size")
        return
    if execution.get("clean_outputs"):
        raise ValueError("File-pair and Python Calculators use fresh private outputs")
    for direction in ("input", "output"):
        entries = execution.get(direction)
        if (not isinstance(entries, list) or len(entries) != 1 or not isinstance(entries[0], dict)
                or entries[0].get("type") != "JSON"):
            raise ValueError(f"Provide exactly one JSON {direction} for this execution mode")
    if callback is not None:
        if batch is not None or commands or module.get("timeout") or module.get("env_setup"):
            raise ValueError("python_callable cannot use batch_size, commands, timeout or env_setup")
        source, _, function = str(callback).rpartition(":")
        if not source or not function.isidentifier():
            raise ValueError("Use python_callable: 'package.module:function' or '&J/path.py:function'")
        return
    if type(batch) is not int or not 2 <= batch <= 64:
        raise ValueError("execution.batch_size must be an integer from 2 to 64")
    if (not isinstance(commands, list) or len(commands) != 1 or not isinstance(commands[0], str)
            or commands[0].count("@BatchFiles") != 1
            or not commands[0].endswith(" @BatchFiles")):
        raise ValueError("Provide one execution command ending in an unquoted @BatchFiles")
    if any(token in str([commands, execution.get("path"), module.get("path"), module.get("initialization")])
           for token in ("@SampleID", "@Sdir")):
        raise ValueError("Batch commands and working directories must be shared across the batch")


def clean_outputs(module):
    """Unlink only declared output files inside the current pack or sample."""
    roots = [Path(module.shadow_runtime_path()).resolve()]
    if module.sample_info.get("save_dir"):
        roots.append(Path(module.sample_info["save_dir"]).resolve())
    def resolve(spec):
        raw = Path(module._resolve_runtime_tokens(spec["path"], stage="execution", field="path"))
        return raw.parent.resolve() / raw.name

    inputs = {resolve(spec) for spec in module.input_specs}
    outputs = [resolve(spec) for spec in module.output_specs]
    for path in outputs:
        if not any(path.parent.is_relative_to(root) for root in roots):
            raise ValueError(f"clean_outputs refuses a path outside the Calculator or sample: {path}")
        if path in inputs or (not path.is_symlink() and path.exists() and not path.is_file()):
            raise ValueError(f"clean_outputs requires a separate output file: {path}")
    for path in outputs:
        path.unlink(missing_ok=True)


def _load_callback(spec):
    source, function = spec.rsplit(":", 1)
    if source.endswith(".py"):
        path = Path(source).resolve(strict=True)
        definition = importlib.util.spec_from_file_location(f"_jarvis_{path.stem}", path)
        module = importlib.util.module_from_spec(definition)
        definition.loader.exec_module(module)
    else:
        module = importlib.import_module(source)
    callback = getattr(module, function)
    if not callable(callback):
        raise TypeError(f"{spec} is not callable")
    return callback


def _run_python(module, pair):
    """The trusted function receives a fresh JSON object and returns one."""
    if module._python_callback is None:
        module._python_callback = _load_callback(module.execution["python_callable"])
    source, target = pair
    result = module._python_callback(json.loads(source.read_text(encoding="utf-8")))
    if not isinstance(result, dict):
        raise TypeError("python_callable must return a JSON object")
    target.write_text(json.dumps(result, allow_nan=False), encoding="utf-8")


def _run_pairs(module, entries, deadline):
    from jarvishep2.calculators.calculator import CalculatorPointError, CalculatorTimeout

    staged = module._preparer.stage_command(module.commands_template[0], stage="execution")
    # Quote the generated paths only after the normal command expansion.
    staged["cmd"] = staged["cmd"].removesuffix("@BatchFiles") + shlex.join(
        str(path) for _, pair in entries for path in pair
    )
    try:
        remaining = deadline - time.monotonic() if deadline is not None else None
        if remaining is not None and remaining <= 0:
            raise CalculatorTimeout(f"Calculator execution timed out after {module.timeout:g}s for {module.name}")
        module._run_command(staged, stage="execution", command_index=module._next_command_index(),
                            timeout_sec=remaining)
    except CalculatorPointError as exc:
        if len(entries) == 1 or isinstance(exc, CalculatorTimeout):
            return {index: exc for index, _ in entries}
        # A nonzero exit gives no per-point completion guarantee. Retry each
        # independent pair once in isolation and never accept a partial output.
        errors = {}
        for index, pair in entries:
            pair[1].unlink(missing_ok=True)
            errors.update(_run_pairs(module, [(index, pair)], deadline))
        return errors
    return {}


def execute_files(module, infos):
    """Hold one pack until every result is copied to its own Sample directory."""
    from jarvishep2.calculators.calculator import CalculatorPointError

    def bind(info):
        module.close_sample_logger()
        module.sample_info = dict(info)
        module.update_sample_logger(info, announce=False)

    deadline = time.monotonic() + module.timeout if module.timeout is not None else None
    results = [None] * len(infos)
    ready = []
    try:
        with tempfile.TemporaryDirectory(prefix="jarvis-pairs-") as scratch:
            for index, info in enumerate(infos):
                bind(info)
                folder = Path(scratch) / str(index)
                folder.mkdir()
                pair = (folder / "input.json", folder / "output.json")
                data = dict(info.get("observables") or info.get("params") or {})
                try:
                    results[index] = module.load_input(data, private_path=str(pair[0]))
                except (ValueError, KeyError, ArithmeticError) as exc:
                    results[index] = CalculatorPointError(str(exc))
                    continue
                ready.append((index, pair))
            if not ready:
                return results
            bind(infos[ready[0][0]])
            if "python_callable" in module.execution:
                try:
                    _run_python(module, ready[0][1])
                except Exception as exc:
                    raise CalculatorPointError(f"{module.name} Python Calculator failed: {exc}") from exc
                errors = {}
            else:
                errors = _run_pairs(module, ready, deadline)
            for index, pair in ready:
                if index in errors:
                    results[index] = errors[index]
                    continue
                bind(infos[index])
                try:
                    results[index].update(module.read_output(private_path=str(pair[1])))
                except CalculatorPointError as exc:
                    results[index] = exc
            return results
    finally:
        module.close_sample_logger()
        module.sample_info = {}
