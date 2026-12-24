"""Declared sample inputs and outputs shared by scheduling and flowchart rendering."""

from __future__ import annotations

import ast
from collections.abc import Mapping, Sequence
from functools import lru_cache
from typing import Any

from jarvishep2.variable_names import is_expression_constant


def _unique_names(values: Any) -> list[str]:
    seen: set[str] = set()
    ordered: list[str] = []
    for value in values or []:
        text = str(value)
        if not text or text in seen:
            continue
        seen.add(text)
        ordered.append(text)
    return ordered


@lru_cache(maxsize=512)
def expression_free_names(expression: str) -> tuple[str, ...]:
    """Best-effort free-symbol names (V1 Dump ``inc`` semantics)."""
    text = str(expression or "").strip()
    if not text:
        return ()
    # Qualified Operas calls/constants are namespaces, not sample inputs.
    # Declared sample names can also coincide with SymPy builtins (e.g. beta).
    try:
        tree = ast.parse(text, mode="eval")
    except SyntaxError:
        from jarvishep2.expression import ExpressionContext

        try:
            return ExpressionContext().compile(text).variable_names
        except Exception:
            return ()  # The expression validator reports invalid syntax.
    excluded = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            excluded.update(ast.walk(node.func))
        elif isinstance(node, ast.Attribute):
            excluded.update(ast.walk(node))
    return tuple(dict.fromkeys(
        node.id for node in ast.walk(tree)
        if isinstance(node, ast.Name) and node not in excluded
        and not is_expression_constant(node.id)
    ))


def _input_source_names(spec: Any, *, file_input: bool, unit_inputs: bool) -> list[str]:
    """Names of upstream variables that feed this input port (V1 parity).

    For Operas/calculator ports like ``{name: x, expression: "xx * Pi"}``, the
    **port** is ``x`` but the **sources** are free symbols of the expression
    (``xx``), not the port name. Falling back to ``name`` wrongly invents
    ``var::x`` and disconnects ``var::xx`` (see EggBox_Bridson_05 vs V2).
    """
    source_names: list[str] = []
    if isinstance(spec, str):
        return [str(spec)]
    if not isinstance(spec, Mapping):
        return [str(spec)]

    if "expression" in spec:
        return list(expression_free_names(str(spec["expression"])))
    if not file_input:
        entry = str(spec.get("entry", spec.get("name", "")))
        if unit_inputs and entry.startswith("/"):
            return [entry.split("/")[1].replace("~1", "/").replace("~0", "~")]
        return [entry.split(".")[0]] if entry else []

    def read_variable(var: Any) -> None:
        if isinstance(var, str):
            source_names.append(var)
        elif isinstance(var, Mapping):
            if "inc" in var:
                source_names.extend(var.get("inc") or [])
            elif "expression" in var:
                source_names.extend(expression_free_names(str(var["expression"])))
            elif "value" not in var and var.get("name"):
                source_names.append(str(var["name"]))

    variables = spec.get("variables") or []
    for var in variables.values() if isinstance(variables, Mapping) else variables:
        read_variable(var)
    for action in spec.get("actions") or []:
        if not isinstance(action, Mapping):
            continue
        if str(action.get("type", "")).strip().casefold() == "file" and action.get("source"):
            source_names.append(str(action["source"]))
        for var in action.get("variables") or []:
            read_variable(var)
    source_names.extend(spec.get("_inc") or [])
    return _unique_names(source_names)


def _output_produced_names(spec: Any) -> list[str]:
    output_names: list[str] = []
    if isinstance(spec, str):
        return [str(spec)]
    if not isinstance(spec, Mapping):
        return [str(spec)]

    variables = spec.get("variables")
    if isinstance(variables, Mapping):
        output_names.extend(str(key) for key in variables.keys())
    elif isinstance(variables, list):
        for item in variables:
            if isinstance(item, Mapping) and item.get("name"):
                output_names.append(str(item["name"]))
            elif isinstance(item, str):
                output_names.append(str(item))

    if not output_names and spec.get("name"):
        output_names.append(str(spec["name"]))
    return _unique_names(output_names)


def _spec_is_file(spec: Any, module_type: str, *, direction: str) -> bool:
    if isinstance(spec, str) or not isinstance(spec, Mapping):
        return False
    spec_type = str(spec.get("type", "") or "").strip().lower()
    if spec.get("path"):
        return True
    if spec_type in {"file", "slha", "xslha", "json", "csv", "tsv", "dat", "wolfram"}:
        return True
    if direction == "input":
        return (
            module_type == "Calculator"
            and bool(spec.get("variables") or spec.get("actions"))
            and not spec.get("expression")
        )
    return bool(spec.get("variables"))


def _selection_spec(module: Mapping[str, Any]) -> dict[str, Any] | None:
    expression = module.get("selection")
    if expression is None or str(expression).strip() == "":
        return None
    text = str(expression)
    return {
        "expression": text,
        "variables": list(expression_free_names(text)),
    }


def _calculator_io_lists(module: Mapping[str, Any]) -> tuple[list[Any], list[Any]]:
    """Resolve calculator input/output lists from V1 execution.layout or flat keys."""
    execution = module.get("execution") if isinstance(module.get("execution"), Mapping) else {}
    raw_inputs = list(execution.get("input") or module.get("input") or [])
    raw_outputs = list(execution.get("output") or module.get("output") or [])
    return raw_inputs, raw_outputs


def _build_io_specs(
    raw_items: Sequence[Any],
    *,
    module_type: str,
    direction: str,
    unit_inputs: bool = False,
) -> list[dict[str, Any]]:
    specs: list[dict[str, Any]] = []
    for index, item in enumerate(raw_items or []):
        if isinstance(item, str):
            name = item
            is_file = False
            source_or_produced = [item]
            metadata: dict[str, Any] = {}
        elif isinstance(item, Mapping):
            name = str(item.get("name", f"{direction}_{index}"))
            is_file = _spec_is_file(item, module_type, direction=direction)
            if direction == "input":
                source_or_produced = _input_source_names(
                    item, file_input=is_file, unit_inputs=unit_inputs
                )
            else:
                source_or_produced = _output_produced_names(item)
            metadata = {}
            file_type = str(item.get("type", "") or "").strip()
            if file_type:
                metadata["file_type"] = file_type
            if item.get("entry"):
                metadata["entry"] = str(item["entry"])
            if item.get("expression"):
                metadata["expression"] = str(item["expression"])
        else:
            continue
        entry: dict[str, Any] = {
            "id": str(name),
            "label": str(name),
            "kind": "file" if is_file else "variable",
            "metadata": metadata,
        }
        if direction == "input":
            if is_file:
                published = [name] if item.get("save") else []
                for action in item.get("actions") or []:
                    if isinstance(action, Mapping):
                        published.extend(
                            str(var["name"]) for var in action.get("variables") or []
                            if isinstance(var, Mapping) and var.get("name") and "expression" in var
                        )
                entry["published_names"] = _unique_names(published)
            entry["source_names"] = _unique_names(source_or_produced)
        else:
            entry["produced_names"] = _unique_names(source_or_produced)
        specs.append(entry)
    return specs


def module_specs(
    module: Mapping[str, Any],
    *,
    module_type: str,
) -> dict[str, Any]:
    if module_type == "Calculator":
        raw_inputs, raw_outputs = _calculator_io_lists(module)
    else:
        raw_inputs = list(module.get("input") or module.get("inputs") or [])
        raw_outputs = list(module.get("output") or module.get("outputs") or [])
        # Operas may use mapping form for inputs/outputs.
        if isinstance(module.get("inputs"), Mapping):
            raw_inputs = list(module["inputs"].keys())
        if isinstance(module.get("outputs"), Mapping):
            raw_outputs = list(module["outputs"].keys())

    from jarvishep2.operas_units import enabled

    units = module_type == "Operas" and enabled(module)
    inputs = _build_io_specs(
        raw_inputs, module_type=module_type, direction="input", unit_inputs=units
    )
    if module_type == "Operas":
        # The runtime binds input aliases in order. With units enabled, a plain
        # entry reads the original sample, while expressions still see aliases.
        aliases = {}
        valid_inputs = (item for item in raw_inputs if isinstance(item, (str, Mapping)))
        for port, raw in zip(inputs, valid_inputs):
            sources = port["source_names"]
            if isinstance(raw, Mapping) and (not units or port["metadata"].get("expression")):
                sources = _unique_names(
                    external for source in sources for external in aliases.get(source, [source])
                )
            aliases[port["id"]] = port["source_names"] = sources
    required = module.get("required_modules") or []
    if isinstance(required, str):
        required = [required]
    return {
        "name": str(module["name"]),
        "type": module_type,
        "kind": "module",
        "role": module_type.lower(),
        "inputs": inputs,
        "outputs": _build_io_specs(raw_outputs, module_type=module_type, direction="output"),
        "selection": _selection_spec(module),
        "required_modules": [str(name).strip() for name in required if str(name).strip()],
        "operator": str(module.get("operator") or "") if module.get("operator") else None,
        "call_mode": str(module.get("call_mode") or "") if module.get("call_mode") else None,
    }
