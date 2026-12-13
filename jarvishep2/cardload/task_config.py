#!/usr/bin/env python3
"""Task YAML loading and path normalization for Jarvis CLI runs."""

from __future__ import annotations

import os
import re
import tempfile
from collections import defaultdict, deque
from collections.abc import Mapping
from copy import deepcopy
from typing import Any

import yaml
from packaging.utils import canonicalize_name

from jarvishep2.cardload.yaml_loader import DuplicateYamlKeyError, UniqueKeySafeLoader

from jarvishep2.base import decode_path, infer_project_root, scan_output_root
from jarvishep2.runtime_config import (
    CHECK_MODULES_DEFAULTS,
    SUPPORTED_ENVREQS_V2_KEYS,
    get_runtime_block,
)


class TaskCardLoadError(ValueError):
    """A task-card loading error with a stable diagnostic and correction."""

    def __init__(
        self, code: str, message: str, suggestion: str, example: str | None = None
    ) -> None:
        self.code = code
        self.suggestion = suggestion
        self.example = example
        super().__init__(message)


class LoadedTaskConfig(dict[str, Any]):
    """Normalized task configuration retaining its pre-injection YAML document."""

    raw_task_card: dict[str, Any]


def _load_yaml_document(path: str, *, label: str) -> Any:
    """Load one user-selected YAML file with a consistent syntax diagnostic."""
    try:
        with open(path, "r", encoding="utf-8") as handle:
            return yaml.load(handle, Loader=UniqueKeySafeLoader)
    except DuplicateYamlKeyError as exc:
        first, second = exc.first_mark, exc.problem_mark
        error = TaskCardLoadError(
            "JV2-YAML-003",
            f"duplicate YAML key {exc.key!r} at {exc.path} in {label} {path}: "
            f"line {second.line + 1}, column {second.column + 1}; "
            f"first declared at line {first.line + 1}, column {first.column + 1}",
            "Keep one explicit value for this key. A YAML merge override is allowed; repeated explicit keys are ambiguous and are rejected.",
        )
        error.path = exc.path
        error.location = {"file": path, "line": second.line + 1, "column": second.column + 1}
        error.related_locations = [{"file": path, "line": first.line + 1, "column": first.column + 1}]
        raise error from exc
    except yaml.YAMLError as exc:
        mark = getattr(exc, "problem_mark", None)
        location = ""
        if mark is not None:
            location = f" at line {mark.line + 1}, column {mark.column + 1}"
        problem = str(getattr(exc, "problem", "invalid YAML syntax"))
        raise TaskCardLoadError(
            "JV2-YAML-001",
            f"invalid YAML syntax in {label} {path}{location}: {problem}",
            "Check indentation, list markers, quoting, and ':' placement near the reported location.",
            "Sampling:\n  Method: Random\n  Bounds:\n    point_number: 100",
        ) from exc

def _deep_merge(defaults: Mapping[str, Any], overrides: Mapping[str, Any]) -> dict[str, Any]:
    """Recursively merge task values over externally supplied defaults."""
    merged = deepcopy(dict(defaults))
    for key, value in overrides.items():
        current = merged.get(key)
        if isinstance(current, Mapping) and isinstance(value, Mapping):
            merged[key] = _deep_merge(current, value)
        else:
            merged[key] = deepcopy(value)
    return merged


def _merge_python_requirements(defaults: Mapping[str, Any], task: Mapping[str, Any]) -> dict[str, Any]:
    merged = _deep_merge(defaults, task)
    baseline = defaults.get("Dependencies")
    overrides = task.get("Dependencies")
    if not isinstance(baseline, list) or not isinstance(overrides, list) or not overrides:
        return merged

    def package_name(entry: Any) -> str:
        name = entry.get("name") if isinstance(entry, Mapping) else None
        return canonicalize_name(name.strip()) if isinstance(name, str) else ""

    dependencies = deepcopy(baseline)
    positions: dict[str, deque[int]] = defaultdict(deque)
    for index, entry in enumerate(dependencies):
        if name := package_name(entry):
            positions[name].append(index)
    for entry in overrides:
        matches = positions.get(package_name(entry))
        if matches:
            dependencies[matches.popleft()].update(deepcopy(entry))
        else:
            dependencies.append(deepcopy(entry))
    merged["Dependencies"] = dependencies
    return merged


def _is_enabled(value: Any) -> bool:
    """Interpret the conventional YAML boolean spellings used by V1 projects."""
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "yes", "on"}
    return bool(value)


def _canonicalize_v2_settings(settings: Mapping[str, Any]) -> dict[str, Any]:
    """Validate the canonical ``EnvReqs.V2.worker`` policy mapping."""
    normalized = deepcopy(dict(settings))
    if "worker" in normalized and not isinstance(normalized["worker"], Mapping):
        raise ValueError(
            "EnvReqs.V2.worker is a policy mapping; use workers: N for the worker count"
        )
    return normalized

def _v2_defaults_from_envreqs(
    config: Mapping[str, Any], *, project_root: str, yaml_dir: str
) -> dict[str, Any]:
    """Read optional V2 defaults through V1's ``EnvReqs`` entry point.

    The task-level V1 shape is deliberately retained::

        EnvReqs.Check_default_dependencies.default_yaml_path: "&J/deps/..."

    This helper reads ``EnvReqs.V2`` and merges it with the task block, with
    task values taking precedence. Python, CERN_ROOT and OS defaults are loaded
    separately by ``_legacy_environment_requirements_from_defaults``.
    """
    envreqs = config.get("EnvReqs")
    if not isinstance(envreqs, Mapping):
        return {}
    dependency_check = envreqs.get("Check_default_dependencies")
    if not isinstance(dependency_check, Mapping) or not _is_enabled(
        dependency_check.get("required")
    ):
        return {}

    raw_path = dependency_check.get("default_yaml_path")
    if not isinstance(raw_path, str) or not raw_path.strip():
        raise ValueError(
            "EnvReqs.Check_default_dependencies.required is true, but "
            "default_yaml_path is missing"
        )
    defaults_path = decode_path(raw_path, project_root=project_root, base_dir=yaml_dir)
    if not os.path.isfile(defaults_path):
        raise FileNotFoundError(
            "EnvReqs.Check_default_dependencies default YAML not found: "
            f"{defaults_path}"
        )
    defaults_document = _load_yaml_document(defaults_path, label="default environment YAML")
    if defaults_document is None:
        return {}
    if not isinstance(defaults_document, Mapping):
        raise ValueError(f"default environment YAML must contain a mapping: {defaults_path}")

    defaults_envreqs = defaults_document.get("EnvReqs")
    if not isinstance(defaults_envreqs, Mapping):
        return {}
    v2_defaults = defaults_envreqs.get("V2")
    if v2_defaults is None:
        return {}
    if not isinstance(v2_defaults, Mapping):
        raise ValueError(f"EnvReqs.V2 must be a mapping: {defaults_path}")
    return _canonicalize_v2_settings(v2_defaults)


def _legacy_environment_requirements_from_defaults(
    config: Mapping[str, Any], *, project_root: str, yaml_dir: str
) -> dict[str, Any]:
    """Load V1 OS/Python/ROOT requirements from the selected default YAML."""
    defaults_path = _default_environment_yaml_path(
        config, project_root=project_root, yaml_dir=yaml_dir
    )
    if defaults_path is None:
        return {}
    document = _load_yaml_document(defaults_path, label="default environment YAML")
    if not isinstance(document, Mapping):
        return {}
    envreqs = document.get("EnvReqs")
    if not isinstance(envreqs, Mapping):
        return {}
    defaults: dict[str, Any] = {
        key: deepcopy(envreqs[key])
        for key in ("Python", "CERN_ROOT")
        if isinstance(envreqs.get(key), Mapping)
    }
    if isinstance(envreqs.get("OS"), list):
        defaults["OS"] = deepcopy(envreqs["OS"])
    return defaults


def _default_environment_yaml_path(
    config: Mapping[str, Any], *, project_root: str, yaml_dir: str
) -> str | None:
    """Return the project default-environment YAML selected by a task, if any."""
    envreqs = config.get("EnvReqs")
    if not isinstance(envreqs, Mapping):
        return None
    dependency_check = envreqs.get("Check_default_dependencies")
    if not isinstance(dependency_check, Mapping) or not _is_enabled(
        dependency_check.get("required")
    ):
        return None
    raw_path = dependency_check.get("default_yaml_path")
    if not isinstance(raw_path, str) or not raw_path.strip():
        return None
    return decode_path(raw_path, project_root=project_root, base_dir=yaml_dir)


def update_default_redis_port(defaults_path: str, port: int) -> None:
    """Atomically set ``EnvReqs.V2.redis.port`` without discarding YAML comments.

    Project environment files are user-maintained documents, so a full
    ``yaml.safe_dump`` rewrite would be unnecessarily destructive.  This small
    structural edit retains their layout and comments while adding the Redis
    block when a legacy defaults file has not declared one yet.
    """
    path = os.path.abspath(str(defaults_path))
    if not os.path.isfile(path):
        raise FileNotFoundError(f"default environment YAML not found: {path}")
    try:
        selected_port = int(port)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"invalid Redis port: {port!r}") from exc
    if not 1 <= selected_port <= 65535:
        raise ValueError(f"invalid Redis port: {selected_port}")

    with open(path, "r", encoding="utf-8") as handle:
        text = handle.read()
    document = yaml.safe_load(text)
    if not isinstance(document, Mapping):
        raise ValueError(f"default environment YAML must contain a mapping: {path}")
    envreqs = document.get("EnvReqs")
    if not isinstance(envreqs, Mapping) or not isinstance(envreqs.get("V2"), Mapping):
        raise ValueError(f"default environment YAML must contain EnvReqs.V2: {path}")

    lines = text.splitlines(keepends=True)
    v2_line = next(
        (
            index
            for index, line in enumerate(lines)
            if re.match(r"^\s{2}V2:\s*(?:#.*)?(?:\r?\n)?$", line)
        ),
        None,
    )
    if v2_line is None:
        raise ValueError(f"could not locate EnvReqs.V2 in default YAML: {path}")
    end_v2 = len(lines)
    for index in range(v2_line + 1, len(lines)):
        if lines[index].strip() and not lines[index].startswith((" ", "\t", "#")):
            end_v2 = index
            break

    redis_line = next(
        (
            index
            for index in range(v2_line + 1, end_v2)
            if re.match(r"^\s{4}redis:\s*(?:#.*)?(?:\r?\n)?$", lines[index])
        ),
        None,
    )
    if redis_line is None:
        newline = "\r\n" if "\r\n" in text else "\n"
        lines[v2_line + 1:v2_line + 1] = [
            f"    redis:{newline}",
            f"      host: 127.0.0.1{newline}",
            f"      port: {selected_port}{newline}",
            f"      db: 0{newline}",
        ]
    else:
        end_redis = end_v2
        for index in range(redis_line + 1, end_v2):
            if lines[index].strip() and not lines[index].startswith(("      ", "\t", "#")):
                end_redis = index
                break
        port_line = next(
            (
                index
                for index in range(redis_line + 1, end_redis)
                if re.match(r"^\s{6}port:\s*", lines[index])
            ),
            None,
        )
        if port_line is None:
            newline = "\r\n" if "\r\n" in text else "\n"
            lines.insert(redis_line + 1, f"      port: {selected_port}{newline}")
        else:
            lines[port_line] = re.sub(
                r"^(\s{6}port:\s*)\S*(.*)$",
                rf"\g<1>{selected_port}\2",
                lines[port_line],
            )

    directory = os.path.dirname(path) or "."
    fd, temporary_path = tempfile.mkstemp(prefix=".environment_default.", suffix=".yaml", dir=directory)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.writelines(lines)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary_path, path)
    except Exception:
        try:
            os.unlink(temporary_path)
        except OSError:
            pass
        raise


def load_task_yaml(path: str) -> dict[str, Any]:
    """Load a task YAML file and attach normalized layout metadata."""
    task_path = os.path.abspath(str(path))
    if not os.path.isfile(task_path):
        raise FileNotFoundError(f"task YAML not found: {task_path}")

    loaded = _load_yaml_document(task_path, label="task YAML")
    if not isinstance(loaded, dict):
        raise TaskCardLoadError(
            "JV2-YAML-002",
            f"task YAML must contain a mapping at top level: {task_path}",
            "Start the file with top-level section names such as Scan and Sampling, not a list or scalar.",
            "Scan:\n  name: my_scan\nSampling:\n  Method: Random",
        )

    yaml_dir = os.path.dirname(task_path)
    project_root = infer_project_root(yaml_dir)
    if "Runtime" in loaded:
        raise ValueError(
            "top-level Runtime is no longer a V2 YAML interface; move workers and "
            "batch_size to EnvReqs.V2"
        )

    task_envreqs = loaded.get("EnvReqs")
    if task_envreqs is not None and not isinstance(task_envreqs, Mapping):
        raise ValueError("EnvReqs must be a mapping")
    task_envreqs = task_envreqs if isinstance(task_envreqs, Mapping) else {}
    if "Runtime" in task_envreqs:
        raise ValueError(
            "EnvReqs.Runtime is no longer a V2 YAML interface; use EnvReqs.V2"
        )
    task_v2 = task_envreqs.get("V2")
    if task_v2 is not None and not isinstance(task_v2, Mapping):
        raise ValueError("EnvReqs.V2 must be a mapping")

    v2_defaults = _v2_defaults_from_envreqs(
        loaded, project_root=project_root, yaml_dir=yaml_dir
    )
    defaults_path = _default_environment_yaml_path(
        loaded, project_root=project_root, yaml_dir=yaml_dir
    )
    legacy_environment_defaults = _legacy_environment_requirements_from_defaults(
        loaded, project_root=project_root, yaml_dir=yaml_dir
    )
    task_v2_settings = _canonicalize_v2_settings(task_v2) if isinstance(task_v2, Mapping) else {}

    for source_name, source in (
        ("default environment YAML EnvReqs.V2", v2_defaults),
        ("task EnvReqs.V2", task_v2_settings),
    ):
        unsupported = set(source) - SUPPORTED_ENVREQS_V2_KEYS
        if "checkpoint_heartbeat_sec" in unsupported:
            raise ValueError(
                "unsupported "
                f"{source_name} setting checkpoint_heartbeat_sec; "
                "set EnvReqs.V2.checkpoint.heartbeat (seconds, minimum 30)"
            )
        if unsupported:
            keys = ", ".join(sorted(str(key) for key in unsupported))
            supported = ", ".join(sorted(SUPPORTED_ENVREQS_V2_KEYS))
            raise ValueError(
                f"unsupported {source_name} setting(s): {keys}; "
                f"supported settings are {supported}"
            )

    v2_settings = _deep_merge(v2_defaults, task_v2_settings)

    config = LoadedTaskConfig(deepcopy(loaded))
    # Validation must identify text the user actually wrote, not values derived
    # below such as ``scan_name`` and absolute result-directory paths.
    config.raw_task_card = deepcopy(loaded)
    resolved_envreqs = deepcopy(dict(task_envreqs))
    for key, default in legacy_environment_defaults.items():
        if key not in resolved_envreqs:
            resolved_envreqs[key] = default
            continue
        existing = resolved_envreqs[key]
        if isinstance(default, Mapping) and isinstance(existing, Mapping):
            if key == "Python":
                resolved_envreqs[key] = _merge_python_requirements(default, existing)
            else:
                resolved_envreqs[key] = _deep_merge(default, existing)
    if v2_settings:
        resolved_envreqs["V2"] = v2_settings
    if resolved_envreqs:
        config["EnvReqs"] = resolved_envreqs
    scan_block = config.get("Scan") if isinstance(config.get("Scan"), Mapping) else {}
    scan_block = dict(scan_block)
    scan_name = str(scan_block.get("name") or config.get("scan_name") or "default").strip() or "default"
    task_result_dir = str(
        config.get("task_result_dir")
        or scan_output_root(project_root=project_root, scan_name=scan_name)
    )
    # Single runtime adapter: EnvReqs.V2 is the user surface; Runtime is the
    # normalized read model. Readers must use get_runtime_block().
    config["Runtime"] = get_runtime_block(config)
    config["task_yaml"] = task_path
    if defaults_path is not None:
        config["environment_defaults_path"] = os.path.abspath(defaults_path)
    task_redis = task_v2.get("redis") if isinstance(task_v2, Mapping) else None
    config["redis_port_task_override"] = bool(
        isinstance(task_redis, Mapping) and task_redis.get("port") is not None
    )
    config["task_root"] = project_root
    config["project_root"] = project_root
    config["task_result_dir"] = os.path.abspath(task_result_dir)
    config["scan_name"] = scan_name
    return config


def sampling_method(config: Mapping[str, Any]) -> str:
    sampling = dict(config.get("Sampling") or {})
    return str(sampling.get("Method") or "").strip()


def sampling_parameter_names(config: Mapping[str, Any]) -> list[str]:
    """Declared input columns in scan order, excluding the CSV identifier."""
    sampling = config.get("Sampling")
    if not isinstance(sampling, Mapping):
        return []
    bounds = sampling.get("Bounds")
    if str(sampling.get("Method", "")).strip().lower() == "csv" and isinstance(bounds, Mapping):
        selected = bounds.get("variables")
        if isinstance(selected, list):
            uuid_column = str(bounds.get("uuid_column") or "uuid").strip().lower() or "uuid"
            columns = (name.strip() for name in selected if isinstance(name, str))
            return list(dict.fromkeys(name for name in columns if name and name.lower() != uuid_column))

    names = []
    variables = sampling.get("Variables")
    if not isinstance(variables, list):
        return names
    for variable in variables:
        name = variable.get("name") if isinstance(variable, Mapping) else variable
        if isinstance(name, str) and name.strip():
            names.append(name.strip())
    return list(dict.fromkeys(names))


def resolve_sampling_path(config: Mapping[str, Any], raw: str) -> str:
    project_root = str(config.get("project_root") or config.get("task_root") or os.getcwd())
    if raw.startswith("&J/") or raw.startswith("&J"):
        from jarvishep2.base import expand_j

        return os.path.abspath(expand_j(raw, project_root=project_root))
    if os.path.isabs(raw):
        return raw
    task_yaml = str(config.get("task_yaml") or "")
    anchor = os.path.dirname(task_yaml) if task_yaml else project_root
    return os.path.abspath(os.path.join(anchor, raw))


def _coerce_check_timeout_sec(value: Any, *, default: float) -> float:
    """Return a positive timeout in seconds (minimum 0.1s)."""
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return float(default)
    if parsed <= 0:
        return float(default)
    return max(0.1, parsed)


def get_check_modules_settings(config: Mapping[str, Any]) -> dict[str, Any]:
    """Return normalized check settings from EnvReqs.V2 plus built-in defaults."""
    settings = dict(CHECK_MODULES_DEFAULTS)
    envreqs = config.get("EnvReqs") if isinstance(config.get("EnvReqs"), Mapping) else {}
    v2 = envreqs.get("V2") if isinstance(envreqs, Mapping) else None
    block = v2.get("check_modules") if isinstance(v2, Mapping) else None
    if isinstance(block, Mapping):
        if block.get("data") is not None and str(block.get("data")).strip():
            settings["data"] = str(block.get("data")).strip()
        if "n_samples" in block and block.get("n_samples") is not None:
            try:
                settings["n_samples"] = max(1, int(block.get("n_samples")))
            except (TypeError, ValueError):
                pass
        raw_timeout = block.get("timeout_sec")
        if raw_timeout is not None:
            settings["timeout_sec"] = _coerce_check_timeout_sec(
                raw_timeout,
                default=float(CHECK_MODULES_DEFAULTS["timeout_sec"]),
            )
    return settings


def resolve_check_modules_csv(config: Mapping[str, Any]) -> tuple[str | None, str]:
    """Resolve the ``Jarvis check`` CSV path.

    Returns
    -------
    (path_or_none, raw_spec)
        *path_or_none* is an absolute path when the file exists; ``None`` when
        the configured path is missing (caller should fall back to sampler).
        *raw_spec* is the unresolved YAML string (for logging).
    """
    settings = get_check_modules_settings(config)
    raw = str(settings.get("data") or CHECK_MODULES_DEFAULTS["data"]).strip()
    if not raw:
        return None, ""
    path = resolve_sampling_path(config, raw)
    if os.path.isfile(path):
        return path, raw
    return None, raw


def check_modules_points_path(config: Mapping[str, Any]) -> str:
    """Return an existing ``Jarvis check`` CSV path or raise.

    Prefer :func:`resolve_check_modules_csv` when a missing file should fall back
    to sampler-drawn smoke points.
    """
    path, raw = resolve_check_modules_csv(config)
    if path is None:
        raise ValueError(
            "Jarvis check CSV not found"
            + (f" (configured: {raw!r})" if raw else "")
            + "; set EnvReqs.V2.check_modules.data or rely on "
            "sampler fallback (n_samples)"
        )
    return path


def check_modules_n_samples(config: Mapping[str, Any]) -> int:
    """How many sampler-drawn smoke points to use when CSV is missing."""
    settings = get_check_modules_settings(config)
    try:
        return max(1, int(settings.get("n_samples", 10)))
    except (TypeError, ValueError):
        return int(CHECK_MODULES_DEFAULTS["n_samples"])


def check_modules_timeout_sec(config: Mapping[str, Any]) -> float:
    """Max seconds to wait for ``Jarvis check`` samples to archive (deadline)."""
    settings = get_check_modules_settings(config)
    return _coerce_check_timeout_sec(
        settings.get("timeout_sec"),
        default=float(CHECK_MODULES_DEFAULTS["timeout_sec"]),
    )


__all__ = [
    "LoadedTaskConfig",
    "TaskCardLoadError",
    "check_modules_n_samples",
    "check_modules_points_path",
    "check_modules_timeout_sec",
    "get_check_modules_settings",
    "load_task_yaml",
    "resolve_check_modules_csv",
    "resolve_sampling_path",
    "sampling_method",
    "sampling_parameter_names",
]
