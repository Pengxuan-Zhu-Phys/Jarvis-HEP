#!/usr/bin/env python3
"""Task variable definitions and Sampling.Variables distribution contracts."""

from __future__ import annotations

import csv
import math
from collections.abc import Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any

from jarvishep2.cardload.contracts.common import try_float, unknown_keys
from jarvishep2.inner_func import EXPRESSION_CONSTANTS

if TYPE_CHECKING:
    from jarvishep2.task_validation import ValidationIssue

DISTRIBUTION_TYPES: frozenset[str] = frozenset(
    {
        "Flat", "Log", "Logit", "Normal", "Log-Normal", "Binomial", "Poisson",
        "Beta", "Exponential", "Gamma",
    }
)

# ``num`` and ``length`` describe the sampling method's unit-cube geometry,
# not the variable probability law.  They are therefore accepted for every
# distribution and required by Grid / Bridson respectively.
_METHOD_PARAMETER_KEYS = frozenset({"length", "num"})

# Per-type allowed parameter keys (closed).
# Public aliases (D24): man / tools import PARAMS_* without touching private names.
_PARAMS_ALLOWED: dict[str, frozenset[str]] = {
    "Flat": frozenset({"min", "max"}) | _METHOD_PARAMETER_KEYS,
    "Log": frozenset({"min", "max"}) | _METHOD_PARAMETER_KEYS,
    "Logit": frozenset({"location", "scale"}) | _METHOD_PARAMETER_KEYS,
    "Normal": frozenset({"mean", "stddev"}) | _METHOD_PARAMETER_KEYS,
    "Log-Normal": frozenset({"mean", "stddev"}) | _METHOD_PARAMETER_KEYS,
    "Binomial": frozenset({"n", "p"}) | _METHOD_PARAMETER_KEYS,
    "Poisson": frozenset({"lambda"}) | _METHOD_PARAMETER_KEYS,
    "Beta": frozenset({"alpha", "beta"}) | _METHOD_PARAMETER_KEYS,
    "Exponential": frozenset({"rate"}) | _METHOD_PARAMETER_KEYS,
    "Gamma": frozenset({"shape", "scale"}) | _METHOD_PARAMETER_KEYS,
}

_PARAMS_REQUIRED: dict[str, frozenset[str]] = {
    "Flat": frozenset({"min", "max"}),
    "Log": frozenset({"min", "max"}),
    "Logit": frozenset({"location", "scale"}),
    "Normal": frozenset({"mean", "stddev"}),
    "Log-Normal": frozenset({"mean", "stddev"}),
    "Binomial": frozenset({"n", "p"}),
    "Poisson": frozenset({"lambda"}),
    "Beta": frozenset({"alpha", "beta"}),
    "Exponential": frozenset({"rate"}),
    "Gamma": frozenset({"shape", "scale"}),
}

# D24 public surface for ``Jarvis man`` (same objects; do not mutate).
PARAMS_ALLOWED: dict[str, frozenset[str]] = _PARAMS_ALLOWED
PARAMS_REQUIRED: dict[str, frozenset[str]] = _PARAMS_REQUIRED

_VARIABLE_ITEM_KEYS = frozenset({"name", "description", "distribution"})
_DISTRIBUTION_KEYS = frozenset({"type", "parameters"})

# SymPy also recognizes these constants without an explicit Jarvis binding.
_CONSTANTS = EXPRESSION_CONSTANTS.keys() | {
    "I", "oo", "zoo", "nan", "EulerGamma", "Catalan", "GoldenRatio", "TribonacciConstant",
}


def _named_items(items, path):
    """Keep the original YAML positions, including duplicates within a list."""
    if isinstance(items, Mapping):
        for key in items:
            yield key, f"{path}.{key}"
    elif isinstance(items, list):
        for i, item in enumerate(items):
            if isinstance(item, Mapping):
                yield item.get("name"), f"{path}[{i}].name"
            else:
                yield item, f"{path}[{i}]"


def _calculator_definitions(execution, path, parameters):
    for i, spec in enumerate(execution.get("input", [])):
        base = f"{path}.input[{i}]"
        # load_input protects existing parameters. Plain bindings only read.
        if spec.get("save") and spec.get("name") not in parameters:
            yield spec.get("name"), f"{base}.name"
        for j, action in enumerate(spec.get("actions") or []):
            if not isinstance(action, Mapping):
                continue
            for k, var in enumerate(action.get("variables") or []):
                if isinstance(var, Mapping) and "expression" in var and var.get("name") not in parameters:
                    yield var.get("name"), f"{base}.actions[{j}].variables[{k}].name"
    for i, spec in enumerate(execution.get("output", [])):
        base = f"{path}.output[{i}]"
        # The file path itself is also published under the output name.
        yield spec.get("name"), f"{base}.name"
        yield from _named_items(spec.get("variables"), f"{base}.variables")


def _parameter_definitions(sampling):
    for key in ("Variables", "Mapper"):
        yield from _named_items(sampling.get(key), f"Sampling.{key}")
    if str(sampling.get("Method")).strip() == "CSV":
        bounds = sampling.get("Bounds") or {}
        uuid = str(bounds.get("uuid_column") or "uuid").strip().lower()
        for name, path in _named_items(bounds.get("variables"), "Sampling.Bounds.variables"):
            if str(name).strip().lower() != uuid:
                yield name, path


def _sample_definitions(card):
    sampling = card.get("Sampling") or {}
    parameters = set()
    for name, path in _parameter_definitions(sampling):
        yield name, path
        parameters.add(name.strip())

    for i, module in enumerate((card.get("Calculators") or {}).get("Modules", [])):
        base = f"Calculators.Modules[{i}]"
        for j, mode in enumerate(module.get("modes") or [module]):
            path = f"{base}.modes[{j}]" if "modes" in module else base
            yield from _calculator_definitions(
                mode.get("execution", {}), f"{path}.execution", parameters
            )
    for i, module in enumerate((card.get("Operas") or {}).get("Modules", [])):
        yield from _named_items(module.get("output"), f"Operas.Modules[{i}].output")
    nuisance = sampling.get("Nuisance") or {}
    for key in ("variables", "log_likelihood"):
        yield from _named_items(nuisance.get(key), f"Sampling.Nuisance.{key}")
    yield from _named_items(sampling.get("LogLikelihood"), "Sampling.LogLikelihood")


def _constant_issue(name, path):
    from jarvishep2.task_validation import issue

    return issue(
        "error", "JV2-MAP-005" if path.startswith("Sampling.Mapper[") else "JV2-VAR-014",
        path, f"Variable {name!r} is a reserved expression constant.",
        suggestion=f"Rename {name!r} (for example, to {name}_value) and update its references.",
    )


def sample_namespace(config: Mapping[str, Any]) -> tuple[set[str] | None, ValidationIssue | None]:
    """Validate sample producers and supply their names to expression checks."""
    from jarvishep2.task_config import resolve_sampling_path
    from jarvishep2.task_validation import issue

    card = getattr(config, "raw_task_card", config)
    first = {}
    for name, path in _sample_definitions(card):
        if not isinstance(name, str) or not name.strip():
            continue
        name = name.strip()
        if name in _CONSTANTS:
            return None, _constant_issue(name, path)
        if name in first:
            return None, issue(
                "error", "JV2-MAP-003" if path.startswith("Sampling.Mapper[") else "JV2-VAR-013",
                path, f"Duplicate variable {name!r}. First defined at {first[name]}.",
                suggestion="Give each sample variable a unique name. Use an input binding to read an existing variable.",
            )
        first[name] = path

    names = set(first)
    sampling = card.get("Sampling") or {}
    if sampling.get("LogLikelihood"):
        names.add("LogL")
    bounds = sampling.get("Bounds") or {}
    if sampling.get("Method") == "CSV" and not bounds.get("variables"):
        # An unavailable header leaves the namespace open for spelling checks.
        try:
            source = Path(resolve_sampling_path(config, bounds["path"]))
            if not source.is_file():
                return None, None
            with source.open(encoding=bounds.get("encoding", "utf-8"), newline="") as stream:
                header = next(csv.reader(stream, delimiter=bounds.get("delimiter", ",")))
        except (OSError, LookupError, ValueError, TypeError, csv.Error, StopIteration):
            return None, None
        uuid = str(bounds.get("uuid_column") or "uuid").strip().lower()
        for name in map(str.strip, header):
            if name.lower() == uuid:
                continue
            if name in _CONSTANTS:
                return None, _constant_issue(name, "Sampling.Bounds.path")
            names.add(name)
    return names, None


def validate_variables(
    sampling: Mapping[str, Any],
    *,
    method: str | None,
    require_nonempty: bool,
    require_length: bool = False,
    require_num: bool = False,
) -> list[ValidationIssue]:
    from jarvishep2.task_validation import issue

    issues: list[ValidationIssue] = []
    raw_vars = sampling.get("Variables")

    if raw_vars is None:
        if require_nonempty:
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-001",
                    "Sampling.Variables",
                    "Sampling.Variables is required for this Method and must be a non-empty list",
                )
            )
        return issues

    if not isinstance(raw_vars, list):
        issues.append(
            issue(
                "error",
                "JV2-VAR-001",
                "Sampling.Variables",
                f"expected a list, got {type(raw_vars).__name__}",
            )
        )
        return issues

    if require_nonempty and len(raw_vars) == 0:
        issues.append(
            issue(
                "error",
                "JV2-VAR-001",
                "Sampling.Variables",
                "must define at least one variable",
            )
        )
        return issues

    valid_count = 0
    for index, item in enumerate(raw_vars):
        path = f"Sampling.Variables[{index}]"
        if not isinstance(item, Mapping):
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-010",
                    path,
                    f"expected a mapping, got {type(item).__name__}",
                )
            )
            continue

        extra = unknown_keys(item, _VARIABLE_ITEM_KEYS)
        if extra:
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-011",
                    path,
                    f"unknown key(s): {', '.join(extra)}; "
                    f"allowed: {', '.join(sorted(_VARIABLE_ITEM_KEYS))}",
                )
            )

        name = item.get("name")
        if not isinstance(name, str) or not name.strip():
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-012",
                    f"{path}.name",
                    "name is required and must be a non-empty string "
                    "(nameless entries are not silently dropped)",
                )
            )
            continue

        dist = item.get("distribution")
        if dist is None:
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-020",
                    f"{path}.distribution",
                    "distribution is required",
                )
            )
            continue
        if not isinstance(dist, Mapping):
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-020",
                    f"{path}.distribution",
                    f"expected a mapping, got {type(dist).__name__}",
                )
            )
            continue

        dist_extra = unknown_keys(dist, _DISTRIBUTION_KEYS)
        if dist_extra:
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-021",
                    f"{path}.distribution",
                    f"unknown key(s): {', '.join(dist_extra)}; "
                    f"allowed: {', '.join(sorted(_DISTRIBUTION_KEYS))}",
                )
            )

        dist_type_raw = dist.get("type")
        if dist_type_raw is None:
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-002",
                    f"{path}.distribution.type",
                    "type is required; "
                    f"expected one of: {', '.join(sorted(DISTRIBUTION_TYPES))}",
                )
            )
            continue
        dist_type = str(dist_type_raw).strip()
        if dist_type not in DISTRIBUTION_TYPES:
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-002",
                    f"{path}.distribution.type",
                    f"{dist_type!r} is not supported; "
                    f"expected one of: {', '.join(sorted(DISTRIBUTION_TYPES))} "
                    f"(names are case-sensitive)",
                )
            )
            continue

        params = dist.get("parameters")
        if params is None:
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-030",
                    f"{path}.distribution.parameters",
                    "parameters is required",
                )
            )
            continue
        if not isinstance(params, Mapping):
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-030",
                    f"{path}.distribution.parameters",
                    f"expected a mapping, got {type(params).__name__}",
                )
            )
            continue

        allowed = _PARAMS_ALLOWED[dist_type]
        required = set(_PARAMS_REQUIRED[dist_type])
        if require_length:
            required.add("length")
        if require_num:
            required.add("num")

        missing = sorted(required - set(params.keys()))
        if missing:
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-031",
                    f"{path}.distribution.parameters",
                    f"missing required key(s) for type {dist_type}: {', '.join(missing)}",
                )
            )

        extra_params = unknown_keys(params, allowed)
        if extra_params:
            issues.append(
                issue(
                    "error",
                    "JV2-VAR-032",
                    f"{path}.distribution.parameters",
                    f"unknown key(s) for type {dist_type}: {', '.join(extra_params)}; "
                    f"allowed: {', '.join(sorted(allowed))}",
                )
            )

        # Numeric sanity for range distributions.
        if dist_type in {"Flat", "Log"}:
            lo = try_float(params.get("min")) if "min" in params else None
            hi = try_float(params.get("max")) if "max" in params else None
            if "min" in params and lo is None:
                issues.append(
                    issue(
                        "error",
                        "JV2-VAR-033",
                        f"{path}.distribution.parameters.min",
                        f"expected a number, got {params.get('min')!r}",
                    )
                )
            if "max" in params and hi is None:
                issues.append(
                    issue(
                        "error",
                        "JV2-VAR-033",
                        f"{path}.distribution.parameters.max",
                        f"expected a number, got {params.get('max')!r}",
                    )
                )
            if lo is not None and hi is not None and not (lo < hi):
                issues.append(
                    issue(
                        "error",
                        "JV2-VAR-034",
                        f"{path}.distribution.parameters",
                        f"require min < max, got min={lo}, max={hi}",
                    )
                )

        if dist_type == "Log" and lo is not None and (not math.isfinite(lo) or lo <= 0):
            issues.append(issue("error", "JV2-VAR-033",
                                f"{path}.distribution.parameters.min",
                                f"Log requires a finite minimum > 0, got {lo!r}"))

        if require_length and "length" in params:
            length = try_float(params.get("length"))
            if length is None or not math.isfinite(length) or length <= 0:
                issues.append(
                    issue(
                        "error",
                        "JV2-VAR-035",
                        f"{path}.distribution.parameters.length",
                        f"Bridson requires positive length, got {params.get('length')!r}",
                    )
                )
        if require_num and "num" in params:
            num = params.get("num")
            num_value = try_float(num)
            if (
                num_value is None
                or not math.isfinite(num_value)
                or not num_value.is_integer()
                or num_value < 1
            ):
                issues.append(
                    issue(
                        "error",
                        "JV2-VAR-036",
                        f"{path}.distribution.parameters.num",
                        f"Grid requires integer num ≥ 1, got {num!r}",
                    )
                )

        if dist_type in {"Normal", "Log-Normal"} and "stddev" in params:
            std = try_float(params.get("stddev"))
            if std is None or std <= 0:
                issues.append(
                    issue(
                        "error",
                        "JV2-VAR-037",
                        f"{path}.distribution.parameters.stddev",
                        f"expected positive number, got {params.get('stddev')!r}",
                    )
                )

        if dist_type == "Binomial":
            n_raw = params.get("n")
            n_value = try_float(n_raw) if "n" in params else None
            if (
                n_value is None
                or not math.isfinite(n_value)
                or not n_value.is_integer()
                or n_value < 0
            ):
                issues.append(
                    issue(
                        "error",
                        "JV2-VAR-038",
                        f"{path}.distribution.parameters.n",
                        f"expected a non-negative integer, got {n_raw!r}",
                    )
                )
            p_raw = params.get("p")
            p_value = try_float(p_raw) if "p" in params else None
            if p_value is None or not math.isfinite(p_value) or not 0.0 <= p_value <= 1.0:
                issues.append(
                    issue(
                        "error",
                        "JV2-VAR-039",
                        f"{path}.distribution.parameters.p",
                        f"expected a probability in [0, 1], got {p_raw!r}",
                    )
                )

        if dist_type == "Poisson":
            value = try_float(params.get("lambda")) if "lambda" in params else None
            if value is None or not math.isfinite(value) or value < 0:
                issues.append(
                    issue(
                        "error",
                        "JV2-VAR-040",
                        f"{path}.distribution.parameters.lambda",
                        f"expected a non-negative number, got {params.get('lambda')!r}",
                    )
                )

        positive_pairs = {
            "Beta": ("alpha", "beta"),
            "Exponential": ("rate",),
            "Gamma": ("shape", "scale"),
        }
        for parameter in positive_pairs.get(dist_type, ()):
            value = try_float(params.get(parameter)) if parameter in params else None
            if value is None or not math.isfinite(value) or value <= 0:
                issues.append(
                    issue(
                        "error",
                        "JV2-VAR-041",
                        f"{path}.distribution.parameters.{parameter}",
                        f"expected a positive number, got {params.get(parameter)!r}",
                    )
                )

        valid_count += 1

    if require_nonempty and valid_count == 0 and raw_vars:
        # All entries invalid — already reported per entry; keep a summary only if none.
        pass

    _ = method  # reserved for method-specific variable rules
    return issues


__all__ = ["DISTRIBUTION_TYPES", "sample_namespace", "validate_variables"]
