"""Compile task expressions at the validation gate without evaluating samples."""

import csv
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from jarvishep2.expression import ExpressionContext
from jarvishep2.operas_functions import (
    build_operas_expression_context,
    expression_uses_operas_reference,
)


def _expressions(value: Any, path: str = ""):
    if isinstance(value, Mapping):
        for key, item in value.items():
            child = f"{path}.{key}" if path else str(key)
            # Mapper has its own closed-namespace compiler and diagnostics.
            if key in {"Mapper", "mapper", "kwargs", "sampler", "run_nested", "options"}:
                continue
            if key in {"expression", "selection", "target_expression"} and isinstance(item, str):
                yield child, item
            elif isinstance(item, (Mapping, list)):
                yield from _expressions(item, child)
    elif isinstance(value, list):
        for index, item in enumerate(value):
            yield from _expressions(item, f"{path}[{index}]")


def _symbols(value: Any) -> set[str]:
    names: set[str] = set()
    if isinstance(value, Mapping):
        name = value.get("name")
        if isinstance(name, str) and name.isidentifier():
            names.add(name)
        for item in value.values():
            names.update(_symbols(item))
    elif isinstance(value, list):
        for item in value:
            names.update(_symbols(item))
    return names


def _declared_names(config):
    """Use sample producers, excluding input port labels and module names."""
    from jarvishep2.cardload.contracts.variables import _sample_definitions
    from jarvishep2.task_config import resolve_sampling_path

    card = getattr(config, "raw_task_card", config)
    sampling = card.get("Sampling") or {}
    names = {name.strip() for name, _ in _sample_definitions(card) if isinstance(name, str)}
    if sampling.get("LogLikelihood"):
        names.add("LogL")
    if sampling.get("Method") == "CSV":
        bounds = sampling.get("Bounds") or {}
        if not bounds.get("variables"):
            # Without explicit columns the header defines the parameter names.
            # An unavailable source leaves the namespace open.
            try:
                path = Path(resolve_sampling_path(config, bounds["path"]))
                if not path.is_file():
                    return None
                with path.open(encoding=bounds.get("encoding", "utf-8"), newline="") as stream:
                    header = next(csv.reader(stream, delimiter=bounds.get("delimiter", ",")))
                names.update(name.strip() for name in header)
            except (OSError, LookupError, ValueError, TypeError, csv.Error, StopIteration):
                return None
    return names


def validate_expressions(config: Mapping[str, Any], *, check_names: bool = True):
    from jarvishep2.task_validation import issue

    # Limit the walk to execution blocks; arbitrary plug-in/CLI options are opaque.
    sampling = config.get("Sampling")
    blocks = {key: config[key] for key in ("Operas", "Calculators") if key in config}
    if isinstance(sampling, Mapping):
        blocks["Sampling"] = {key: sampling[key] for key in ("LogLikelihood", "selection") if key in sampling}
        bounds = sampling.get("Bounds")
        if isinstance(bounds, Mapping) and "target_expression" in bounds:
            blocks["Sampling"]["Bounds"] = {"target_expression": bounds["target_expression"]}
    expressions = list(_expressions(blocks))
    symbols = _symbols(config)
    declared = _declared_names(config) if expressions and check_names else None
    internal = ExpressionContext()
    external = None
    issues = []
    for path, expression in expressions:
        try:
            context = internal
            if expression_uses_operas_reference(expression):
                if external is None:
                    external = build_operas_expression_context(required=True)
                context = external
            compiled = context.compile(expression, symbols=symbols)
        except Exception as exc:
            issues.append(issue(
                "error", "JV2-EXP-001", path,
                f"Cannot compile expression {expression!r}: {type(exc).__name__}: {exc}",
            ))
            continue
        if declared is not None:
            missing = sorted(set(compiled.variable_names) - declared)
            if missing:
                issues.append(issue(
                    "warning", "JV2-EXP-002", path,
                    f"No declared source for {', '.join(missing)} in expression {expression!r}.",
                    suggestion="Check variable spelling, Mapper names and output aliases. "
                               "Confirm any values supplied dynamically at runtime.",
                ))
    return issues
