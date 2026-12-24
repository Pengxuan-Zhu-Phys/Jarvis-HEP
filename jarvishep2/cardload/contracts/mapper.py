#!/usr/bin/env python3
"""Sampling.Mapper load-time contracts (D22 / JV2-MAP-*)."""

from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING, Any

from jarvishep2.mapper import (
    MapperError,
    _is_affine_in_sample_vars,
    build_mapper_spec_from_config,
)

if TYPE_CHECKING:
    from jarvishep2.task_validation import ValidationIssue

_MAPPER_EXAMPLE = """Sampling:
  Mapper:
    - name: x
      expression: "cos(t)"
    - name: y
      expression: "sin(t)" """


def validate_mapper(
    config: Mapping[str, Any],
    *,
    method: str | None = None,
) -> list[ValidationIssue]:
    """Validate optional ``Sampling.Mapper`` (pure; no Redis / processes)."""
    from jarvishep2.task_validation import issue

    issues: list[ValidationIssue] = []
    sampling = config.get("Sampling")
    if not isinstance(sampling, Mapping):
        return issues
    if "Mapper" not in sampling:
        return issues

    method_name = (
        str(method).strip()
        if method is not None
        else str(sampling.get("Method") or "").strip()
    )

    try:
        spec = build_mapper_spec_from_config(config)
    except MapperError as exc:
        issues.append(
            issue(
                "error",
                exc.code,
                exc.path,
                exc.message,
                suggestion=_suggestion_for(exc.code),
                example=_MAPPER_EXAMPLE if exc.code.startswith("JV2-MAP-00") else None,
            )
        )
        return issues

    n_vars = len(spec.variables)
    n_mapped = len(spec.derive_order)
    if n_mapped == 0:
        return issues

    sample_names = [v.name for v in spec.variables]
    # Call-time lookup: plug-in methods declare `statistical` in their PLUGIN dict.
    from jarvishep2.sampler_catalog import is_statistical

    is_stat = is_statistical(str(method_name or ""))

    if is_stat and n_mapped > n_vars:
        issues.append(
            issue(
                "warning",
                "JV2-MAP-050",
                "Sampling.Mapper",
                (
                    f"dimension expansion: {n_mapped} Mapper parameter(s) from "
                    f"{n_vars} sampling variable(s) with Method {method_name!r}; "
                    "samples lie on a lower-dimensional manifold and the prior is "
                    "defined on Sampling.Variables — supply a Jacobian in "
                    "LogLikelihood if inferring in the mapped space"
                ),
                suggestion=(
                    "Use coverage Methods (Bridson/Random/Grid) for manifold scans, "
                    "or add the Jacobian correction to LogLikelihood yourself."
                ),
            )
        )
    elif is_stat and n_mapped > 0:
        nonlinear = [
            name
            for name in spec.derive_order
            if not _is_affine_in_sample_vars(spec.derive_exprs[name], sample_names)
        ]
        if nonlinear:
            issues.append(
                issue(
                    "warning",
                    "JV2-MAP-051",
                    "Sampling.Mapper",
                    (
                        f"nonlinear reparameterization via Mapper {nonlinear} with "
                        f"Method {method_name!r}; prior remains on Sampling.Variables"
                    ),
                    suggestion=(
                        "If the mapped parameters are the inference coordinates, "
                        "include the absolute Jacobian of the transform in LogLikelihood."
                    ),
                )
            )

    return issues


def _suggestion_for(code: str) -> str:
    return {
        "JV2-MAP-001": (
            "Use Sampling.Mapper as a list of {name, expression} mappings, "
            'for example: Mapper: [{name: x, expression: "cos(t)"}]. '
            "Do not use a free-form name → expression object."
        ),
        "JV2-MAP-002": (
            "Reference only Sampling.Variables names and earlier Mapper names "
            "(observables / LogL / uuid are not visible to Mapper)."
        ),
        "JV2-MAP-003": (
            "Rename the Mapper parameter so it does not shadow a Variable "
            "or duplicate another Mapper name."
        ),
        "JV2-MAP-004": "Break the cycle among Mapper expressions.",
        "JV2-MAP-005": "Rename the Mapper variable to avoid an expression language conflict.",
        "JV2-MAP-006": "Rename the Mapper variable to avoid a Jarvis result field.",
        "JV2-MAP-007": (
            "If the expression uses Jarvis-Operas names (pdg.mZ, math.add, …), "
            "check that Jarvis-Operas is installed and the name is registered; "
            "constants are written without parentheses. Otherwise fix sympy syntax."
        ),
        "JV2-MAP-010": (
            "Remove Sampling.Mapper for Method CSV (v1); parameters come from CSV columns."
        ),
    }.get(code, "Fix Sampling.Mapper according to the error message.")


__all__ = ["validate_mapper"]
