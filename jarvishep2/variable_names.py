"""Shared, configuration-time checks for the Sample namespace."""

import builtins
from functools import cache
import keyword
from pathlib import Path
from types import BuiltinFunctionType

import yaml


RULES_FILE = Path(__file__).with_name("card") / "reserved_variables.yaml"


@cache
def _rules():
    import sympy
    from jarvishep2.inner_func import EXPRESSION_CONSTANTS

    # SymPy also resolves Python built-in functions (e.g. min, max, sum).
    functions = {k for k, v in vars(builtins).items() if isinstance(v, BuiltinFunctionType)}
    sources = {"jarvis_constants": EXPRESSION_CONSTANTS, "python_keywords": keyword.kwlist,
               "parser_names": functions.union(sympy.__all__)}
    definitions, expressions = {}, {}
    for rule in yaml.safe_load(RULES_FILE.read_text(encoding="utf-8")):
        scope = rule.get("scope")
        if scope not in (None, "constant", "expression", "likelihood", "mcmc", "nuisance", "feedback"):
            raise ValueError(f"Unknown scope {scope!r} in {RULES_FILE}")
        target = expressions if scope == "expression" else definitions
        names = rule.get("names", [])
        if not isinstance(names, list) or not rule.get("reason"):
            raise ValueError(f"Expected a name list and reason in {RULES_FILE}")
        if "include" in rule:
            names = [*names, *sources[rule["include"]]]
        for name in names:
            if not isinstance(name, str) or name in target:
                raise ValueError(f"Invalid or duplicate name {name!r} in {RULES_FILE}")
            target[name] = rule
    return definitions, expressions


def is_expression_constant(name):
    return _rules()[0].get(name, {}).get("scope") == "constant"


def generated_names(sampling):
    """Names that Jarvis itself supplies in the current scan."""
    from jarvishep2.sampler_catalog import spec_for

    scopes = set()
    if sampling.get("LogLikelihood"):
        scopes.add("likelihood")
    if sampling.get("Nuisance"):
        scopes.add("nuisance")
    method = str(sampling.get("Method") or "").strip()
    if method and getattr(spec_for(method), "mcmc", False):
        scopes.add("mcmc")
    return {name for name, rule in _rules()[0].items() if rule.get("scope") in scopes}


def expression_conflicts(names):
    """Only free symbols count, never the function in a call."""
    rules = _rules()[1]
    for name in names:
        if name in rules:
            yield name, rules[name]["reason"]


def variable_conflict(name, sampling, path):
    """Return a diagnostic code and reason for a declared Sample field."""
    parameter = path.startswith(("Sampling.Variables[", "Sampling.Mapper[", "Sampling.Nuisance.variables["))
    if parameter and not name.isidentifier():
        return "JV2-VAR-014", f"Variable {name!r} is not a single expression identifier."
    rule = _rules()[0].get(name)
    if not rule:
        return None
    if rule.get("replay_metadata") and path == "Sampling.Bounds.path":
        return None
    scope = rule.get("scope")
    if scope in ("mcmc", "nuisance") and name not in generated_names(sampling):
        return None
    elif scope == "likelihood":
        if path.startswith("Sampling.LogLikelihood["):
            return None
        # An external module can supply the total directly without a likelihood step.
        if not sampling.get("LogLikelihood") and path.startswith(("Calculators.", "Operas.")):
            return None
    elif scope == "feedback":
        from jarvishep2.feedback_return import resolve_feedback_return

        policy = sampling.get("FeedbackReturn") or resolve_feedback_return({"Sampling": sampling})
        mode = str(policy.get("mode") or "minimal").strip().lower()
        fields = policy.get("fields")
        selected = mode == "fields" and isinstance(fields, (list, tuple)) and name in fields
        if mode not in ("all", "all_flat") and not selected:
            return None
    code = rule.get("code", "JV2-VAR-014")
    if path.startswith("Sampling.Mapper["):
        code = rule.get("mapper_code", "JV2-MAP-006")
    return code, f"Variable {name!r} is reserved. {rule['reason']}"
