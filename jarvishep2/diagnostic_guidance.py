"""Actionable, stable guidance for task-card validation diagnostics.

This module intentionally has no dependency on the validation-report classes so
every contract can use it without creating an import cycle.
"""

from __future__ import annotations

import re


DISTRIBUTION_EXAMPLES = {
    "Beta": {"alpha": 2.0, "beta": 5.0},
    "Binomial": {"n": 10, "p": 0.5},
    "Exponential": {"rate": 1.0},
    "Flat": {"min": 0.0, "max": 1.0},
    "Gamma": {"shape": 2.0, "scale": 1.0},
    "Log": {"min": 1.0e-3, "max": 1.0e3},
    "Log-Normal": {"mean": 0.0, "stddev": 1.0},
    "Logit": {"location": 0.0, "scale": 1.0},
    "Normal": {"mean": 0.0, "stddev": 1.0},
    "Poisson": {"lambda": 1.0},
}

_VARIABLE_EXAMPLE = """Variables:
  - name: x
    distribution:
      type: Flat
      parameters: {min: 0.0, max: 1.0}"""

_METHOD_EXAMPLE = """Sampling:
  Method: Random
  Bounds:
    point_number: 100
    seed: 0
  Variables:
    - name: x
      distribution:
        type: Flat
        parameters: {min: 0.0, max: 1.0}"""

_GUIDANCE_BY_PREFIX: tuple[tuple[str, str, str | None], ...] = (
    ("Sampling.Method", "Set Method to one of the methods listed in the error, then add that method's required Bounds fields.", _METHOD_EXAMPLE),
    ("Sampling.Variables", "Provide a non-empty YAML list of variable mappings; each variable needs name and distribution.", _VARIABLE_EXAMPLE),
    ("Sampling.Bounds.path", "Provide the path to the fixed-point CSV file under Bounds.", "Bounds:\n  path: points.csv"),
    ("Sampling.Bounds", "Put method-specific sampler knobs under Bounds (radius, point_number, seed, CSV path, dynesty kwargs, …).", "Bounds:\n  point_number: 100\n  seed: 0"),
    ("Sampling.CSV", "CSV settings moved to Sampling.Bounds; use Bounds.path (and optional variables).", "Bounds:\n  path: points.csv"),
    ("Sampling.Radius", "radius moved to Sampling.Bounds.radius.", "Bounds:\n  radius: 0.1\n  max_attempt: 30"),
    ("Sampling.MaxAttempt", "max_attempt moved to Sampling.Bounds.max_attempt.", "Bounds:\n  radius: 0.1\n  max_attempt: 30"),
    ("Sampling.Point number", "point_number moved to Sampling.Bounds.point_number.", "Bounds:\n  point_number: 100"),
    ("Sampling.Seed", "seed moved to Sampling.Bounds.seed.", "Bounds:\n  seed: 0"),
    ("Sampling.AdaptiveBridson", "AdaptiveBridson knobs moved under Sampling.Bounds (no nested AdaptiveBridson block).", "Bounds:\n  target_expression: f\n  target_value: 0.12"),
    ("Calculators.Modules", "Use a module mapping with name; add execution when this module runs an external calculator.", "Modules:\n  - name: MyCalculator\n    execution:\n      path: .\n      commands: [\"./run.sh\"]"),
    ("Operas.Modules", "Use an Opera module mapping with name and operator.", "Modules:\n  - name: likelihood\n    operator: package.module.function"),
    ("EnvReqs.V2.redis", "Use a Redis mapping with host, port, and db only when overriding defaults.", "redis:\n  host: 127.0.0.1\n  port: 6379\n  db: 0"),
    ("EnvReqs.V2.sample_directory", "Use an integer from 0 to 9 for compress_level and positive integers for limit, width and start_bucket.", "EnvReqs:\n  V2:\n    sample_directory:\n      enabled: true\n      limit: 200\n      width: 6"),
    ("EnvReqs.V2.archiver", "Use an archiver mapping and choose a supported mode.", "archiver:\n  mode: process"),
    ("EnvReqs.V2.check_modules", "Use a check_modules mapping containing only data, n_samples and timeout_sec.", "check_modules:\n  n_samples: 1\n  timeout_sec: 60"),
    ("EnvReqs.V2", "Use a mapping and keep only documented V2 runtime settings.", "V2:\n  workers: 4\n  batch_size: 1"),
)


def guidance_for(code: str, path: str, message: str) -> tuple[str, str | None]:
    """Return a concrete correction direction for every V2 diagnostic."""
    if code == "JV2-SCH-002":
        return (
            "Correct type to a registered format, or add its local schema and Portal adapter together.",
            "type: JSON",
        )
    if code in {"JV2-MTH-002", "JV2-MTH-003", "JV2-MTH-040"}:
        return "Choose an implemented Method, then provide its required Bounds configuration.", _METHOD_EXAMPLE
    if code == "JV2-MTH-001":
        return (
            "Move this sampler setting under Sampling.Bounds; top-level Sampling no longer accepts method knobs.",
            "Bounds:\n  seed: 0",
        )
    if code in {"JV2-MTH-010", "JV2-MTH-011"}:
        return "Set Sampling.Bounds.radius to a positive number for Bridson sampling.", "Bounds:\n  radius: 0.1\n  max_attempt: 30"
    if code in {"JV2-MTH-012", "JV2-MTH-013"}:
        return "Set Sampling.Bounds.max_attempt to an integer of at least 1 for Bridson sampling.", "Bounds:\n  radius: 0.1\n  max_attempt: 30"
    if code in {"JV2-MTH-020", "JV2-MTH-021"}:
        return "Set Sampling.Bounds.point_number to an integer of at least 1.", "Bounds:\n  point_number: 100"
    if code in {"JV2-MTH-030", "JV2-MTH-031"}:
        return "Provide the path to the fixed-point CSV file under Sampling.Bounds.", "Bounds:\n  path: points.csv"
    if code in {"JV2-MTH-041", "JV2-MTH-042"}:
        return "Set target_expression and target_value under Sampling.Bounds for AdaptiveBridson.", "Bounds:\n  target_expression: f\n  target_value: 0.12"
    if code == "JV2-MTH-050":
        return (
            "Add num_chains, num_iters, and a scalar or per-chain proposal_scale under Sampling.Bounds for ToyMCMC.",
            "Bounds:\n  num_chains: 4\n  num_iters: 2000\n  proposal_scale: 0.2",
        )
    if code in {"JV2-MTH-051", "JV2-MTH-052"}:
        return "Set the ToyMCMC chain count and iteration count to positive integers.", "Bounds:\n  num_chains: 4\n  num_iters: 2000"
    if code == "JV2-MTH-053":
        return (
            "Set proposal_scale to a positive scalar, a one-item list, or one value per ToyMCMC chain.",
            "Bounds:\n  num_chains: 4\n  proposal_scale: [0.10, 0.15, 0.25, 0.40]",
        )
    if code == "JV2-MTH-055":
        return (
            "Use one broadcast proposal_scale value or exactly one value per ToyMCMC chain.",
            "Bounds:\n  num_chains: 4\n  proposal_scale: [0.2, 0.2, 0.2, 0.2]",
        )
    if code == "JV2-MTH-056":
        return "Use a non-negative integer seed for ToyMCMC.", "Bounds:\n  seed: 0"
    if code == "JV2-MTH-060":
        return (
            "Add num_chains (>=2), num_iters, proposal_scale, and temperature_ladder "
            "under Sampling.Bounds for PTMCMC.",
            "Bounds:\n  num_chains: 4\n  num_iters: 2000\n  proposal_scale: 0.2\n"
            "  temperature_ladder: [1.0, 2.0, 4.0, 8.0]\n  exchange_interval: 1",
        )
    if code in {"JV2-MTH-061", "JV2-MTH-062"}:
        return (
            "Set PTMCMC num_chains (>= 2) and num_iters to positive integers.",
            "Bounds:\n  num_chains: 4\n  num_iters: 2000",
        )
    if code in {"JV2-MTH-063", "JV2-MTH-066"}:
        return (
            "Use a positive proposal_scale scalar, or a list with one value or one value per PTMCMC replica.",
            "Bounds:\n  proposal_scale: [0.10, 0.15, 0.25, 0.40]",
        )
    if code in {"JV2-MTH-064", "JV2-MTH-067", "JV2-MTH-068", "JV2-MTH-069"}:
        return (
            "Set temperature_ladder to a strictly increasing list of length num_chains "
            "starting at 1.0.",
            "Bounds:\n  num_chains: 4\n  temperature_ladder: [1.0, 2.0, 4.0, 8.0]",
        )
    if code == "JV2-MTH-070":
        return (
            "Set exchange_interval to an integer >= 1.",
            "Bounds:\n  exchange_interval: 1",
        )
    if code == "JV2-MTH-071":
        return "Use a non-negative integer seed for PTMCMC.", "Bounds:\n  seed: 0"
    if code == "JV2-MTH-072":
        return (
            "Set stretch_a to a number greater than 1 for PTEnsemble.",
            "Bounds:\n  stretch_a: 2.0",
        )
    if code == "JV2-MTH-080":
        return (
            "Add num_chains, num_iters, and a scalar or per-chain proposal_scale under Sampling.Bounds for MCMC.",
            "Bounds:\n  num_chains: 4\n  num_iters: 2000\n  proposal_scale: 0.2",
        )
    if code in {"JV2-MTH-081", "JV2-MTH-082"}:
        return "Set the MCMC chain count and iteration count to positive integers.", "Bounds:\n  num_chains: 4\n  num_iters: 2000"
    if code in {"JV2-MTH-083", "JV2-MTH-085"}:
        return (
            "Set proposal_scale to a positive scalar, a one-item list, or one value per MCMC chain.",
            "Bounds:\n  num_chains: 4\n  proposal_scale: 0.2",
        )
    if code == "JV2-MTH-086":
        return "Use a non-negative integer seed for MCMC.", "Bounds:\n  seed: 0"
    if code == "JV2-MTH-090":
        return (
            "Add num_chains, num_iters, and proposal_scale under Sampling.Bounds for AMMCMC.",
            "Bounds:\n  num_chains: 4\n  num_iters: 2000\n  proposal_scale: 0.2\n  adapt_enabled: true",
        )
    if code in {"JV2-MTH-091", "JV2-MTH-092"}:
        return "Set AMMCMC num_chains and num_iters to positive integers.", "Bounds:\n  num_chains: 4\n  num_iters: 2000"
    if code in {"JV2-MTH-093", "JV2-MTH-094"}:
        return (
            "Use a positive proposal_scale scalar or one value per AMMCMC chain.",
            "Bounds:\n  proposal_scale: 0.2",
        )
    if code == "JV2-MTH-095":
        return "Use a non-negative integer seed for AMMCMC.", "Bounds:\n  seed: 0"
    if code in {"JV2-MTH-096", "JV2-MTH-097", "JV2-MTH-098"}:
        return (
            "Set adapt_start_iter and adapt_window to integers >= 1, adapt_eps >= 0, and adapt_scale > 0.",
            "Bounds:\n  adapt_enabled: true\n  adapt_start_iter: 100\n  adapt_window: 25\n  adapt_eps: 1.0e-6\n  adapt_scale: 2.38",
        )
    if code == "JV2-MTH-100":
        return (
            "Add num_chains, num_iters, and proposal_scale under Sampling.Bounds for DRAM.",
            "Bounds:\n  num_chains: 4\n  num_iters: 2000\n  proposal_scale: 0.2\n  dr_steps: 2",
        )
    if code in {"JV2-MTH-101", "JV2-MTH-102"}:
        return "Set DRAM num_chains and num_iters to positive integers.", "Bounds:\n  num_chains: 4\n  num_iters: 2000"
    if code in {"JV2-MTH-103", "JV2-MTH-104"}:
        return (
            "Use a positive proposal_scale scalar or one value per DRAM chain.",
            "Bounds:\n  proposal_scale: 0.2",
        )
    if code == "JV2-MTH-105":
        return "Use a non-negative integer seed for DRAM.", "Bounds:\n  seed: 0"
    if code == "JV2-MTH-106":
        return (
            "Set DRAM adapt_start_iter and adapt_window to integers >= 1, adapt_eps >= 0, and adapt_scale > 0.",
            "Bounds:\n  adapt_start_iter: 100\n  adapt_window: 25\n  adapt_scale: 2.38",
        )
    if code == "JV2-MTH-107":
        return "Set dr_steps to an integer >= 1.", "Bounds:\n  dr_steps: 2"
    if code == "JV2-MTH-108":
        return (
            "Set dr_scale_factors to a list of positive numbers, one per delayed-rejection stage.",
            "Bounds:\n  dr_scale_factors: [1.0, 0.5]",
        )
    if code == "JV2-MTH-110":
        return (
            "Add num_chains (>=2), num_iters, and proposal_scale under Sampling.Bounds for EnsembleMCMC.",
            "Bounds:\n  num_chains: 8\n  num_iters: 2000\n  proposal_scale: 0.2\n  stretch_a: 2.0",
        )
    if code in {"JV2-MTH-111", "JV2-MTH-112"}:
        return (
            "Set EnsembleMCMC num_chains (>= 2) and num_iters to positive integers.",
            "Bounds:\n  num_chains: 8\n  num_iters: 2000",
        )
    if code in {"JV2-MTH-113", "JV2-MTH-114"}:
        return (
            "Use a positive proposal_scale scalar or one value per EnsembleMCMC walker.",
            "Bounds:\n  proposal_scale: 0.2",
        )
    if code == "JV2-MTH-115":
        return "Use a non-negative integer seed for EnsembleMCMC.", "Bounds:\n  seed: 0"
    if code == "JV2-MTH-116":
        return (
            "Set stretch_a to a number greater than 1 (emcee convention, default 2.0).",
            "Bounds:\n  stretch_a: 2.0",
        )
    if code == "JV2-MTH-120":
        return (
            "Add num_chains (>=2), num_iters, and proposal_scale under Sampling.Bounds for DEMCMC.",
            "Bounds:\n  num_chains: 8\n  num_iters: 2000\n  proposal_scale: 0.2\n  de_gamma: 0.0",
        )
    if code in {"JV2-MTH-121", "JV2-MTH-122"}:
        return (
            "Set DEMCMC num_chains (>= 2) and num_iters to positive integers.",
            "Bounds:\n  num_chains: 8\n  num_iters: 2000",
        )
    if code in {"JV2-MTH-123", "JV2-MTH-124"}:
        return (
            "Use a positive proposal_scale scalar or one value per DEMCMC walker.",
            "Bounds:\n  proposal_scale: 0.2",
        )
    if code == "JV2-MTH-125":
        return "Use a non-negative integer seed for DEMCMC.", "Bounds:\n  seed: 0"
    if code == "JV2-MTH-126":
        return (
            "Set de_gamma and de_noise to >= 0, and de_crossover to a value in [0, 1].",
            "Bounds:\n  de_gamma: 0.0\n  de_noise: 1.0e-3\n  de_crossover: 1.0",
        )
    if code.startswith("JV2-MAP-"):
        return (
            "Fix Sampling.Mapper: list of {name, expression} over Variables "
            "(and earlier Mapper names only; no observables).",
            "Mapper:\n  - name: x\n    expression: \"cos(t)\"\n"
            "  - name: y\n    expression: \"sin(t)\"",
        )
    if code == "JV2-EXP-001":
        return (
            "Check the expression syntax and registered namespace.function name. "
            "Run jopera list to inspect available operators; install the supplying "
            "Operas plug-in before validating or running the task.",
            'expression: "math.add(x, 2)"',
        )
    if code == "JV2-OPR-002":
        return (
            "Operas.Modules.operator must name a callable operator, not a "
            "namespace constant. Put constants in expression / selection / "
            "LogLikelihood text (bare form, no parentheses).",
            'expression: "(mz - pdg.mZ) / pdg.mZ"',
        )
    # Parameter-level codes must win over the Sampling.Variables list prefix
    # (D21.14: JV2-VAR-031 used to suggest "provide a non-empty variable list").
    if code == "JV2-VAR-031":
        match = re.search(r"for type ([\w-]+):\s*(.+)$", message)
        keys = match[2] if match else "the keys named in the error"
        params = dict(DISTRIBUTION_EXAMPLES.get(match[1], {})) if match else {}
        for key, value in (("num", 10), ("length", 1.0)):
            if key in keys.split(", "):
                params[key] = value
        example = ", ".join(f"{name}: {value}" for name, value in params.items())
        return (
            f"Add the required distribution parameter(s) under parameters: {keys}. "
            "Preserve existing ranges and other method parameters.",
            "parameters: {" + example + "}" if example else None,
        )
    if code == "JV2-VAR-032":
        return (
            "Rename or remove the unknown distribution parameter; only the allowed "
            "keys listed in the error are valid for this type.",
            None,
        )
    for prefix, suggestion, example in _GUIDANCE_BY_PREFIX:
        if path.startswith(prefix):
            return suggestion, example

    if "unknown key" in message or "unsupported setting" in message:
        return "Remove the misspelled key or rename it to one of the allowed keys listed in the error.", None
    if "expected one of:" in message or "invalid; expected one of:" in message:
        return "Replace the value with one of the allowed values listed in the error; spelling and case matter.", None
    if "expected a mapping" in message:
        return "Replace this scalar/list with an indented YAML mapping (key: value pairs).", None
    if "expected a list" in message:
        return "Replace this value with an indented YAML list whose items start with '- '.", None
    if "expected integer" in message or "expected non-negative integer" in message:
        return "Replace the value with an integer that satisfies the stated range.", None
    if "expected number" in message or "positive number" in message:
        return "Replace the value with a numeric YAML scalar that satisfies the stated range.", None
    if "required" in message or "missing" in message:
        fields = re.findall(r"(?:'([^']+)'|\b([A-Za-z][A-Za-z0-9_ ]*)\b)", message)
        names = [left or right for left, right in fields]
        suffix = f" Add: {names[0]}" if names else ""
        return f"Add the required field at this location.{suffix}", None
    return "Correct the value so it satisfies the constraint stated in the error message.", None


__all__ = ["guidance_for"]
