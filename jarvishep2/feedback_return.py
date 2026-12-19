#!/usr/bin/env python3
"""Projected flat hep:feedback records (D13.8).

Wire default::

    {"uuid": "...", "logL": -12.34}

The versioned likelihood feedback distinguishes zero density from evaluation failure.
Flat optimizer failures carry evaluation_outcome=failed even without logL.
Extra optimizer fields are top-level siblings, never a nested observables bag.
Sample lifecycle ``status`` stays on the archive path. Finite samplers use
a separate compact terminal projection on the feedback channel:
``{uuid, sample_index, terminal_status}``, without likelihood fields.
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping
from typing import Any

# Wire key for total log-likelihood (maps from sample observables["LogL"]).
WIRE_LOGL_KEY = "logL"
# Retain the wire identifier originally introduced for generational plugins.
LIKELIHOOD_FEEDBACK_VERSION = "plugin_feedback_version"


def uses_log_density(method: str) -> bool:
    """True for samplers that consume a log density in their transitions."""
    from jarvishep2.sampler_catalog import spec_for

    spec = spec_for(method)
    return bool(spec and (spec.mcmc or spec.nested or (spec.is_plugin and not spec.stateless)))

_INF_STRINGS = {
    "-inf": float("-inf"),
    "-infinity": float("-inf"),
    "+inf": float("inf"),
    "+infinity": float("inf"),
    "inf": float("inf"),
    "infinity": float("inf"),
    "nan": float("nan"),
}


def encode_feedback_float(value: float) -> float | str:
    """JSON-friendly encoding for non-finite floats (msgpack may keep native floats)."""
    x = float(value)
    if math.isnan(x):
        return "nan"
    if math.isinf(x):
        return "-inf" if x < 0 else "+inf"
    return x


def decode_feedback_float(value: Any, *, default: float = float("-inf")) -> float:
    """Decode a feedback scalar to float (−∞ default when unusable)."""
    if value is None:
        return float(default)
    if isinstance(value, (float, int)) and not isinstance(value, bool):
        x = float(value)
        if math.isnan(x):
            return float(default)
        return x
    if isinstance(value, str):
        text = value.strip().lower().replace("∞", "inf")
        if text in _INF_STRINGS:
            x = _INF_STRINGS[text]
            if math.isnan(x):
                return float(default)
            return x
        try:
            x = float(text)
        except ValueError:
            return float(default)
        if math.isnan(x):
            return float(default)
        return x
    try:
        x = float(value)
    except (TypeError, ValueError):
        return float(default)
    if math.isnan(x):
        return float(default)
    return x


def extract_logl_total(observables: Mapping[str, Any] | None) -> float | None:
    """Read total LogL from sample observables (LogL or sum of LogL* terms)."""
    if not isinstance(observables, Mapping):
        return None
    if "LogL" in observables:
        try:
            x = float(observables["LogL"])
        except (TypeError, ValueError):
            return None
        if math.isnan(x):
            return None
        return x
    terms: list[float] = []
    for key, value in observables.items():
        name = str(key)
        if name == "LogL" or not name.startswith("LogL"):
            continue
        try:
            terms.append(float(value))
        except (TypeError, ValueError):
            continue
    if not terms:
        return None
    total = float(sum(terms))
    if math.isnan(total):
        return None
    return total


def _is_feedback_scalar(value: Any) -> bool:
    if isinstance(value, bool):
        return True
    if isinstance(value, (int, float)):
        return True
    if isinstance(value, str):
        return len(value) <= 512
    return False


def build_feedback_record(
    sample: Any,
    *,
    spec: Mapping[str, Any] | None = None,
    terminal_version: int | None = None,
) -> dict[str, Any]:
    """Build a flat feedback dict for ``hep:feedback``."""
    policy = dict(spec or {})
    mode = str(policy.get("mode") or "minimal").strip().lower()
    if mode == "all":
        mode = "all_flat"
    include_logl = bool(policy.get("include_logl", True))

    uuid = str(getattr(sample, "uuid", "") or "")
    if not uuid and isinstance(sample, Mapping):
        uuid = str(sample.get("uuid") or "")
    out: dict[str, Any] = {"uuid": uuid}

    obs: Mapping[str, Any]
    params: Mapping[str, Any]
    if isinstance(sample, Mapping):
        obs = dict(sample.get("observables") or {})
        params = dict(sample.get("params") or {})
    else:
        obs = dict(getattr(sample, "observables", None) or {})
        params = dict(getattr(sample, "params", None) or {})
    bag = {**params, **obs}
    lifecycle = sample.get("status") if isinstance(sample, Mapping) else getattr(sample, "status", None)
    if terminal_version is None and lifecycle == "Failed":
        # Optimizers can score input coordinates alone. Do not expose partial
        # outputs, and signal failure independently of the requested fields.
        out["evaluation_outcome"] = "failed"
        if include_logl:
            out[WIRE_LOGL_KEY] = encode_feedback_float(float("-inf"))
        return out
    if terminal_version is not None:
        if terminal_version != 1:
            raise ValueError("unsupported likelihood feedback version")
        from jarvishep2.likelihood import require_log_density

        score = None
        if lifecycle == "Completed":
            try:
                score = require_log_density(obs.get("LogL"))
            except ValueError:
                pass
        out[LIKELIHOOD_FEEDBACK_VERSION] = terminal_version
        out["evaluation_outcome"] = "ok" if score is not None else "failed"
        out["score_present"] = score is not None
        out[WIRE_LOGL_KEY] = encode_feedback_float(score) if score is not None else None

    if include_logl and terminal_version is None:
        logl = extract_logl_total(obs)
        out[WIRE_LOGL_KEY] = encode_feedback_float(
            float(logl) if logl is not None else float("-inf")
        )

    if mode == "minimal":
        return out

    if mode == "fields":
        names = [str(n) for n in (policy.get("fields") or [])]
    elif mode == "all_flat":
        names = [
            str(k)
            for k in bag.keys()
            if str(k) not in {"uuid", WIRE_LOGL_KEY, "LogL", "status"}
        ]
    else:
        raise ValueError(
            f"unknown feedback_return mode: {mode!r} "
            "(expected minimal|fields|all_flat)"
        )

    for name in names:
        if name in {"uuid", WIRE_LOGL_KEY, "status", "observables",
                    LIKELIHOOD_FEEDBACK_VERSION, "evaluation_outcome", "score_present"}:
            continue
        if name not in bag:
            continue
        value = bag[name]
        if not _is_feedback_scalar(value):
            continue
        key = WIRE_LOGL_KEY if name == "LogL" else name
        if key == WIRE_LOGL_KEY and WIRE_LOGL_KEY in out:
            continue
        if isinstance(value, float) and (math.isnan(value) or math.isinf(value)):
            out[key] = encode_feedback_float(value)
        else:
            out[key] = value
    return out


def normalize_feedback_record(record: Mapping[str, Any] | None) -> dict[str, Any]:
    """Normalize a pulled feedback record to flat floats (legacy nested tolerated)."""
    if not isinstance(record, Mapping):
        return {}
    raw = dict(record)
    out: dict[str, Any] = {"uuid": str(raw.get("uuid") or "")}

    # Legacy nested bag: promote LogL / scalars if flat logL absent.
    nested = raw.get("observables")
    if isinstance(nested, Mapping):
        if WIRE_LOGL_KEY not in raw and "LogL" not in raw:
            logl = extract_logl_total(nested)
            if logl is not None:
                out[WIRE_LOGL_KEY] = float(logl)
        for key, value in nested.items():
            name = str(key)
            if name in {"uuid", "status", "observables"}:
                continue
            wire = WIRE_LOGL_KEY if name == "LogL" else name
            if wire not in raw and wire not in out and _is_feedback_scalar(value):
                out[wire] = value

    for key, value in raw.items():
        if key in {"status", "observables"}:
            continue
        if key == "uuid":
            continue
        if key == "LogL":
            out.setdefault(WIRE_LOGL_KEY, value)
            continue
        out[key] = value

    if WIRE_LOGL_KEY in out and not raw.get(LIKELIHOOD_FEEDBACK_VERSION):
        out[WIRE_LOGL_KEY] = decode_feedback_float(out[WIRE_LOGL_KEY])
    if raw.get(LIKELIHOOD_FEEDBACK_VERSION) and out.get(WIRE_LOGL_KEY) == "-inf":
        out[WIRE_LOGL_KEY] = float("-inf")
    return out


def terminal_log_density(record: Mapping[str, Any]) -> float | None:
    """Read a typed terminal score, including a valid negative infinity."""
    from jarvishep2.likelihood import require_log_density

    if (record.get(LIKELIHOOD_FEEDBACK_VERSION) != 1
            or record.get("evaluation_outcome") != "ok"
            or record.get("score_present") is not True):
        return None
    value = record.get(WIRE_LOGL_KEY)
    try:
        return require_log_density(-math.inf if value == "-inf" else value)
    except ValueError:
        return None


def feedback_logl(record: Mapping[str, Any] | None) -> float:
    """Return logL from a (possibly legacy) feedback record; default −∞."""
    norm = normalize_feedback_record(record)
    if WIRE_LOGL_KEY not in norm:
        return float("-inf")
    return decode_feedback_float(norm[WIRE_LOGL_KEY])


def is_unusable_logl(logl: float) -> bool:
    """True when logL is non-finite (nan or ±inf) — treat as failed proposal."""
    x = float(logl)
    return math.isnan(x) or math.isinf(x)


def resolve_feedback_return(
    config: Mapping[str, Any] | None,
    *,
    sampler: Any = None,
    method: str | None = None,
) -> dict[str, Any]:
    """Resolve worker_config['feedback_return'] from YAML / sampler / defaults."""
    cfg = dict(config or {})
    sampling = cfg.get("Sampling") if isinstance(cfg.get("Sampling"), Mapping) else {}
    sampling = dict(sampling or {})

    explicit = sampling.get("FeedbackReturn")
    if getattr(sampler, "is_generational_plugin", False):
        required = _normalize_spec(sampler.feedback_return_spec())
        requested = _normalize_spec(explicit) if isinstance(explicit, Mapping) and explicit else required
        if not requested["include_logl"]:
            raise ValueError("generational plugins require FeedbackReturn.include_logl: true")
        modes = {required["mode"], requested["mode"]}
        fields = list(dict.fromkeys(required["fields"] + requested["fields"]))
        return {"mode": "all_flat" if "all_flat" in modes else "fields" if fields else "minimal",
                "fields": fields, "include_logl": True}
    if isinstance(explicit, Mapping) and explicit:
        requested = _normalize_spec(explicit)
        selected = str(method or getattr(sampler, "method", "") or sampling.get("Method") or "")
        if not requested["include_logl"] and uses_log_density(selected):
            raise ValueError(f"{selected} requires FeedbackReturn.include_logl: true")
        return requested

    if sampler is not None and hasattr(sampler, "feedback_return_spec"):
        try:
            spec = sampler.feedback_return_spec()
        except Exception:
            spec = None
        if isinstance(spec, Mapping) and spec:
            return _normalize_spec(dict(spec))

    method_name = str(
        method
        or getattr(sampler, "method", "")
        or sampling.get("Method")
        or ""
    ).strip()
    return _normalize_spec(_default_spec_for_method(method_name, sampling=sampling, cfg=cfg))


def _normalize_spec(raw: Mapping[str, Any]) -> dict[str, Any]:
    mode = str(raw.get("mode") or "minimal").strip().lower()
    if mode == "all":
        mode = "all_flat"
    if mode not in {"minimal", "fields", "all_flat"}:
        raise ValueError(
            f"FeedbackReturn.mode must be minimal|fields|all_flat, got {mode!r}"
        )
    fields = [str(x) for x in (raw.get("fields") or [])]
    include_logl = bool(raw.get("include_logl", True))
    if mode == "fields" and not fields and not include_logl:
        raise ValueError(
            "FeedbackReturn mode=fields requires non-empty fields "
            "or include_logl: true"
        )
    return {
        "mode": mode,
        "fields": fields,
        "include_logl": include_logl,
    }


def _default_spec_for_method(
    method: str,
    *,
    sampling: Mapping[str, Any],
    cfg: Mapping[str, Any],
) -> dict[str, Any]:
    name = str(method or "").strip()
    lower = name.lower()
    # AdaptiveBridson: request target expression symbols as flat fields.
    if lower in {"adaptivebridson", "adaptive_bridson"}:
        fields = _target_expression_fields(sampling, cfg)
        return {
            "mode": "fields" if fields else "minimal",
            "fields": fields,
            "include_logl": True,
        }
    # Everything feedback-driven defaults to minimal uuid+logL.
    return {"mode": "minimal", "fields": [], "include_logl": True}


_SYMBOL_RE = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\b")


def _target_expression_fields(
    sampling: Mapping[str, Any],
    cfg: Mapping[str, Any],
) -> list[str]:
    # AdaptiveBridson knobs live under Sampling.Bounds only.
    block = sampling.get("Bounds") if isinstance(sampling.get("Bounds"), Mapping) else {}
    if not isinstance(block, Mapping) or not block:
        # Allow a raw Bounds mapping passed as cfg in unit tests.
        maybe = cfg.get("Bounds") if isinstance(cfg, Mapping) else None
        block = maybe if isinstance(maybe, Mapping) else {}
    if not isinstance(block, Mapping):
        return []
    expr = str(
        block.get("target_expression")
        or block.get("TargetExpression")
        or block.get("target")
        or ""
    ).strip()
    if not expr:
        return []
    # Lightweight free-symbol scrape (no sympy dependency here).
    reserved = {
        "and",
        "or",
        "not",
        "if",
        "else",
        "True",
        "False",
        "None",
        "abs",
        "min",
        "max",
        "sin",
        "cos",
        "tan",
        "exp",
        "log",
        "sqrt",
        "pi",
        "e",
    }
    names: list[str] = []
    seen: set[str] = set()
    for match in _SYMBOL_RE.finditer(expr):
        token = match.group(1)
        if token in reserved or token in seen:
            continue
        seen.add(token)
        # Wire uses logL; request LogL from bag maps to logL in builder.
        names.append(token)
    return names


__all__ = [
    "WIRE_LOGL_KEY",
    "LIKELIHOOD_FEEDBACK_VERSION",
    "terminal_log_density",
    "uses_log_density",
    "build_feedback_record",
    "decode_feedback_float",
    "encode_feedback_float",
    "extract_logl_total",
    "feedback_logl",
    "is_unusable_logl",
    "normalize_feedback_record",
    "resolve_feedback_return",
]
