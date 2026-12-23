#!/usr/bin/env python3
"""EnvReqs.V2 / Archiver / sample_directory contracts (D14 L3)."""

from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING, Any

from jarvishep2.cardload.contracts.common import try_bool, try_float, try_int, unknown_keys
from jarvishep2.runtime_config import (
    ARCHIVER_DEFAULTS,
    CHECKPOINT_HEARTBEAT_MIN_SEC,
    CHECKPOINT_KEYS,
    SUPPORTED_ENVREQS_V2_KEYS,
    VALID_ARCHIVER_MODES,
    VALID_SAMPLE_ARTIFACTS,
    normalize_archive_backpressure,
)
from jarvishep2.sample_bucket import SAMPLE_DIRECTORY_DEFAULTS

if TYPE_CHECKING:
    from jarvishep2.task_validation import ValidationIssue

_WORKER_POLICY_KEYS = frozenset({"force_serial_layers", "sample_artifacts"})
_FACTORY_KEYS = frozenset({"watchdog", "archive_backpressure"})
_MONITOR_KEYS = frozenset({"hz"})
_REDIS_KEYS = frozenset({"host", "port", "db"})
_CHECK_MODULES_KEYS = frozenset({"data", "n_samples", "timeout_sec"})
_WATCHDOG_KEYS = frozenset(
    {
        "enabled",
        "stale_sec",
        "poll_interval_sec",
        "max_sample_retries",
        "respawn_cooldown_sec_base",
        "respawn_cooldown_sec_cap",
        "death_window_sec",
        "death_rate_abs_min",
        "death_rate_frac",
        "degraded_frac",
        "pause_grace_sec",
        "inflight_idle_grace_sec",
    }
)
_ARCHIVER_KEYS = frozenset(ARCHIVER_DEFAULTS.keys())
_SAMPLE_DIR_KEYS = frozenset(SAMPLE_DIRECTORY_DEFAULTS.keys())

_VALID_ARCHIVER_STRATEGY = frozenset({"move", "copy"})


def validate_operational_blocks(config: Mapping[str, Any]) -> list[ValidationIssue]:
    from jarvishep2.task_validation import issue

    issues: list[ValidationIssue] = []

    envreqs = config.get("EnvReqs")
    if envreqs is not None and not isinstance(envreqs, Mapping):
        issues.append(
            issue(
                "error",
                "JV2-ENV-001",
                "EnvReqs",
                f"expected a mapping, got {type(envreqs).__name__}",
            )
        )
        return issues

    v2 = (envreqs or {}).get("V2") if isinstance(envreqs, Mapping) else None
    if v2 is not None:
        if not isinstance(v2, Mapping):
            issues.append(
                issue(
                    "error",
                    "JV2-ENV-002",
                    "EnvReqs.V2",
                    f"expected a mapping, got {type(v2).__name__}",
                )
            )
        else:
            # Unknown top-level V2 keys already rejected at load; re-check for safety.
            extra = unknown_keys(v2, SUPPORTED_ENVREQS_V2_KEYS)
            if "checkpoint_heartbeat_sec" in extra:
                extra = [key for key in extra if key != "checkpoint_heartbeat_sec"]
                issues.append(
                    issue(
                        "error",
                        "JV2-ENV-014",
                        "EnvReqs.V2.checkpoint_heartbeat_sec",
                        "this key was removed; set EnvReqs.V2.checkpoint.heartbeat "
                        "(seconds, minimum 30)",
                        hint=(
                            "EnvReqs:\n"
                            "  V2:\n"
                            "    checkpoint:\n"
                            "      heartbeat: 30"
                        ),
                    )
                )
            if extra:
                issues.append(
                    issue(
                        "error",
                        "JV2-ENV-003",
                        "EnvReqs.V2",
                        f"unsupported setting(s): {', '.join(extra)}; "
                        f"supported: {', '.join(sorted(SUPPORTED_ENVREQS_V2_KEYS))}",
                    )
                )

            if "store_samples" in v2 and try_bool(v2["store_samples"]) is None:
                issues.append(issue(
                    "error", "JV2-ENV-054", "EnvReqs.V2.store_samples",
                    "expected YAML boolean true or false",
                ))

            if "workers" in v2:
                workers = try_int(v2.get("workers"))
                if workers is None or workers < 0:
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-010",
                            "EnvReqs.V2.workers",
                            f"expected non-negative integer, got {v2.get('workers')!r}",
                        )
                    )

            if "batch_size" in v2:
                batch = try_int(v2.get("batch_size"))
                if batch is None or batch < 1:
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-011",
                            "EnvReqs.V2.batch_size",
                            f"expected integer ≥ 1, got {v2.get('batch_size')!r}",
                        )
                    )

            checkpoint = v2.get("checkpoint")
            if checkpoint is not None and not isinstance(checkpoint, Mapping):
                issues.append(
                    issue(
                        "error",
                        "JV2-ENV-013",
                        "EnvReqs.V2.checkpoint",
                        f"expected a mapping, got {type(checkpoint).__name__}",
                    )
                )
            elif isinstance(checkpoint, Mapping):
                checkpoint_extra = unknown_keys(checkpoint, CHECKPOINT_KEYS)
                if checkpoint_extra:
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-013",
                            "EnvReqs.V2.checkpoint",
                            "unsupported setting(s): "
                            f"{', '.join(checkpoint_extra)}; "
                            f"supported: {', '.join(sorted(CHECKPOINT_KEYS))}",
                        )
                    )
                if "enabled" in checkpoint and try_bool(checkpoint["enabled"]) is None:
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-013",
                            "EnvReqs.V2.checkpoint.enabled",
                            "expected YAML boolean true or false",
                        )
                    )
                if "heartbeat" in checkpoint:
                    heartbeat = try_float(checkpoint.get("heartbeat"))
                    if heartbeat is None or heartbeat < CHECKPOINT_HEARTBEAT_MIN_SEC:
                        issues.append(
                            issue(
                                "error",
                                "JV2-ENV-012",
                                "EnvReqs.V2.checkpoint.heartbeat",
                                "expected number >= "
                                f"{int(CHECKPOINT_HEARTBEAT_MIN_SEC)} seconds, got "
                                f"{checkpoint.get('heartbeat')!r}",
                            )
                        )

            monitor = v2.get("monitor")
            if monitor is not None and not isinstance(monitor, Mapping):
                issues.append(
                    issue(
                        "error",
                        "JV2-ENV-035",
                        "EnvReqs.V2.monitor",
                        f"expected a mapping, got {type(monitor).__name__}",
                    )
                )
            elif isinstance(monitor, Mapping):
                monitor_extra = unknown_keys(monitor, _MONITOR_KEYS)
                if monitor_extra:
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-035",
                            "EnvReqs.V2.monitor",
                            f"unknown key(s): {', '.join(monitor_extra)}; "
                            f"allowed: {', '.join(sorted(_MONITOR_KEYS))}",
                        )
                    )
                if "hz" in monitor:
                    hz = try_float(monitor.get("hz"))
                    if hz is None or hz < 1.0:
                        issues.append(
                            issue(
                                "error",
                                "JV2-ENV-036",
                                "EnvReqs.V2.monitor.hz",
                                f"expected number ≥ 1, got {monitor.get('hz')!r}",
                            )
                        )

            worker = v2.get("worker")
            if worker is not None and not isinstance(worker, Mapping):
                issues.append(
                    issue(
                        "error",
                        "JV2-ENV-019",
                        "EnvReqs.V2.worker",
                        "worker is a policy mapping; use workers for the worker count",
                    )
                )
            elif isinstance(worker, Mapping):
                w_extra = unknown_keys(worker, _WORKER_POLICY_KEYS)
                if w_extra:
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-020",
                            "EnvReqs.V2.worker",
                            f"unknown key(s): {', '.join(w_extra)}; "
                            f"allowed: {', '.join(sorted(_WORKER_POLICY_KEYS))}",
                        )
                    )
                if "sample_artifacts" in worker:
                    sa = str(worker.get("sample_artifacts")).strip().lower()
                    if sa not in VALID_SAMPLE_ARTIFACTS:
                        issues.append(
                            issue(
                                "error",
                                "JV2-ENV-021",
                                "EnvReqs.V2.worker.sample_artifacts",
                                f"{sa!r} invalid; "
                                f"expected one of: {', '.join(sorted(VALID_SAMPLE_ARTIFACTS))}",
                            )
                        )
                if "force_serial_layers" in worker and try_bool(worker.get("force_serial_layers")) is None:
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-022",
                            "EnvReqs.V2.worker.force_serial_layers",
                            f"expected boolean true/false, got {worker.get('force_serial_layers')!r}",
                        )
                    )

            factory = v2.get("factory")
            if factory is not None:
                if not isinstance(factory, Mapping):
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-030",
                            "EnvReqs.V2.factory",
                            f"expected a mapping, got {type(factory).__name__}",
                        )
                    )
                else:
                    f_extra = unknown_keys(factory, _FACTORY_KEYS)
                    if f_extra:
                        issues.append(
                            issue(
                                "error",
                                "JV2-ENV-031",
                                "EnvReqs.V2.factory",
                                f"unknown key(s): {', '.join(f_extra)}",
                            )
                        )
                    if "archive_backpressure" in factory:
                        try:
                            normalize_archive_backpressure(factory["archive_backpressure"])
                        except ValueError as exc:
                            path, _, message = str(exc).partition(": ")
                            issues.append(issue("error", "JV2-ENV-038", path, message))
                    for wd_key in ("watchdog",):
                        wd = factory.get(wd_key)
                        if wd is None:
                            continue
                        if not isinstance(wd, Mapping):
                            issues.append(
                                issue(
                                    "error",
                                    "JV2-ENV-033",
                                    f"EnvReqs.V2.factory.{wd_key}",
                                    f"expected a mapping, got {type(wd).__name__}",
                                )
                            )
                        else:
                            wd_extra = unknown_keys(wd, _WATCHDOG_KEYS)
                            if wd_extra:
                                issues.append(
                                    issue(
                                        "error",
                                        "JV2-ENV-034",
                                        f"EnvReqs.V2.factory.{wd_key}",
                                        f"unknown key(s): {', '.join(wd_extra)}",
                                    )
                                )
                            if "enabled" in wd and try_bool(wd.get("enabled")) is None:
                                issues.append(
                                    issue(
                                        "error",
                                        "JV2-ENV-037",
                                        f"EnvReqs.V2.factory.{wd_key}.enabled",
                                        f"expected boolean true/false, got {wd.get('enabled')!r}",
                                    )
                                )

            check_modules = v2.get("check_modules")
            if check_modules is not None and not isinstance(check_modules, Mapping):
                issues.append(
                    issue(
                        "error",
                        "JV2-ENV-061",
                        "EnvReqs.V2.check_modules",
                        f"expected a mapping, got {type(check_modules).__name__}",
                    )
                )
            elif isinstance(check_modules, Mapping):
                if "timeout" in check_modules:
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-060",
                            "EnvReqs.V2.check_modules.timeout",
                            "timeout is a removed alias; use timeout_sec",
                            suggestion="Replace timeout with timeout_sec and remove the old key.",
                        )
                    )
                cm_extra = [
                    key
                    for key in unknown_keys(check_modules, _CHECK_MODULES_KEYS)
                    if key != "timeout"
                ]
                if cm_extra:
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-061",
                            "EnvReqs.V2.check_modules",
                            f"unknown key(s): {', '.join(cm_extra)}; "
                            f"allowed: {', '.join(sorted(_CHECK_MODULES_KEYS))}",
                        )
                    )
                if "data" in check_modules:
                    data = check_modules.get("data")
                    if not isinstance(data, str) or not data.strip():
                        issues.append(
                            issue(
                                "error",
                                "JV2-ENV-062",
                                "EnvReqs.V2.check_modules.data",
                                f"expected a non-empty CSV path string, got {data!r}",
                            )
                        )
                if "n_samples" in check_modules:
                    n_samples = try_int(check_modules.get("n_samples"))
                    if n_samples is None or n_samples < 1:
                        issues.append(
                            issue(
                                "error",
                                "JV2-ENV-063",
                                "EnvReqs.V2.check_modules.n_samples",
                                "expected integer >= 1, got "
                                f"{check_modules.get('n_samples')!r}",
                            )
                        )
                if "timeout_sec" in check_modules:
                    timeout_sec = try_float(check_modules.get("timeout_sec"))
                    if timeout_sec is None or timeout_sec <= 0:
                        issues.append(
                            issue(
                                "error",
                                "JV2-ENV-064",
                                "EnvReqs.V2.check_modules.timeout_sec",
                                "expected a positive number of seconds, got "
                                f"{check_modules.get('timeout_sec')!r}",
                            )
                        )
            redis = v2.get("redis")
            if redis is not None:
                if not isinstance(redis, Mapping):
                    issues.append(
                        issue(
                            "error",
                            "JV2-ENV-040",
                            "EnvReqs.V2.redis",
                            f"expected a mapping, got {type(redis).__name__}",
                        )
                    )
                else:
                    r_extra = unknown_keys(redis, _REDIS_KEYS)
                    if r_extra:
                        issues.append(
                            issue(
                                "error",
                                "JV2-ENV-041",
                                "EnvReqs.V2.redis",
                                f"unknown key(s): {', '.join(r_extra)}; "
                                f"allowed: {', '.join(sorted(_REDIS_KEYS))}",
                            )
                        )
                    if "port" in redis:
                        port = try_int(redis.get("port"))
                        if port is None or not (1 <= port <= 65535):
                            issues.append(
                                issue(
                                    "error",
                                    "JV2-ENV-042",
                                    "EnvReqs.V2.redis.port",
                                    f"expected integer 1..65535, got {redis.get('port')!r}",
                                )
                            )
                    if "db" in redis:
                        db = try_int(redis.get("db"))
                        if db is None or db < 0:
                            issues.append(
                                issue(
                                    "error",
                                    "JV2-ENV-043",
                                    "EnvReqs.V2.redis.db",
                                    f"expected non-negative integer, got {redis.get('db')!r}",
                                )
                            )

            sample_dir = v2.get("sample_directory")
            if sample_dir is not None:
                issues.extend(_validate_sample_directory(sample_dir, "EnvReqs.V2.sample_directory"))
            archiver = v2.get("archiver")
            if archiver is not None:
                issues.extend(_validate_archiver(archiver, "EnvReqs.V2.archiver"))

    return issues


def _validate_sample_directory(raw: Any, path: str) -> list[ValidationIssue]:
    from jarvishep2.task_validation import issue

    issues: list[ValidationIssue] = []
    if not isinstance(raw, Mapping):
        return [
            issue(
                "error",
                "JV2-ENV-050",
                path,
                f"expected a mapping, got {type(raw).__name__}",
            )
        ]
    extra = unknown_keys(raw, _SAMPLE_DIR_KEYS)
    if extra:
        issues.append(
            issue(
                "error",
                "JV2-ENV-051",
                path,
                f"unknown key(s): {', '.join(extra)}; "
                f"allowed: {', '.join(sorted(_SAMPLE_DIR_KEYS))}",
            )
        )
    for key in ("enabled", "pack"):
        if key in raw and try_bool(raw.get(key)) is None:
            issues.append(
                issue(
                    "error",
                    "JV2-ENV-053",
                    f"{path}.{key}",
                    f"expected boolean true/false, got {raw.get(key)!r}",
                )
            )
    for key in ("limit", "width", "start_bucket"):
        if key not in raw:
            continue
        val = try_int(raw.get(key))
        if val is None or val < 1:
            issues.append(
                issue(
                    "error",
                    "JV2-ENV-052",
                    f"{path}.{key}",
                    f"expected integer ≥ 1, got {raw.get(key)!r}",
                )
            )
    if "compress_level" in raw:
        level = raw["compress_level"]
        val = try_int(level) if isinstance(level, (int, str)) else None
        if val is None or not 0 <= val <= 9:
            issues.append(
                issue(
                    "error",
                    "JV2-ENV-052",
                    f"{path}.compress_level",
                    f"expected integer from 0 to 9, got {level!r}",
                )
            )
    return issues


def _validate_archiver(raw: Any, path: str) -> list[ValidationIssue]:
    from jarvishep2.task_validation import issue

    issues: list[ValidationIssue] = []
    if not isinstance(raw, Mapping):
        return [
            issue(
                "error",
                "JV2-ARC-001",
                path,
                f"expected a mapping, got {type(raw).__name__}",
            )
        ]
    extra = unknown_keys(raw, _ARCHIVER_KEYS)
    if extra:
        issues.append(
            issue(
                "error",
                "JV2-ARC-002",
                path,
                f"unknown key(s): {', '.join(extra)}; "
                f"allowed: {', '.join(sorted(_ARCHIVER_KEYS))}",
            )
        )
    if "mode" in raw:
        mode = str(raw.get("mode")).strip().lower()
        if mode not in VALID_ARCHIVER_MODES:
            issues.append(
                issue(
                    "error",
                    "JV2-ARC-010",
                    f"{path}.mode",
                    f"{mode!r} invalid; expected one of: "
                    f"{', '.join(sorted(VALID_ARCHIVER_MODES))}",
                )
            )
    if "batch_size" in raw:
        batch = try_int(raw.get("batch_size"))
        if batch is None or batch < 1:
            issues.append(
                issue(
                    "error",
                    "JV2-ARC-011",
                    f"{path}.batch_size",
                    f"expected integer ≥ 1, got {raw.get('batch_size')!r}",
                )
            )
    if "flush_interval_sec" in raw:
        flush = try_float(raw.get("flush_interval_sec"))
        if flush is None or flush < 0.05:
            issues.append(
                issue(
                    "error",
                    "JV2-ARC-012",
                    f"{path}.flush_interval_sec",
                    f"expected number ≥ 0.05, got {raw.get('flush_interval_sec')!r}",
                )
            )
    if "max_hdf5_bytes" in raw:
        max_bytes = try_int(raw.get("max_hdf5_bytes"))
        if max_bytes is None or max_bytes < 1:
            issues.append(
                issue(
                    "error",
                    "JV2-ARC-014",
                    f"{path}.max_hdf5_bytes",
                    f"expected integer ≥ 1, got {raw.get('max_hdf5_bytes')!r}",
                )
            )
    if "strategy" in raw:
        strategy = str(raw.get("strategy")).strip().lower()
        if strategy not in _VALID_ARCHIVER_STRATEGY:
            issues.append(
                issue(
                    "error",
                    "JV2-ARC-013",
                    f"{path}.strategy",
                    f"{strategy!r} invalid; expected one of: "
                    f"{', '.join(sorted(_VALID_ARCHIVER_STRATEGY))}",
                )
            )
    for key in ("delete_after_archive", "pack_buckets"):
        if key in raw and try_bool(raw.get(key)) is None:
            issues.append(
                issue(
                    "error",
                    "JV2-ARC-015",
                    f"{path}.{key}",
                    f"expected boolean true/false, got {raw.get(key)!r}",
                )
            )
    return issues


__all__ = ["validate_operational_blocks"]
