#!/usr/bin/env python3
"""Run summary projection for Jarvis-HEP V2 (WP-D5.2, frozen contract)."""

from __future__ import annotations

import csv
import json
import math
import statistics
from collections import deque
from collections.abc import Mapping
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


RUN_SUMMARY_FIELD_ORDER: tuple[str, ...] = (
    "run_id",
    "project_name",
    "sampler_name",
    "start_time",
    "end_time",
    "wall_time_sec",
    "total_points_submitted",
    "total_points_finished",
    "total_points_failed",
    "success_rate",
    # Throughput (samples == points in V2 run_summary naming).
    "samples_per_sec",
    "samples_per_min",
    "throughput_points_per_min",  # alias of samples_per_min (compat)
    "configured_workers",
    "peak_active_workers",
    "mean_active_workers",
    # Amortized wall time per finished sample (wall_time / finished).
    "avg_sample_sec",
    # Optional true per-sample timers. Missing measurements stay null.
    "avg_point_eval_sec",
    "median_point_eval_sec",
    "time_in_external_tools_sec",
    "time_in_framework_sec",
    "framework_overhead_fraction",
    "retry_count",
    "crashed_subtasks",
    "skipped_subtasks",
    "cpu_percent_mean",
    "memory_rss_mb_peak",
    "open_file_peak",
    # Append only, keeping the existing JSON/CSV field order stable.
    "peak_alive_workers",
    "peak_running_workers",
    "mean_running_workers",
    "worker_utilization",
    "p95_point_eval_sec",
    "p99_point_eval_sec",
)


def planned_points(config, sampler=None):
    """Candidate counts only. Never equate transitions or likelihood calls with rows."""
    sampling = config.get("Sampling") or {}
    method = sampling.get("Method")
    try:
        if method == "Random":
            return int(sampling["Bounds"]["point_number"])
        if method == "Grid" and sampling.get("Variables"):
            return math.prod(int(v["distribution"]["parameters"]["num"]) for v in sampling["Variables"])
        if method == "CSV":
            # The sampler learns this during UUID validation or at EOF.
            return getattr(sampler, "_row_count", None)
        if method == "Bridson" and sampler is not None:
            from jarvishep2.sampling.telemetry import sampler_status_snapshot
            return sampler_status_snapshot(sampler)["progress"]["target"]
    except (KeyError, TypeError, ValueError, OverflowError):
        pass
    return None


class ProgressRate:
    """Up to a minute of completed work, starting after the first result."""

    def __init__(self):
        self.samples = deque()

    def observe(self, now, finished):
        if finished <= 0:
            self.samples.clear()
            return None
        if not self.samples or now - self.samples[-1][0] >= 1:
            self.samples.append((now, finished))
        while len(self.samples) > 1 and self.samples[1][0] <= now - 60:
            self.samples.popleft()
        start, base = self.samples[0]
        if now - start < 15 or finished <= base:
            return None
        return (finished - base) / (now - start)


def format_scan_progress(config, sampler, stats, *, elapsed, restored=0, rate=None,
                         warming=False, final=False, compact=False):
    """Worker terminal counts include the restored prefix, elapsed time does not."""
    from jarvishep2.log_kv import format_duration

    ok = int(stats.get("completed") or 0)
    failed = int(stats.get("failed") or 0)
    running = max(0, int(stats.get("running") or 0))
    finished = ok + failed
    total = None
    if not config.get("_check_modules_sample_layout") and not (config.get("Sampling") or {}).get("selection"):
        total = planned_points(config, sampler)
    if final and not running and total is None:
        total = finished
    eta = "00:00:00" if total and finished == total else "n/a"
    if total and restored < finished < total and not warming:
        remaining = (total - finished) / rate if rate else elapsed * (total - finished) / (finished - restored)
        eta = "~" + format_duration(math.ceil(remaining)).split(".")[0]
    target = f" total={total}" if total and total >= finished else ""
    percent = f" {format_percent(finished / total)}" if target else ""
    speed = f" {rate:.2f}/s" if rate else ""
    duration = format_duration(elapsed).split(".")[0]
    if compact:
        count = f"{finished}/{total}" if target else str(finished)
        return f"{count}{percent} fail={failed} run={running} ETA={eta}{speed} {duration}"
    return (f"Scan progress -> completed={ok} failed={failed} running={running}{target} "
            f"elapsed={duration} ETA={eta}{percent}{speed}")


def _utc_iso_from_epoch(epoch: float) -> str:
    return datetime.fromtimestamp(float(epoch), tz=timezone.utc).isoformat()


def _coerce_float(value: Any) -> float | None:
    if value is None:
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _coerce_int(value: Any) -> int | None:
    if value is None:
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _safe_div(numerator: float | int | None, denominator: float | int | None) -> float | None:
    numerator_f = _coerce_float(numerator)
    denominator_f = _coerce_float(denominator)
    if numerator_f is None or denominator_f is None or denominator_f <= 0:
        return None
    return numerator_f / denominator_f


def _mean(values: list[float]) -> float | None:
    if not values:
        return None
    return float(statistics.fmean(values))


def _median(values: list[float]) -> float | None:
    if not values:
        return None
    return float(statistics.median(values))


def validate_run_summary(summary: Mapping[str, Any]) -> None:
    """Raise ValueError when *summary* is missing a frozen-contract field."""
    missing = [key for key in RUN_SUMMARY_FIELD_ORDER if key not in summary]
    if missing:
        raise ValueError(f"run_summary missing fields: {', '.join(missing)}")


def build_run_summary(
    *,
    factory_metrics: Mapping[str, Any] | None = None,
    project_name: str | None = None,
    sampler_name: str | None = None,
    run_id: str | None = None,
    start_epoch: float | None = None,
    end_epoch: float | None = None,
    configured_workers: int | None = None,
    resource_summary: Mapping[str, Any] | None = None,
    external_tool_time_sec: float | None = None,
    crashed_subtasks: int = 0,
    skipped_subtasks: int | None = None,
) -> dict[str, Any]:
    """Project Redis/factory counters into the frozen run-summary schema."""
    metrics = dict(factory_metrics or {})
    end = float(end_epoch if end_epoch is not None else datetime.now(timezone.utc).timestamp())
    start = float(start_epoch if start_epoch is not None else end)
    wall_time_sec = max(0.0, end - start)

    total_points_submitted = _coerce_int(metrics.get("submitted")) or 0
    total_points_finished = _coerce_int(metrics.get("ok")) or 0
    total_points_failed = _coerce_int(metrics.get("failed")) or 0
    raw_durations = metrics.get("completed_durations_sec")
    if raw_durations is None:
        completed_durations_sec: list[float] = []
    else:
        completed_durations_sec = [
            float(item)
            for item in (raw_durations or [])
            if _coerce_float(item) is not None
        ]
    total_point_eval_sec = _coerce_float(metrics.get("total_point_eval_sec"))
    if external_tool_time_sec is None:
        external_tool_time_sec = _coerce_float(metrics.get("external_tool_time_sec"))
    covered = _coerce_float(metrics.get("external_covered_sec", external_tool_time_sec))
    if total_point_eval_sec is None or covered is None:
        time_in_framework_sec = None
        framework_overhead_fraction = None
    else:
        # Same-layer Calculators can overlap. Subtract the union of intervals.
        time_in_framework_sec = max(0.0, total_point_eval_sec - covered)
        framework_overhead_fraction = _safe_div(time_in_framework_sec, total_point_eval_sec)

    retry_count = metrics.get("retry_count")
    if retry_count is not None:
        retry_count = _coerce_int(retry_count)

    resource = dict(resource_summary or {})
    # Redis counters include the restored prefix, but this wall clock does not.
    measured = max(0, total_points_finished - int(metrics.get("restored_ok") or 0))
    samples_per_sec = _safe_div(measured, wall_time_sec)
    samples_per_min = _safe_div(measured * 60.0, wall_time_sec)
    avg_sample_sec = _safe_div(wall_time_sec, measured)

    if configured_workers is None:
        configured_workers = _coerce_int(metrics.get("configured_workers"))
    peak = _coerce_int(metrics.get("peak_active_workers"))
    mean = _coerce_float(metrics.get("mean_active_workers"))
    if mean is None:
        mean = _safe_div(total_point_eval_sec, wall_time_sec)
    summary = {
        "run_id": str(run_id or metrics.get("run_id") or "jarvis2-run"),
        "project_name": project_name,
        "sampler_name": sampler_name,
        "start_time": _utc_iso_from_epoch(start),
        "end_time": _utc_iso_from_epoch(end),
        "wall_time_sec": wall_time_sec,
        "total_points_submitted": total_points_submitted,
        "total_points_finished": total_points_finished,
        "total_points_failed": total_points_failed,
        "success_rate": _safe_div(total_points_finished, total_points_submitted),
        "samples_per_sec": samples_per_sec,
        "samples_per_min": samples_per_min,
        "throughput_points_per_min": samples_per_min,
        "configured_workers": configured_workers,
        "peak_active_workers": peak,
        "mean_active_workers": mean,
        "avg_sample_sec": avg_sample_sec,
        "avg_point_eval_sec": metrics.get("avg_point_eval_sec", _mean(completed_durations_sec)),
        "median_point_eval_sec": metrics.get("median_point_eval_sec", _median(completed_durations_sec)),
        "time_in_external_tools_sec": external_tool_time_sec,
        "time_in_framework_sec": time_in_framework_sec,
        "framework_overhead_fraction": framework_overhead_fraction,
        "retry_count": retry_count,
        "crashed_subtasks": int(crashed_subtasks),
        "skipped_subtasks": skipped_subtasks,
        "cpu_percent_mean": _coerce_float(resource.get("cpu_percent_mean")),
        "memory_rss_mb_peak": _coerce_float(resource.get("memory_rss_mb_peak")),
        "open_file_peak": _coerce_int(resource.get("open_file_peak")),
        "peak_alive_workers": _coerce_int(metrics.get("peak_alive_workers")),
        "peak_running_workers": peak,
        "mean_running_workers": mean,
        "worker_utilization": _safe_div(mean, configured_workers),
        "p95_point_eval_sec": metrics.get("p95_point_eval_sec"),
        "p99_point_eval_sec": metrics.get("p99_point_eval_sec"),
    }
    validate_run_summary(summary)
    return summary


def format_percent(value):
    if value is None:
        return "n/a"
    text = f"{100 * value:.2f}%"
    if 0 < value < 1 and text in {"0.00%", "100.00%"}:
        text = f"{100 * value:.5f}%"
        if text == "100.00000%":
            return ">99.99999%"
        if text == "0.00000%":
            return "<0.00001%"
    return text


def format_scan_performance_log(summary: Mapping[str, Any]) -> str:
    """Human-facing performance block for end-of-scan console / main log."""

    def _fmt(value: Any, *, digits: int = 4) -> str:
        if value is None:
            return "n/a"
        if isinstance(value, bool):
            return str(value)
        if isinstance(value, int) and not isinstance(value, bool):
            return str(value)
        try:
            number = float(value)
        except (TypeError, ValueError):
            return str(value)
        if 0 < abs(number) < 0.001:
            return f"{number:.4g}"
        return f"{number:.{digits}f}".rstrip("0").rstrip(".")

    submitted = summary.get("total_points_submitted")
    finished = summary.get("total_points_finished")
    failed = summary.get("total_points_failed")
    rows: list[tuple[str, Any]] = [
        ("scan", summary.get("project_name") or "?"),
        ("sampler", summary.get("sampler_name") or "?"),
        ("workers (configured / busy peak)", f"{_fmt(summary.get('configured_workers'))} / {_fmt(summary.get('peak_active_workers'))}"),
        ("peak alive workers", _fmt(summary.get("peak_alive_workers"))),
        ("mean busy workers", _fmt(summary.get("mean_active_workers"), digits=2)),
        ("worker utilization", format_percent(summary.get("worker_utilization"))),
        # Redis Worker SAMPLE counters (full pipeline → archive).
        ("samples submitted", submitted),
        ("samples completed", finished),
        ("samples failed", failed),
    ]
    # Nested samplers: Dynesty ncall / niter (likelihood evaluations ≠ samples).
    if summary.get("ncall") is not None:
        rows.append(("likelihood calls (ncall)", summary.get("ncall")))
    if summary.get("niter") is not None:
        rows.append(("nested iterations (niter)", summary.get("niter")))
    rows.extend(
        [
            ("success rate", format_percent(summary.get("success_rate"))),
            ("wall time (sec)", _fmt(summary.get("wall_time_sec"), digits=3)),
            ("samples / sec", _fmt(summary.get("samples_per_sec"), digits=4)),
            ("samples / min", _fmt(summary.get("samples_per_min"), digits=2)),
            ("wall sec / successful sample", _fmt(summary.get("avg_sample_sec"), digits=4)),
        ]
    )
    for key, label in (("avg_point_eval_sec", "avg eval"), ("median_point_eval_sec", "median eval"),
                       ("p95_point_eval_sec", "p95 eval"), ("p99_point_eval_sec", "p99 eval"),
                       ("time_in_external_tools_sec", "external commands, summed"),
                       ("time_in_framework_sec", "outside commands, summed")):
        if summary.get(key) is not None:
            rows.append((f"{label} (sec)", _fmt(summary[key])))
    from jarvishep2.log_kv import format_two_column_log

    return format_two_column_log("[Scan Performance]", rows)


class RunSummaryRenderer:
    """Write run_summary.{json,csv,txt} using the frozen field order."""

    def render(self, summary: Mapping[str, Any]) -> str:
        lines = ["[Run Summary]"]
        for key in RUN_SUMMARY_FIELD_ORDER:
            value = summary.get(key)
            lines.append(f"{key}: {value}")
        # Append the human performance block for txt consumers.
        lines.append("")
        lines.append(format_scan_performance_log(summary).rstrip("\n"))
        return "\n".join(lines) + "\n"

    def write_outputs(
        self,
        summary: Mapping[str, Any],
        output_dir: str,
        *,
        rendered_text: str | None = None,
    ) -> dict[str, str]:
        output_root = Path(output_dir).expanduser().resolve()
        output_root.mkdir(parents=True, exist_ok=True)
        ordered = {key: summary.get(key) for key in RUN_SUMMARY_FIELD_ORDER}
        rendered = rendered_text if rendered_text is not None else self.render(summary)

        json_path = output_root / "run_summary.json"
        csv_path = output_root / "run_summary.csv"
        txt_path = output_root / "run_summary.txt"

        with open(json_path, "w", encoding="utf-8") as handle:
            json.dump(ordered, handle, indent=2, ensure_ascii=False)
            handle.write("\n")

        with open(csv_path, "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(RUN_SUMMARY_FIELD_ORDER))
            writer.writeheader()
            writer.writerow(ordered)

        with open(txt_path, "w", encoding="utf-8") as handle:
            handle.write(rendered)

        return {
            "json": str(json_path),
            "csv": str(csv_path),
            "txt": str(txt_path),
        }


__all__ = [
    "RUN_SUMMARY_FIELD_ORDER",
    "RunSummaryRenderer",
    "build_run_summary",
    "format_scan_performance_log",
    "validate_run_summary",
]
