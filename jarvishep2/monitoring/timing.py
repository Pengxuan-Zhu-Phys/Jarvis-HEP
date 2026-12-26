"""Per-attempt command time and bounded, mergeable run statistics."""

from __future__ import annotations

import math
import threading
import time


class EvaluationTimer:
    """One Worker evaluation, including Calculator branches running in parallel."""

    def __init__(self):
        self._start = time.monotonic()
        self._lock = threading.Lock()
        self._spans = []

    def command(self, start, duration):
        with self._lock:
            self._spans.append((start, start + duration))

    def finish(self, count=1):
        """Return amortized microseconds, summed commands, and their time union."""
        end = time.monotonic()
        total = covered = 0.0
        cursor = self._start
        for left, right in sorted(self._spans):
            total += right - left
            covered += max(0, right - max(left, cursor))
            cursor = max(cursor, right)
        return tuple(round(value * 1e6 / count) for value in (end - self._start, total, covered))


def timing_args(timing):
    if timing is None:
        return ("", "", "", "")
    elapsed, commands, covered = timing
    # 1% relative spacing, with a separate bin for zero. No per-point Redis keys.
    bucket = round(math.log(elapsed) * 100) if elapsed else -1
    return elapsed, commands, covered, bucket


def timing_metrics(data):
    """Read once on shutdown. Counters belong only to this invocation."""
    out = {"peak_active_workers": int(data.get("peak", 0))}
    count = int(data.get("count", 0))
    if not count:
        return out
    elapsed = int(data["eval_us"]) / 1e6
    out.update(total_point_eval_sec=elapsed,
               external_tool_time_sec=int(data["commands_us"]) / 1e6,
               external_covered_sec=int(data["covered_us"]) / 1e6)
    bins = sorted((int(key[4:]), int(n)) for key, n in data.items() if key.startswith("bin/"))
    if bins:
        # Only successful evaluations contribute to the distribution.
        size = sum(n for _, n in bins)
        out["avg_point_eval_sec"] = int(data["ok_us"]) / size / 1e6

        def quantile(rank):
            for bucket, n in bins:
                if rank < n:
                    return math.exp(bucket / 100) / 1e6 if bucket >= 0 else 0.0
                rank -= n

        out["median_point_eval_sec"] = (quantile((size - 1) // 2) + quantile(size // 2)) / 2
        for p in (95, 99):
            out[f"p{p}_point_eval_sec"] = quantile(math.ceil(size * p / 100) - 1)
    else:
        out["avg_point_eval_sec"] = None
    return out
