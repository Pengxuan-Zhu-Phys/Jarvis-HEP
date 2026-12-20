"""Summarize matched, odd-sized groups. No pooling of unrelated scan configurations."""

from __future__ import annotations

from collections import defaultdict
import json
from math import comb
from pathlib import Path
from statistics import median
import sys


def interval(values):
    """Exact percentile bootstrap for the median of an odd number of ratios.

    The resampled median is at or below rank i iff at least half of the
    resampled values are from the first i ranks. Evaluate that binomial tail
    directly, avoiding Monte Carlo error on the small benchmark groups.
    """
    ordered = sorted(values)
    n = len(ordered)
    if n < 3 or n % 2 != 1:
        raise ValueError("expected an odd number of complete pairs >= 3")

    def quantile(q):
        for i, value in enumerate(ordered, 1):
            numerator = sum(
                comb(n, j) * i**j * (n - i) ** (n - j) for j in range(n // 2 + 1, n + 1)
            )
            if numerator >= q * n**n:
                return value
        raise AssertionError("unreachable")

    return median(ordered), quantile(0.025), quantile(0.975)


def summarize(path):
    groups = defaultdict(lambda: defaultdict(dict))
    for line in path.read_text().splitlines():
        row = json.loads(line)
        candidate = (
            row["candidate"]
            if "candidate" in row
            else {"legacy": False, "team": True}[row["variant"]]
        )
        case = tuple(
            (k, row[k])
            for k in ("case", "workers", "slots", "monitor", "admission", "n", "limit")
            if k in row
        )
        pair = groups[case][row["rep"]]
        if candidate in pair:
            raise ValueError(f"duplicate result: {row}")
        if "hash" in row:
            if (
                row["failed"]
                or row["exit"]
                or any(
                    row[k] != row["limit"]
                    for k in ("count", "submitted", "archived", "unique")
                )
            ):
                raise ValueError(f"incomplete scan: {row}")
            row["overall_rate"] = row["count"] / row["wall"]
        if "rate" not in row:
            row["rate"] = (
                row["commands"] / row["wall"]
                if "wall" in row
                else row["n"] * 1e3 / row["ms"]
            )
        pair[candidate] = row
    if not groups:
        raise ValueError("no results")
    for case, pairs in groups.items():
        if any(
            pair.keys() != {True, False}
            or pair[True].get("hash") != pair[False].get("hash")
            for pair in pairs.values()
        ):
            raise ValueError(f"unpaired or mismatched output: {case}")
        result = dict(file=path.name, **dict(case), pairs=len(pairs))
        for key in ("rate", "overall_rate", "wall", "p95_ms"):
            if key not in next(iter(pairs.values()))[False]:
                continue
            old, new = (
                [pair[flag][key] for pair in pairs.values()] for flag in (False, True)
            )
            ratios = [b / a for a, b in zip(old, new)]
            mid, lo, hi = interval(ratios)
            result[key] = dict(
                legacy=median(old), team=median(new), ratio=mid, lo=lo, hi=hi
            )
        yield result


if __name__ == "__main__":
    for name in sys.argv[1:]:
        for group in summarize(Path(name)):
            print(json.dumps(group))
