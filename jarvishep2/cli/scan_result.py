"""Small, mode-specific CLI execution record. Never used to resume a sampler."""

from __future__ import annotations

import json
import math
from collections import Counter
from itertools import islice
from pathlib import Path


def database_dir(config, check):
    root = Path(config["task_result_dir"]) / "DATABASE"
    return root / "test" if check else root


def guard_fresh_run(core):
    """A new run cannot append to a previous run's UUID namespace."""
    from jarvishep2.io.database import _open_hdf5_readonly, discover_samples_hdf5_shards

    if not isinstance(core.config, dict) or not core.config.get("task_result_dir"):
        return
    root = database_dir(core.config, False)
    if not root.is_dir() or Path(core.checkpoint_file()).is_file():
        return
    for path in discover_samples_hdf5_shards(str(root)):
        with _open_hdf5_readonly(path) as db:
            if "records" not in db or len(db["records"]):
                raise ValueError(
                    f"Scan {core.config['scan_name']!r} already has results in {root} "
                    "and no matching checkpoint. Choose a new Scan.name or move the "
                    "previous results aside before starting a new scan."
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


def failure_examples(config):
    """Bound both I/O and distinct messages, even for a scan with millions of failures."""
    from jarvishep2.logging import scan_logs_dir

    logs = Path(scan_logs_dir(config["task_root"], config["scan_name"]))
    counts = Counter()
    sources = {}
    # The failure message is the first line after the Worker's error header.
    for path in [logs / "factory.log", *islice(logs.glob("worker-*.log"), 16)]:
        try:
            with path.open("rb") as stream:
                stream.seek(max(0, stream.seek(0, 2) - 128 * 1024))
                lines = stream.read(128 * 1024).decode(errors="replace").splitlines()
        except OSError:
            continue
        for i, line in enumerate(lines):
            if line.strip() == "sample failed ->" and i + 1 < len(lines):
                message = lines[i + 1].strip()[:320]
            elif line.startswith("Sample retries exhausted ->"):
                message = "Worker retries exhausted"
            else:
                continue
            if message:
                counts[message] += 1
                sources.setdefault(message, str(path))
    return [{"message": msg, "occurrences": n, "log_path": sources[msg]}
            for msg, n in counts.most_common(3)]


def save_execution(core, outcome, check):
    """Publish once after shutdown, without touching the frozen run_summary schema."""
    from jarvishep2.sampling.sample_checkpoint import atomic_write_bytes

    config = core.config
    if not isinstance(config, dict) or not config.get("task_result_dir"):
        return {}
    root = database_dir(config, check)
    record = {
        "scan_name": config["scan_name"], "method": (config.get("Sampling") or {}).get("Method"),
        "mode": "check" if check else "run", "run_id": outcome.run_id,
        "status": outcome.status, "exit_code": outcome.exit_code, "archived": outcome.archived,
        "finished_normally": outcome.status in {"success", "partial_failure", "failed"},
        "planned_points": (outcome.submitted or None) if check else planned_points(config, core.sampler),
    }
    if not check:
        # Use the same prefix and final writer count as checkpoint completion.
        # Depending on the sampler, outcome.archived can already include the prefix.
        total = outcome.archived
        if core._resume_policy == "resume" and core._final_archived_records is not None:
            total = core._persisted_records_count + core._final_archived_records
        record["archived_total"] = total
    if outcome.failed and config.get("task_root"):
        record["failure_examples"] = failure_examples(config)
    if root.is_dir() and not outcome.extras.get("already_completed"):
        atomic_write_bytes(str(root / "run_outcome.json"), json.dumps(record).encode())
    return record


def execution_evidence(config, check, paths, rows):
    """Check counts and freshness. Repeated checks append to DATABASE/test."""
    root = database_dir(config, check)
    marker = root / "run_outcome.json"
    plan = None if check else planned_points(config)
    sampling = config.get("Sampling") or {}
    try:
        record = json.loads(marker.read_text(encoding="utf-8"))
        if (isinstance(record, dict) and record.get("scan_name") == config["scan_name"]
                and record.get("mode") == ("check" if check else "run")
                and record.get("method") == sampling.get("Method")
                and (plan is None or record.get("planned_points") == plan)
                and (check or record.get("archived_total", record.get("archived")) == rows)
                and marker.stat().st_mtime_ns >= max(Path(p).stat().st_mtime_ns for p in paths)):
            return record
    except (OSError, ValueError):
        pass
    short = plan is not None and rows < plan and not sampling.get("selection")
    return {"planned_points": plan, "finished_normally": False if short else None,
            "status": "incomplete" if short else "unknown"}
