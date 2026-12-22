#!/usr/bin/env python3
"""Read-only monitor snapshot reader for Jarvis-HEP V2 (WP-D5.2)."""

from __future__ import annotations

import time
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any

from jarvishep2.factory import TaskFactory
from jarvishep2.redis_queue import RedisQueue


@dataclass
class MonitorView:
    sampler: dict[str, Any] = field(default_factory=dict)
    factory: dict[str, Any] = field(default_factory=dict)
    workers: list[dict[str, Any]] = field(default_factory=list)
    calculators: dict[str, Any] = field(default_factory=dict)
    occupancy: dict[str, dict[str, int]] = field(default_factory=dict)
    samples: dict[str, Any] = field(default_factory=dict)
    resources: dict[str, Any] = field(default_factory=dict)
    queues: dict[str, Any] = field(default_factory=dict)
    op_counts: dict[str, int] = field(default_factory=dict)
    proc_core: dict[str, Any] = field(default_factory=dict)
    proc_archiver: dict[str, Any] = field(default_factory=dict)
    proc_checkpoint: dict[str, Any] = field(default_factory=dict)
    proc_redis: dict[str, Any] = field(default_factory=dict)
    timestamp: float | None = None
    calculator_busy_ids: dict[str, tuple[int, ...]] | None = None
    calculator_quarantined_ids: dict[str, tuple[int, ...]] = field(default_factory=dict)

    def has_active_scan(self) -> bool:
        if self.workers:
            return True
        if int(self.queues.get("task_queue_length", 0) or 0) > 0:
            return True
        if int(self.queues.get("archive_queue_length", 0) or 0) > 0:
            return True
        stats = self.samples or {}
        for key in ("running", "completed", "failed"):
            if int(stats.get(key, 0) or 0) > 0:
                return True
        return False

    @classmethod
    def from_snapshot(cls, snapshot: dict[str, Any]) -> MonitorView:
        sample_stats = dict(snapshot.get("sample_stats") or {})
        occupancy = _occupancy_from_snapshot(snapshot)
        observed_at = _coerce_float(snapshot.get("timestamp"))
        # Redis attach leaves timestamp None; still need a clock for heartbeat age.
        age_now = observed_at if observed_at is not None else time.time()
        return cls(
            sampler={
                "task_queue_length": int(snapshot.get("task_queue_length", 0) or 0),
            },
            factory={
                "workers_alive": _coerce_int(snapshot.get("workers_alive")),
                "workers_total": _coerce_int(snapshot.get("workers_total")),
            },
            workers=_project_workers(snapshot, now=age_now),
            calculators=occupancy if occupancy else dict(snapshot.get("calculator_status") or {}),
            occupancy=occupancy,
            calculator_busy_ids=snapshot.get("calculator_busy_ids"),
            calculator_quarantined_ids=snapshot.get("calculator_quarantined_ids", {}),
            samples=sample_stats,
            resources={},
            queues={
                "task_queue_length": int(snapshot.get("task_queue_length", 0) or 0),
                "archive_queue_length": int(snapshot.get("archive_queue_length", 0) or 0),
                "feedback_queue_length": snapshot.get("feedback_queue_length"),
                "feedback_shards": dict(snapshot.get("feedback_shards") or {}),
            },
            op_counts={
                str(key): int(value or 0)
                for key, value in dict(snapshot.get("op_counts") or {}).items()
            },
            proc_core=dict(snapshot.get("proc_core") or {}),
            proc_archiver=dict(snapshot.get("proc_archiver") or {}),
            proc_checkpoint=dict(snapshot.get("proc_checkpoint") or {}),
            proc_redis=dict(snapshot.get("proc_redis") or {}),
            timestamp=observed_at,
        )


class SnapshotReader:
    """Build a :class:`MonitorView` without issuing Redis writes.

    Read-only is a client convention (no SET/HSET), not a Redis ACL.
    """

    def __init__(
        self,
        source: TaskFactory | RedisQueue,
        *,
        owner_ids: list[str] | None = None,
        calculator_names: list[str] | None = None,
        calculator_slots: Mapping[str, int] | None = None,
        feedback_chain_ids: list[int] | None = None,
        workers: list[dict[str, Any]] | None = None,
    ) -> None:
        self._source = source
        self._owner_ids = owner_ids
        self._workers = workers
        self._calculator_names = list(calculator_names or [])
        self._calculator_slots = dict(calculator_slots or {})
        self._feedback_chain_ids = list(feedback_chain_ids or [])

    def read(self) -> MonitorView:
        if isinstance(self._source, TaskFactory):
            return MonitorView.from_snapshot(self._source.get_monitor_snapshot())
        raw = self._source.snapshot_raw(
            owner_ids=self._owner_ids,
            calculator_names=self._calculator_names or None,
            calculator_slots=self._calculator_slots or None,
            feedback_chain_ids=self._feedback_chain_ids or None,
        )
        if self._workers is not None:
            raw["workers"] = self._workers
            raw["workers_alive"] = sum(bool(row.get("alive")) for row in self._workers)
            configured = _coerce_int((raw.get("proc_core") or {}).get("workers_total"))
            raw["workers_total"] = max(len(self._workers), configured or 0)
        else:
            raw["workers_alive"] = None
            raw["workers_total"] = len(self._owner_ids) if self._owner_ids is not None else None
        raw["timestamp"] = time.time()
        return MonitorView.from_snapshot(raw)


def attach_reader(
    *,
    factory: TaskFactory | None = None,
    redis: RedisQueue | None = None,
    owner_ids: list[str] | None = None,
    calculator_names: list[str] | None = None,
    calculator_slots: Mapping[str, int] | None = None,
    feedback_chain_ids: list[int] | None = None,
    workers: list[dict[str, Any]] | None = None,
) -> SnapshotReader:
    if factory is not None:
        return SnapshotReader(
            factory,
            owner_ids=owner_ids,
            calculator_names=calculator_names,
            calculator_slots=calculator_slots,
            feedback_chain_ids=feedback_chain_ids,
            workers=workers,
        )
    if redis is not None:
        return SnapshotReader(
            redis,
            owner_ids=owner_ids,
            calculator_names=calculator_names,
            calculator_slots=calculator_slots,
            feedback_chain_ids=feedback_chain_ids,
            workers=workers,
        )
    raise ValueError("attach_reader requires a TaskFactory or RedisQueue")


def format_monitor_view(view: MonitorView) -> str:
    lines = [
        "Jarvis Monitor Snapshot",
        f"timestamp: {view.timestamp}",
        f"workers: {_known_count(view.factory.get('workers_alive'))}/{_known_count(view.factory.get('workers_total'))} alive",
        f"task_queue_length: {view.queues.get('task_queue_length', 0)}",
        f"archive_queue_length: {view.queues.get('archive_queue_length', 0)}",
        f"sample_stats: {view.samples}",
        f"calculator_occupancy: {view.occupancy or view.calculators}",
        f"op_counts: {view.op_counts}",
        f"scan_mode: {view.proc_core.get('scan_mode')}",
    ]
    for worker in view.workers:
        lines.append(
            "worker "
            f"{worker.get('worker_id')}: pid={worker.get('pid')} "
            f"status={worker.get('status')} "
            f"current_uuid={worker.get('current_uuid')} "
            f"heartbeat_age_s={worker.get('heartbeat_age_s')} "
            f"alive={worker.get('alive')}"
        )
    return "\n".join(lines) + "\n"


def _known_count(value: Any) -> str:
    return "unknown" if value is None else str(value)


def _occupancy_from_snapshot(snapshot: Mapping[str, Any]) -> dict[str, dict[str, int]]:
    raw = snapshot.get("calculator_occupancy")
    if isinstance(raw, Mapping) and raw:
        out: dict[str, dict[str, int]] = {}
        for name, row in raw.items():
            if not isinstance(row, Mapping):
                continue
            out[str(name)] = {k: int(row.get(k, 0) or 0)
                              for k in ("free", "busy", "slots", "quarantined")
                              if k != "quarantined" or k in row}
        return out
    return {}


def _project_workers(
    snapshot: Mapping[str, Any],
    *,
    now: float | None,
) -> list[dict[str, Any]]:
    heartbeats = dict(snapshot.get("worker_heartbeats") or {})
    proc_workers = dict(snapshot.get("proc_workers") or {})
    rows = list(snapshot.get("workers") or [])
    if "workers" not in snapshot and proc_workers:
        rows = [{"worker_id": worker_id, **dict(row or {})} for worker_id, row in proc_workers.items()]
    projected: list[dict[str, Any]] = []
    for row in rows:
        worker_id = str(row.get("worker_id") if row.get("worker_id") is not None else "")
        merged = dict(row)
        for board in (heartbeats.get(worker_id), proc_workers.get(worker_id)):
            board = dict(board or {})
            if row.get("alive") is not None and board.get("pid") and str(board["pid"]) != str(row.get("pid")):
                continue  # Board from a previous occupant of this Worker slot.
            merged.update(board)
        if row.get("alive") is not None:
            merged.update({key: row[key] for key in ("worker_id", "pid", "alive")})
        projected.append(_worker_display(merged, now=now))
    return projected


def _worker_display(row: Mapping[str, Any], *, now: float | None) -> dict[str, Any]:
    ts = row.get("ts", row.get("last_heartbeat"))
    age = None
    if ts not in (None, "") and now is not None:
        try:
            age = max(0.0, float(now) - float(ts))
        except (TypeError, ValueError):
            age = None
    current = row.get("current_uuid")
    if current in (None, ""):
        current = row.get("current_sample")
    return {
        "worker_id": row.get("worker_id"),
        "pid": row.get("pid"),
        "status": row.get("status") or row.get("state"),
        "current_uuid": "" if current in (None, "") else str(current),
        "held_calc_n": _coerce_int(row.get("held_calc_n")),
        "heartbeat_age_s": age,
        "board_ttl_sec": _coerce_int(row.get("board_ttl_sec")),
        "file_operation_pid": _coerce_int(row.get("file_operation_pid")),
        "file_operation_pgid": _coerce_int(row.get("file_operation_pgid")),
        "file_operation_mode": str(row.get("file_operation_mode") or "").strip()
        or None,
        "alive": row.get("alive"),
    }


def _coerce_float(value: Any) -> float | None:
    if value is None:
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _coerce_int(value: Any) -> int | None:
    if value is None or value == "":
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


__all__ = [
    "MonitorView",
    "SnapshotReader",
    "attach_reader",
    "format_monitor_view",
]
