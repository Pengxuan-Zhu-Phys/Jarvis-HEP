#!/usr/bin/env python3
"""Thin Redis access layer for Jarvis-HEP V2 distributed runtime.

D25.4/D26.1: ``RedisQueue`` is the public connection façade. Keyspaces live on
private mixins (``_TaskBroker``, ``_CalcPool``, ``_SampleBuckets``,
``_ControlAndHeartbeat``, ``_ProcBoard``, ``_MonitorTelemetry``). Callers keep
importing ``RedisQueue``.
"""

from __future__ import annotations

from dataclasses import asdict, is_dataclass
import json
import logging
from typing import Any, Mapping, Sequence
from uuid import UUID

import numpy as np

from jarvishep2.queue.archive_budget import BUDGET as ARCHIVE_BUDGET

# --- Key namespace (DESIGN §7, redis_queue.md §2) ---

TASK_QUEUE = "hep:task_queue"
CALC_FREE = "calc:free:{name}"
CALC_BUSY_PACKS = "calc:busy:{name}"
CALC_SHARED_FREE = "calc:free:{name}:mode:{mode}"
CALC_SHARED_UNASSIGNED = "calc:free:{name}:unassigned"
CALC_SHARED_PACK_MODE = "calc:packmode:{name}"
SHARED_HELD_PREFIX = "@shared:"
RESULTS = "hep:results:{uuid}"
ARCHIVE_QUEUE = "hep:archive_queue"
# Archive receipts: the Archiver SADDs each UUID after its HDF5 batch is
# fsynced; the process that waits on the UUID SREMs it after confirmation.
ARCHIVED_UUIDS = "hep:archived:{scan}"
# A result payload with this field is a FIFO barrier, not a sample row.
ARCHIVE_MARKER_FIELD = "archive_marker"
FEEDBACK_QUEUE = "hep:feedback"
# Per-chain feedback shards for independent MCMC pipelines. Task submit stays
# on the single ``hep:task_queue``; workers route by task.feedback_queue.
CHAIN_FEEDBACK_QUEUE = "hep:feedback:chain:{chain_id}"
CHAIN_FEEDBACK_QUEUE_PATTERN = "hep:feedback:chain:*"
WORKER_STATUS = "hep:worker:status:{id}"
CALC_STATUS = "hep:calculator:status"
SAMPLE_STATS = "hep:sample:stats"
# UUIDs whose occupy path incremented SAMPLE_STATS.running. Reclaim SREM+decr
# only when submit_result has not already cleared the member.
INFLIGHT_UUIDS = "hep:sample:inflight_uuids"
OP_COUNT = "hep:{kind}:op_count"
# SAMPLE bucket allocator (limit samples per bucket; seal → ready for tar pack).
BUCKET_META = "hep:sample:bucket:meta"
BUCKET_STATE = "hep:sample:bucket:state:{id}"
BUCKET_READY_QUEUE = "hep:sample:bucket:ready"
BUCKET_LOCK = "hep:sample:bucket:lock"
# Single control-process lease for one Redis DB (hard guard against stacked Jarvis runs).
CONTROL_LOCK = "hep:control:lock"
# 30s was too tight for a loaded Archiver/Worker scan: one IO stall expired
# the key, Archiver/Workers treated GET None as "stolen", and Core's refresh
# silently reclaimed. 120s still fences stacked runs; refresh is TTL/3.
CONTROL_LOCK_TTL_SEC = 120
# Broadcast boards (D26.1). Single-writer HASH + EXPIRE; others read-only
# by convention. TTL 60 is a lower bound: publish uses max(this, 2*stale_sec)
# when stale_sec is known so the board outlives the watchdog window.
PROC_CORE = "hep:proc:core"
PROC_ARCHIVER = "hep:proc:archiver"
PROC_CHECKPOINT = "hep:proc:checkpoint"
PROC_REDIS = "hep:proc:redis"
PROC_WORKER = "hep:proc:worker:{id}"
PROC_CHILDREN = "hep:proc:children:{id}"
INFLIGHT = "hep:inflight:{worker}"
# Opt-in TUI inflight telemetry. Not ownership. Default-off (missing want).
MONITOR_WANT = "hep:monitor:want"
MONITOR_CALC_BUSY = "hep:monitor:calc:busy:{name}"
MONITOR_SAMPLE_RUNNING = "hep:monitor:sample:running"
MONITOR_WANT_TTL_SEC = 5
MONITOR_KEY_PATTERN = "hep:monitor:*"
PROC_BOARD_TTL_SEC = 60
ARCHIVER_BOARD_TTL_SEC = 120
CONTROL_SOCKET_TIMEOUT_SEC = 2.0
PROC_ROLES = frozenset({"core", "archiver", "checkpoint", "redis", "worker", "children"})
_VALID_OP_KINDS = frozenset({"worker", "calculator", "sample", "task"})
_VALID_SAMPLE_ARTIFACTS = frozenset({"auto", "always", "never"})
_VALID_RESULT_STATUSES = frozenset({"Created", "Init", "Running", "Completed", "Failed"})
_VALID_EXECUTION_STEP_TYPES = frozenset(
    {"calculator", "opera", "likelihood", "nuisance_optimize"}
)

# The distributed broker is a V2 implementation detail, not task-YAML input.
INTERNAL_REDIS_CONFIG = {"host": "127.0.0.1", "port": 6379, "db": 0}
RUNTIME_METADATA_PATH = "hep:runtime:metadata_path"


class CodecError(RuntimeError):
    """Raised when payload encoding or decoding fails."""


class TaskValidationError(ValueError):
    """Raised when a task or result payload fails schema validation."""


def calc_free_list_key(name: str) -> str:
    """Redis list key for calculator free slots."""
    return CALC_FREE.format(name=name)


def calc_busy_packs_key(name: str) -> str:
    """Redis hash key tracking active pack_id owners per calculator."""
    return CALC_BUSY_PACKS.format(name=name)


def calc_shared_free_list_key(name: str, mode: str) -> str:
    """Redis free list for PackIDs currently built as one shared-pack mode."""
    return CALC_SHARED_FREE.format(name=name, mode=mode)


def calc_shared_unassigned_list_key(name: str) -> str:
    """Redis free list for shared packs with no trustworthy installed mode."""
    return CALC_SHARED_UNASSIGNED.format(name=name)


def calc_shared_pack_mode_key(name: str) -> str:
    """Redis hash of PackID -> successfully installed shared-pack mode."""
    return CALC_SHARED_PACK_MODE.format(name=name)


def format_calc_pack_id(index: int, *, slots: int) -> str:
    """V1-style zero-padded PackID (``001`` …) for a 1-based slot index.

    Width is at least 3, and grows with ``slots`` so pools larger than 999 stay
    sortable (``0001`` … ``1000``).
    """
    n = max(1, int(index))
    width = max(3, len(str(max(1, int(slots)))))
    return f"{n:0{width}d}"


def is_stable_calc_pack_id(pack_id: str | None) -> bool:
    """Return True for Redis-registered numeric PackIDs (``001``, ``16``, …).

    Rejects legacy free-list junk such as the pre-migration token ``ready``,
    empty strings, and UUID-shaped ids minted by older ``acquire_calc``.
    """
    text = str(pack_id or "").strip()
    if not text or not text.isdigit():
        return False
    return int(text) >= 1


def calc_status_free_field(name: str) -> str:
    """Hash field inside CALC_STATUS for free-slot count."""
    return f"{name}:free"


def calc_status_busy_field(name: str) -> str:
    """Hash field inside CALC_STATUS for busy-slot count."""
    return f"{name}:busy"


def _pool_names_from_calc_status(status: Mapping[str, Any]) -> list[str]:
    """Catalogue of pool names from CALC_STATUS field keys. Not occupancy."""
    names: list[str] = []
    seen: set[str] = set()
    for raw in dict(status or {}):
        text = str(raw)
        if text.endswith(":free") or text.endswith(":busy"):
            name = text.rsplit(":", 1)[0].strip()
            if name and name not in seen:
                seen.add(name)
                names.append(name)
    return names


def _registered_slots_from_calc_status(status: Mapping[str, Any]) -> dict[str, int]:
    """Configured pool sizes from the register-time CALC_STATUS catalogue."""
    slots: dict[str, int] = {}
    for name in _pool_names_from_calc_status(status):
        try:
            free_n = int(status.get(calc_status_free_field(name), 0) or 0)
            busy_n = int(status.get(calc_status_busy_field(name), 0) or 0)
        except (TypeError, ValueError):
            continue
        total = free_n + busy_n
        if total > 0:
            slots[name] = total
    return slots


def _redis_text(value: Any) -> str:
    """Normalize redis-py decode-responses and byte-client return values."""
    return value.decode("utf-8") if isinstance(value, bytes) else str(value)


def _is_redis_timeout(exc: BaseException) -> bool:
    name = type(exc).__name__
    return name in {"TimeoutError", "Timeout"} or "timeout" in str(exc).lower()


def _warn_control_timeout(op: str, exc: BaseException) -> None:
    logging.getLogger(__name__).warning("redis control %s timed out -> %s", op, exc)


def _json_default(obj: Any) -> Any:
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, UUID):
        return str(obj)
    if is_dataclass(obj) and not isinstance(obj, type):
        return asdict(obj)
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def encode_payload(payload: Any, *, codec: str = "json") -> str | bytes:
    """Serialize a payload for Redis storage."""
    if codec == "json":
        return json.dumps(payload, default=_json_default, separators=(",", ":"))
    if codec == "msgpack":
        try:
            import msgpack
        except ImportError as exc:
            raise CodecError("msgpack codec requires the msgpack package") from exc
        return msgpack.packb(payload, default=_json_default, use_bin_type=True)
    raise CodecError(f"unsupported codec: {codec}")


def decode_payload(raw: str | bytes | None, *, codec: str = "json") -> Any:
    """Deserialize a payload from Redis."""
    if raw is None:
        return None
    if codec == "json":
        if isinstance(raw, bytes):
            raw = raw.decode("utf-8")
        return json.loads(raw)
    if codec == "msgpack":
        try:
            import msgpack
        except ImportError as exc:
            raise CodecError("msgpack codec requires the msgpack package") from exc
        return msgpack.unpackb(raw, raw=False)
    raise CodecError(f"unsupported codec: {codec}")


def _encode_heartbeat_value(value: Any) -> str | int | float:
    if isinstance(value, (str, int, float)):
        return value
    if isinstance(value, bool):
        return int(value)
    return json.dumps(value, default=_json_default, separators=(",", ":"))


def _validate_u_coords(value: Any) -> None:
    if value is None:
        return
    if isinstance(value, np.ndarray):
        return
    if isinstance(value, (list, tuple)):
        return
    raise TaskValidationError("u_coords must be a list, tuple, or numpy array")


def _validate_execution_plan(plan: Any) -> None:
    if plan is None:
        return
    if not isinstance(plan, list):
        raise TaskValidationError("execution_plan must be a list")
    for index, step in enumerate(plan):
        if not isinstance(step, Mapping):
            raise TaskValidationError(f"execution_plan[{index}] must be a mapping")
        step_type = str(step.get("type", "")).strip()
        if step_type not in _VALID_EXECUTION_STEP_TYPES:
            allowed = ", ".join(sorted(_VALID_EXECUTION_STEP_TYPES))
            raise TaskValidationError(
                f"execution_plan[{index}].type '{step_type}' is invalid; allowed: {allowed}"
            )
        if "layer" not in step:
            raise TaskValidationError(f"execution_plan[{index}] requires 'layer'")


def chain_feedback_queue(chain_id: int) -> str:
    """Redis list key for one independent MCMC chain's feedback stream."""
    return CHAIN_FEEDBACK_QUEUE.format(chain_id=int(chain_id))


def _normalize_feedback_queue_name(queue: str | None) -> str:
    text = str(queue or "").strip()
    return text if text else FEEDBACK_QUEUE


def _validate_task_payload(task: Mapping[str, Any]) -> None:
    """Validate a lightweight task dict before it enters hep:task_queue."""
    if not isinstance(task, Mapping):
        raise TaskValidationError("task payload must be a mapping")
    uuid = task.get("uuid")
    if not uuid or not str(uuid).strip():
        raise TaskValidationError("task payload requires non-empty 'uuid'")
    has_coords = "u_coords" in task and task.get("u_coords") is not None
    has_plan = bool(task.get("execution_plan"))
    if not has_coords and not has_plan:
        raise TaskValidationError("task payload requires 'u_coords' and/or 'execution_plan'")
    if has_coords:
        _validate_u_coords(task.get("u_coords"))
    if has_plan:
        _validate_execution_plan(task.get("execution_plan"))
    if "sample_artifacts" in task:
        mode = str(task["sample_artifacts"]).strip().lower()
        if mode not in _VALID_SAMPLE_ARTIFACTS:
            raise TaskValidationError(
                f"sample_artifacts must be one of {sorted(_VALID_SAMPLE_ARTIFACTS)}"
            )
    if "feedback_queue" in task and task.get("feedback_queue") is not None:
        fbq = str(task.get("feedback_queue") or "").strip()
        if not fbq:
            raise TaskValidationError("task feedback_queue must be non-empty when set")
    if "chain_id" in task and task.get("chain_id") is not None:
        try:
            int(task.get("chain_id"))
        except (TypeError, ValueError) as exc:
            raise TaskValidationError("task chain_id must be an integer") from exc
    for key in ("step", "stage"):
        if key in task and task.get(key) is not None:
            try:
                int(task.get(key))
            except (TypeError, ValueError) as exc:
                raise TaskValidationError(f"task {key} must be an integer") from exc


def _validate_result_payload(info: Mapping[str, Any]) -> None:
    """Validate a result/info dict before it enters the archive queue."""
    if not isinstance(info, Mapping):
        raise TaskValidationError("result payload must be a mapping")
    uuid = info.get("uuid")
    if not uuid or not str(uuid).strip():
        raise TaskValidationError("result payload requires non-empty 'uuid'")
    status = info.get("status")
    if status is not None and str(status) not in _VALID_RESULT_STATUSES:
        raise TaskValidationError(
            f"result status '{status}' is invalid; allowed: {sorted(_VALID_RESULT_STATUSES)}"
        )
    observables = info.get("observables")
    if observables is not None and not isinstance(observables, Mapping):
        raise TaskValidationError("result observables must be a mapping when provided")


from jarvishep2.queue._redis_calc_pool import _CalcPool
from jarvishep2.queue._redis_control import (
    _ControlAndHeartbeat,
    classify_control_lock,
    control_lock_missing_grace_sec,
    next_control_lock_watch,
)
from jarvishep2.queue._redis_dispatch import DISPATCH_KEYS, _Dispatch
from jarvishep2.queue._redis_monitor import _MonitorTelemetry
from jarvishep2.queue._redis_proc_board import _ProcBoard
from jarvishep2.queue._redis_sample_buckets import BUCKET_PACK_ACTIVE, _SampleBuckets
from jarvishep2.queue._redis_task_broker import _TaskBroker


class RedisQueue(
    _TaskBroker,
    _Dispatch,
    _CalcPool,
    _SampleBuckets,
    _ControlAndHeartbeat,
    _ProcBoard,
    _MonitorTelemetry,
):
    """Redis broker for tasks, calculator pools, results, and monitor counters.

    Internals (D25.4/D26.1): task/archive/feedback, calculator pools, SAMPLE
    buckets, control lock + worker heartbeats, proc boards, and opt-in
    monitor telemetry are mixin keyspaces. This class owns the connection,
    codec, and cross-keyspace reset/monitor helpers.
    """

    # redis-py 5+/8 default socket_timeout=5 races with BLPOP(timeout<=5) used
    # throughout the control/worker loops (feedback barrier, task pull, archive
    # drain). Blocking commands need socket_timeout=None so server-side BLPOP
    # timeouts return None cleanly instead of raising TimeoutError mid-wait.
    _SOCKET_CONNECT_TIMEOUT_SEC = 5.0

    def __init__(self, config: Mapping[str, Any] | None = None, *, client: Any = None) -> None:
        self.config = dict(config or {})
        self._codec = str(self.config.get("codec", "json")).strip().lower()
        if client is not None:
            self.r_ctrl = self.r = client
            self._allow_steal_inflight = True
        else:
            self.r = None
            self.r_ctrl = None
            self._allow_steal_inflight = False

    def _client_kwargs(self) -> dict[str, Any]:
        """Kwargs for the blocking BLPOP/BLMOVE client.

        socket_timeout=None must exceed any BLPOP wait; redis-py 8 defaults to 5s.
        """
        return {
            "decode_responses": self._codec == "json",
            "socket_timeout": None,
            "socket_connect_timeout": float(
                self.config.get("socket_connect_timeout", self._SOCKET_CONNECT_TIMEOUT_SEC)
            ),
        }

    def _control_client_kwargs(self) -> dict[str, Any]:
        kwargs = self._client_kwargs()
        kwargs["socket_timeout"] = float(
            self.config.get("control_socket_timeout", CONTROL_SOCKET_TIMEOUT_SEC)
        )
        return kwargs

    def _ctrl(self) -> Any:
        return self.r_ctrl if self.r_ctrl is not None else self.r

    def connect(self) -> None:
        """Build redis clients from config when one was not injected."""
        if self.r is not None:
            if self.r_ctrl is None:
                self.r_ctrl = self.r
            if self.r_ctrl is self.r:
                self._allow_steal_inflight = True
            return

        import redis

        blocking = self._client_kwargs()
        control = self._control_client_kwargs()
        url = self.config.get("url")
        if url:
            self.r = redis.Redis.from_url(str(url), **blocking)
            self.r_ctrl = redis.Redis.from_url(str(url), **control)
        else:
            host = str(self.config.get("host", "localhost"))
            port = int(self.config.get("port", 6379))
            db = int(self.config.get("db", 0))
            self.r = redis.Redis(host=host, port=port, db=db, **blocking)
            self.r_ctrl = redis.Redis(host=host, port=port, db=db, **control)
        self._allow_steal_inflight = False
        self.require_blmove()

    def _blpop(self, key: str, *, timeout: int = 1) -> Any | None:
        """BLPOP wrapper that treats client socket timeouts as empty pops.

        With ``socket_timeout=None`` this should not fire; kept as a defensive
        guard so a future redis-py default change cannot crash generation
        barriers (AdaptiveBridson / FeedbackSampler wait loops).
        """
        self._require_client()
        try:
            return self.r.blpop(key, timeout=max(0, int(timeout)))
        except Exception as exc:
            if _is_redis_timeout(exc):
                return None
            raise

    def _blpop_many(self, keys: list[str], *, timeout: float = 1) -> Any | None:
        """Blocking pop from several candidate lists, preserving Redis affinity order."""
        if not keys:
            return None
        try:
            return self.r.blpop(keys, timeout=max(0.0, float(timeout)))
        except Exception as exc:
            if _is_redis_timeout(exc):
                return None
            raise

    @staticmethod
    def _reset_transport(ctrl, keys, completed=0, failed=0, *, clear_buckets=False):
        from jarvishep2.management.general import BOARD

        # Hold the same owner across bounded cleanup transactions. A later
        # scan must never receive the previous controller's delete batch.
        owner = ctrl.get(CONTROL_LOCK)

        def flush(batch, *, final=False):
            with ctrl.pipeline() as pipe:
                pipe.watch(BOARD, CONTROL_LOCK)
                if pipe.exists(BOARD) or pipe.get(CONTROL_LOCK) != owner:
                    raise RuntimeError("managed Factory has not drained; refusing queue reset")
                pipe.multi()
                pipe.delete(*batch)
                if final:
                    pipe.hset(SAMPLE_STATS, mapping={
                        "completed": completed, "failed": failed, "running": 0,
                    })
                return int(pipe.execute()[0] or 0)

        deleted = 0
        if clear_buckets:
            batch = []
            for key in ctrl.scan_iter(match=BUCKET_STATE.format(id="*"), count=256):
                batch.append(key)
                if len(batch) == 256:
                    deleted += flush(batch)
                    batch.clear()
            if batch:
                deleted += flush(batch)
        return deleted + flush([*keys, ARCHIVE_BUDGET, BUCKET_META + ":retire",
                                SAMPLE_STATS + ":timing", SAMPLE_STATS + ":busy"], final=True)

    def reset_run_ephemeral_keys(
        self,
        *,
        calculator_names: list[str] | None = None,
        worker_ids: list[str] | int | None = None,
    ) -> dict[str, int]:
        """Hard-reset queues/stats/calc pools for a fresh run (not a full FLUSHDB).

        Calculator free/busy keys are deleted here; the caller must
        ``register_calc_pool`` again before Workers start.
        """
        self._require_client()
        ctrl = self._ctrl()
        keys: list[str] = [
            TASK_QUEUE,
            ARCHIVE_QUEUE,
            FEEDBACK_QUEUE,
            SAMPLE_STATS,
            INFLIGHT_UUIDS,
            CALC_STATUS,
            BUCKET_META,
            BUCKET_READY_QUEUE,
            BUCKET_LOCK,
            BUCKET_PACK_ACTIVE,
            *DISPATCH_KEYS,
        ]
        keys.extend(ctrl.scan_iter(match=CHAIN_FEEDBACK_QUEUE_PATTERN))
        keys.extend(ctrl.scan_iter(match=MONITOR_KEY_PATTERN))
        for kind in sorted(_VALID_OP_KINDS):
            keys.append(OP_COUNT.format(kind=kind))
        for name in calculator_names or []:
            text = str(name or "").strip()
            if not text:
                continue
            keys.append(calc_free_list_key(text))
            keys.append(calc_busy_packs_key(text))
            keys.append(calc_shared_pack_mode_key(text))
            keys.extend(ctrl.scan_iter(match=f"calc:free:{text}:*"))
        if worker_ids is None:
            # Best-effort: clear a reasonable worker status range.
            worker_ids = list(range(0, 64))
        elif isinstance(worker_ids, int):
            worker_ids = list(range(0, max(0, int(worker_ids))))
        keys.extend((PROC_CORE, PROC_ARCHIVER, PROC_CHECKPOINT, PROC_REDIS))
        for worker_id in worker_ids:
            wid = str(worker_id)
            keys.append(WORKER_STATUS.format(id=wid))
            keys.append(PROC_WORKER.format(id=wid))
            keys.append(PROC_CHILDREN.format(id=wid))
            keys.append(INFLIGHT.format(worker=wid))
        deleted = self._reset_transport(ctrl, list(dict.fromkeys(keys)), clear_buckets=True)
        return {"deleted_keys": deleted, "sample_stats_reset": 1}

    def reconcile_resume_ephemeral(
        self,
        *,
        completed: int,
        failed: int = 0,
    ) -> dict[str, int]:
        """Discard crash-era transport state and seed counters from DATABASE."""
        self._require_client()
        ctrl = self._ctrl()
        keys: list[str] = [TASK_QUEUE, ARCHIVE_QUEUE, FEEDBACK_QUEUE, INFLIGHT_UUIDS, *DISPATCH_KEYS]
        keys.extend(ctrl.scan_iter(match=CHAIN_FEEDBACK_QUEUE_PATTERN))
        keys.extend(ctrl.scan_iter(match="hep:worker:status:*"))
        # Fresh reset only deletes hep:proc:* / hep:inflight:{0..N}; SCAN
        # here also drops leftover ids outside that range.
        keys.extend(ctrl.scan_iter(match="hep:proc:*"))
        keys.extend(ctrl.scan_iter(match="hep:inflight:*"))
        keys.extend(ctrl.scan_iter(match=MONITOR_KEY_PATTERN))
        deleted = self._reset_transport(ctrl, keys, max(0, int(completed)), max(0, int(failed)))
        return {
            "deleted_keys": deleted,
            "completed": max(0, int(completed)),
            "failed": max(0, int(failed)),
        }

    def get_op_count(self, kind: str) -> int:
        self._require_client()
        if kind not in _VALID_OP_KINDS:
            raise ValueError(f"invalid op_count kind: {kind}")
        value = self._ctrl().get(OP_COUNT.format(kind=kind))
        return int(value or 0)

    def get_all_op_counts(self) -> dict[str, int]:
        """Return all subsystem op_count values in one pipeline round-trip."""
        self._require_client()
        kinds = sorted(_VALID_OP_KINDS)
        pipe = self._ctrl().pipeline(transaction=False)
        for kind in kinds:
            pipe.get(OP_COUNT.format(kind=kind))
        values = pipe.execute()
        return {kind: int(value or 0) for kind, value in zip(kinds, values)}

    def get_queue_lengths(self) -> dict[str, int]:
        """Return task, archive, and feedback queue lengths in one pipeline."""
        self._require_client()
        pipe = self._ctrl().pipeline(transaction=False)
        pipe.llen(TASK_QUEUE)
        pipe.llen(ARCHIVE_QUEUE)
        pipe.llen(FEEDBACK_QUEUE)
        task_len, archive_len, feedback_len = pipe.execute()
        return {
            "task_queue_length": int(task_len),
            "archive_queue_length": int(archive_len),
            "feedback_queue_length": int(feedback_len),
        }

    def set_runtime_metadata_path(self, path: str) -> None:
        self._require_client()
        self.r.set(RUNTIME_METADATA_PATH, str(path))

    def get_runtime_metadata_path(self) -> str | None:
        self._require_client()
        value = self.r.get(RUNTIME_METADATA_PATH)
        return str(value) if value else None

    def clear_runtime_metadata_path(self) -> None:
        self._require_client()
        self.r.delete(RUNTIME_METADATA_PATH)

    def fetch_calculator_status(self) -> dict[str, int | float | str]:
        """Read the calculator status hash (monitor subsystem fetch)."""
        self._require_client()
        from jarvishep2.management.calculators import flat_status, occupancy, read_slots

        managed = read_slots(self._ctrl())
        if managed is not None:
            return flat_status({name: occupancy(rows) for name, rows in managed.items()})
        calc_status = self._ctrl().hgetall(CALC_STATUS) or {}
        return {key: _coerce_numeric(value) for key, value in calc_status.items()}

    def fetch_run_timings(self):
        from jarvishep2.monitoring.timing import timing_metrics

        data = self._ctrl().hgetall(SAMPLE_STATS + ":timing")
        return timing_metrics({_redis_text(k): int(v) for k, v in data.items()})

    def fetch_sample_stats(self) -> dict[str, int | float | str]:
        """Read the sample stats hash (monitor subsystem fetch)."""
        self._require_client()
        sample_stats = self._ctrl().hgetall(SAMPLE_STATS) or {}
        result = {_redis_text(key): _coerce_numeric(value) for key, value in sample_stats.items()}
        # Clamp: submit_result may outpace pull_task in unit tests / crash paths.
        if "running" in result:
            try:
                result["running"] = max(0, int(result["running"] or 0))
            except (TypeError, ValueError):
                result["running"] = 0
        return result

    def fetch_worker_status(self, worker_ids: list[str]) -> dict[str, dict[str, Any]]:
        """Read heartbeat hashes for the given Worker ids."""
        self._require_client()
        if not worker_ids:
            return {}
        pipe = self._ctrl().pipeline(transaction=False)
        for worker_id in worker_ids:
            pipe.hgetall(WORKER_STATUS.format(id=worker_id))
        rows = pipe.execute()
        return {
            str(worker_id): dict(row or {})
            for worker_id, row in zip(worker_ids, rows)
        }

    def incr_op(self, kind: str, amount: int = 1) -> int:
        self._require_client()
        if kind not in _VALID_OP_KINDS:
            raise ValueError(f"invalid op_count kind: {kind}")
        return int(self.r.incrby(OP_COUNT.format(kind=kind), amount))

    def snapshot_raw(
        self,
        *,
        owner_ids: list[str] | None = None,
        calculator_names: list[str] | None = None,
        calculator_slots: Mapping[str, int] | None = None,
        feedback_chain_ids: Sequence[int] | None = None,
    ) -> dict[str, Any]:
        """Read-only monitor snapshot. Worker boards only when owner_ids is given.

        owner_ids must come from OS inventory. This method never SCANs
        hep:worker:* / hep:proc:*. Read managed counts and busy IDs together.
        """
        self._require_client()
        ctrl = self._ctrl()
        names = [str(name).strip() for name in list(calculator_names or []) if str(name).strip()]
        slots = {
            str(name): int(value)
            for name, value in dict(calculator_slots or {}).items()
            if str(name).strip()
        }
        calc_status: dict[str, Any] = {}
        managed = self.managed_calc_snapshot(names)
        if managed is not None:
            occupancy, owners, quarantined = managed
            if not names:
                from jarvishep2.management.calculators import flat_status
                calc_status = flat_status(occupancy)
        else:
            if not names:
                calc_status = self.fetch_calculator_status()
                names = _pool_names_from_calc_status(calc_status)
                for name, total in _registered_slots_from_calc_status(calc_status).items():
                    slots.setdefault(name, total)
            occupancy = self.fetch_calc_occupancy(names, slots=slots)
        chain_ids: list[int] = []
        for raw_chain_id in feedback_chain_ids or ():
            try:
                chain_id = int(raw_chain_id)
            except (TypeError, ValueError, OverflowError):
                continue
            if chain_id >= 0 and chain_id not in chain_ids:
                chain_ids.append(chain_id)
        sample_stats = ctrl.hgetall(SAMPLE_STATS) or {}
        queue_pipe = ctrl.pipeline(transaction=False)
        queue_pipe.llen(TASK_QUEUE)
        queue_pipe.llen(ARCHIVE_QUEUE)
        queue_pipe.llen(FEEDBACK_QUEUE)
        for chain_id in chain_ids:
            queue_pipe.llen(chain_feedback_queue(chain_id))
        queue_lengths = queue_pipe.execute()
        task_length, archive_length, feedback_length = queue_lengths[:3]
        feedback_shards = {
            str(chain_id): int(length or 0)
            for chain_id, length in zip(chain_ids, queue_lengths[3:])
        }
        snapshot: dict[str, Any] = {
            "task_queue_length": int(task_length or 0),
            "archive_queue_length": int(archive_length or 0),
            "feedback_queue_length": int(feedback_length or 0),
            "feedback_shards": feedback_shards,
            "calculator_occupancy": occupancy,
            "calculator_status": {k: _coerce_numeric(v) for k, v in calc_status.items()},
            "sample_stats": {k: _coerce_numeric(v) for k, v in sample_stats.items()},
            "op_counts": self.get_all_op_counts(),
            "proc_core": dict(ctrl.hgetall(PROC_CORE) or {}),
            "proc_archiver": dict(ctrl.hgetall(PROC_ARCHIVER) or {}),
            "proc_checkpoint": dict(ctrl.hgetall(PROC_CHECKPOINT) or {}),
            "proc_redis": dict(ctrl.hgetall(PROC_REDIS) or {}),
        }
        if managed is not None:
            snapshot["calculator_busy_ids"] = {
                name: tuple(sorted(map(int, packs))) for name, packs in owners.items()
            }
            snapshot["calculator_quarantined_ids"] = {
                name: tuple(map(int, packs)) for name, packs in quarantined.items()
            }
        if owner_ids is not None:
            snapshot["proc_workers"] = self.read_proc_boards(
                "worker", owner_ids=[str(owner_id) for owner_id in owner_ids]
            )
        return snapshot

    def connection_config(self) -> dict[str, Any]:
        """Return picklable connection settings for spawn child processes."""
        return dict(self.config)

    def ping(self) -> bool:
        """Verify that the configured Redis server is reachable."""
        self._require_client()
        return bool(self._ctrl().ping())

    @staticmethod
    def extract_connection_config(
        source: RedisQueue | Mapping[str, Any],
    ) -> dict[str, Any]:
        """Normalize a live queue or mapping into picklable connection settings."""
        if isinstance(source, RedisQueue):
            return source.connection_config()
        return dict(source)

    def close(self) -> None:
        """Close both Redis clients and release the handles."""
        ctrl = self.r_ctrl
        client = self.r
        self.r_ctrl = None
        self.r = None

        def _close(handle: Any) -> None:
            closer = getattr(handle, "close", None)
            if callable(closer):
                try:
                    closer()
                except Exception:
                    pass

        if ctrl is not None and ctrl is not client:
            _close(ctrl)
        if client is not None:
            _close(client)

    def _require_client(self) -> None:
        if self.r is None:
            raise RuntimeError("Redis client is not connected; call connect() or inject client")
        if self.r_ctrl is None:
            self.r_ctrl = self.r


def _coerce_numeric(value: Any) -> int | float | str:
    if isinstance(value, (int, float)):
        return value
    text = _redis_text(value)
    try:
        if "." in text:
            return float(text)
        return int(text)
    except ValueError:
        return text


__all__ = [
    "ARCHIVE_MARKER_FIELD",
    "ARCHIVE_QUEUE",
    "ARCHIVED_UUIDS",
    "ARCHIVER_BOARD_TTL_SEC",
    "BUCKET_META",
    "BUCKET_READY_QUEUE",
    "BUCKET_STATE",
    "CALC_BUSY_PACKS",
    "CALC_FREE",
    "CALC_SHARED_FREE",
    "CALC_SHARED_PACK_MODE",
    "CALC_SHARED_UNASSIGNED",
    "CALC_STATUS",
    "CHAIN_FEEDBACK_QUEUE",
    "CHAIN_FEEDBACK_QUEUE_PATTERN",
    "CONTROL_LOCK",
    "CONTROL_LOCK_TTL_SEC",
    "CONTROL_SOCKET_TIMEOUT_SEC",
    "classify_control_lock",
    "control_lock_missing_grace_sec",
    "next_control_lock_watch",
    "CodecError",
    "FEEDBACK_QUEUE",
    "INFLIGHT",
    "INFLIGHT_UUIDS",
    "MONITOR_CALC_BUSY",
    "MONITOR_KEY_PATTERN",
    "MONITOR_SAMPLE_RUNNING",
    "MONITOR_WANT",
    "MONITOR_WANT_TTL_SEC",
    "OP_COUNT",
    "PROC_ARCHIVER",
    "PROC_CHECKPOINT",
    "PROC_BOARD_TTL_SEC",
    "PROC_CHILDREN",
    "PROC_CORE",
    "PROC_REDIS",
    "PROC_ROLES",
    "PROC_WORKER",
    "RESULTS",
    "RedisQueue",
    "SAMPLE_STATS",
    "SHARED_HELD_PREFIX",
    "TASK_QUEUE",
    "TaskValidationError",
    "WORKER_STATUS",
    "calc_busy_packs_key",
    "calc_free_list_key",
    "calc_shared_free_list_key",
    "calc_shared_pack_mode_key",
    "calc_shared_unassigned_list_key",
    "calc_status_busy_field",
    "calc_status_free_field",
    "chain_feedback_queue",
    "decode_payload",
    "encode_payload",
    "format_calc_pack_id",
    "is_stable_calc_pack_id",
    "INTERNAL_REDIS_CONFIG",
    "make_fakeredis_queue",
]


def make_fakeredis_queue(**config: Any) -> RedisQueue:
    """Construct a RedisQueue backed by fakeredis (for unit tests)."""
    import fakeredis

    codec = str(config.get("codec", "json")).strip().lower()
    client = fakeredis.FakeStrictRedis(decode_responses=codec == "json")
    return RedisQueue(config, client=client)
