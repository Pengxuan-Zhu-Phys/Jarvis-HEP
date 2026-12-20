#!/usr/bin/env python3
"""TaskFactory — Worker lifecycle manager for Jarvis-HEP V2.

D9.4: composition of private ``_MonitorLoop`` / ``_Watchdog`` collaborators;
explicit construction preferred over the deprecated singleton shell.
"""

from __future__ import annotations

import copy
import json
import os
import signal
import subprocess
import threading
import time
from collections import deque
from collections.abc import Callable, Mapping
from typing import Any

from jarvishep2.calculator_pools import register_calculator_pools
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.redis_queue import RedisQueue
from jarvishep2.runtime_config import WATCHDOG_DEFAULTS
from jarvishep2.runtime.worker import Worker, submit_terminal_result

_FILE_OPERATION_TITLE_PREFIX = "Jarvis-FileOperation"


def _optional_positive_pid(value: Any) -> int | None:
    if value is None or value == "":
        return None
    try:
        pid = int(value)
    except (TypeError, ValueError):
        return None
    return pid if pid > 0 else None


def _parse_pid_list(raw: Any) -> list[int]:
    if raw is None or raw == "":
        return []
    if isinstance(raw, (list, tuple)):
        items: Any = list(raw)
    else:
        try:
            items = json.loads(str(raw))
        except (TypeError, ValueError, json.JSONDecodeError):
            return []
    if not isinstance(items, list):
        return []
    pids: list[int] = []
    for item in items:
        pid = _optional_positive_pid(item)
        if pid is not None:
            pids.append(pid)
    return pids


def _ps_command_by_pid() -> dict[int, str]:
    """PID → command using the same ``ps`` source as list_jarvis_processes.

    Never read ``/proc/{pid}/comm``: Linux truncates comm to 16 bytes
    (``Jarvis-FileOperat``), so ``startswith("Jarvis-FileOperation")`` would
    never match and FileOperation killpg would silently no-op.
    """
    try:
        completed = subprocess.run(
            ["ps", "-ax", "-o", "pid=,command="],
            capture_output=True,
            text=True,
            check=False,
            timeout=2.0,
        )
    except (OSError, subprocess.TimeoutExpired):
        # Fail closed: skip FileOperation killpg rather than freeze recovery.
        return {}
    if int(completed.returncode) != 0:
        return {}
    mapping: dict[int, str] = {}
    for line in (completed.stdout or "").splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split(None, 1)
        if len(parts) < 2:
            continue
        try:
            pid = int(parts[0])
        except ValueError:
            continue
        mapping[pid] = parts[1].strip()
    return mapping


def _is_file_operation_command(command: str) -> bool:
    text = str(command or "").strip()
    if not text:
        return False
    argv0 = text.split(None, 1)[0]
    return argv0.startswith(_FILE_OPERATION_TITLE_PREFIX) or text.startswith(
        _FILE_OPERATION_TITLE_PREFIX
    )


class _MonitorLoop:
    """Op_count-gated snapshot collector + background updater (D5.1 / D9.4)."""

    def __init__(self, factory: TaskFactory) -> None:
        self._factory = factory
        self._snapshot: dict[str, Any] = {}
        self._snapshot_lock = threading.RLock()
        self._last_op_counts: dict[str, int] = {}
        self._thread: threading.Thread | None = None
        self._running = False
        self._logger = get_jarvis_logger("factory.monitor")

    def get_snapshot(self) -> dict[str, Any]:
        with self._snapshot_lock:
            return copy.deepcopy(self._snapshot)

    def clear(self) -> None:
        self._last_op_counts.clear()
        with self._snapshot_lock:
            self._snapshot = {}

    def _worker_status(self) -> list[dict[str, Any]]:
        rows: list[dict[str, Any]] = []
        for worker in self._factory.workers:
            rows.append(
                {
                    "worker_id": worker.worker_id,
                    "pid": worker.pid,
                    "alive": worker.is_alive(),
                    "name": worker.name,
                }
            )
        return rows

    def _fetch_workers_redis(self) -> dict[str, dict[str, Any]]:
        redis = self._factory.redis
        if redis is None:
            return {}
        worker_ids = [str(worker.worker_id) for worker in self._factory.workers]
        if not worker_ids:
            return {}
        heartbeats = redis.fetch_worker_status(worker_ids)
        read_boards = getattr(redis, "read_proc_boards", None)
        boards = (
            read_boards("worker", owner_ids=worker_ids)
            if callable(read_boards)
            else {}
        )
        merged: dict[str, dict[str, Any]] = {}
        for worker_id in worker_ids:
            row = dict(heartbeats.get(worker_id) or {})
            row.pop("current_task", None)
            row.pop("u_coords", None)
            row.pop("execution_plan", None)
            board = dict(boards.get(worker_id) or {})
            if board:
                row.update(board)
            row.pop("current_task", None)
            row.pop("u_coords", None)
            row.pop("execution_plan", None)
            merged[worker_id] = row
        return merged

    @staticmethod
    def _carry_forward_section(
        prev: dict[str, Any],
        key: str,
        *,
        refresh: bool,
        supplier: Callable[[], Any],
    ) -> Any:
        if refresh:
            return supplier()
        value = prev.get(key)
        if value is None:
            return supplier()
        return copy.deepcopy(value)

    def _subsystem_refresh_needed(
        self,
        kind: str,
        op_counts: dict[str, int],
        prev: dict[str, Any],
        section_key: str,
    ) -> bool:
        current = int(op_counts.get(kind, 0))
        last_seen = self._last_op_counts.get(kind, -1)
        return current > last_seen or section_key not in prev

    def collect_latest_status(self) -> dict[str, Any]:
        """Collect queue/stats snapshot from Redis with op_count gating."""
        factory = self._factory
        workers_alive = sum(1 for worker in factory.workers if worker.is_alive())
        factory._peak_workers_alive = max(factory._peak_workers_alive, workers_alive)
        snap: dict[str, Any] = {
            "timestamp": time.time(),
            "workers": self._worker_status(),
            "workers_alive": workers_alive,
            "workers_total": len(factory.workers),
        }
        redis = factory.redis
        if redis is None:
            return snap

        with self._snapshot_lock:
            prev = self._snapshot

        op_counts = redis.get_all_op_counts()
        snap["op_counts"] = op_counts

        lengths = redis.get_queue_lengths()
        snap["task_queue_length"] = lengths["task_queue_length"]
        snap["archive_queue_length"] = lengths["archive_queue_length"]

        snap["worker_heartbeats"] = self._carry_forward_section(
            prev,
            "worker_heartbeats",
            refresh=self._subsystem_refresh_needed(
                "worker", op_counts, prev, "worker_heartbeats"
            ),
            supplier=self._fetch_workers_redis,
        )
        managed = getattr(factory, "_management_pools", None)
        if managed:
            now = time.monotonic()
            refresh_calc = not prev or now >= getattr(self, "_next_pool_refresh", 0)
        else:
            refresh_calc = self._subsystem_refresh_needed(
                "calculator", op_counts, prev, "calculator_status"
            )
        snap["calculator_status"] = self._carry_forward_section(
            prev,
            "calculator_status",
            refresh=refresh_calc,
            supplier=factory.calculators.monitor if managed else redis.fetch_calculator_status,
        )
        if managed and refresh_calc:
            self._next_pool_refresh = now + 0.1
        snap["sample_stats"] = self._carry_forward_section(
            prev,
            "sample_stats",
            refresh=self._subsystem_refresh_needed(
                "sample", op_counts, prev, "sample_stats"
            ),
            supplier=redis.fetch_sample_stats,
        )

        self._last_op_counts = dict(op_counts)
        return snap

    def start(self, *, update_hz: float = 120.0) -> None:
        if self._thread is not None and self._thread.is_alive():
            return
        self._running = True
        interval = 1.0 / max(1.0, float(update_hz))

        def _loop() -> None:
            while self._running:
                try:
                    latest = self.collect_latest_status()
                    with self._snapshot_lock:
                        self._snapshot = latest
                except Exception as exc:
                    self._logger.warning("monitor snapshot update failed -> %s", exc)
                time.sleep(interval)

        self._thread = threading.Thread(
            target=_loop,
            name="Jarvis-FactoryMonitor",
            daemon=True,
        )
        self._thread.start()

    def stop(self, *, join_timeout: float = 2.0) -> None:
        self._running = False
        if self._thread is not None:
            self._thread.join(timeout=join_timeout)
            if self._thread.is_alive():
                self._logger.warning("monitor thread did not stop within timeout")
            self._thread = None


class _Watchdog:
    """Worker liveness watchdog: stale heartbeat / process exit → recover (D6.1 / D9.4)."""

    def __init__(self, factory: TaskFactory) -> None:
        self._factory = factory
        self._thread: threading.Thread | None = None
        self._running = False
        self.stale_sec = float(WATCHDOG_DEFAULTS["stale_sec"])
        self.poll_interval_sec = float(WATCHDOG_DEFAULTS["poll_interval_sec"])
        self.max_sample_retries = 3
        self.inflight_idle_grace_sec = float(WATCHDOG_DEFAULTS["inflight_idle_grace_sec"])
        self._inflight_idle_since: dict[int, float] = {}
        self._inflight_idle_identity: dict[int, tuple[Any, ...]] = {}
        self._snapshot_read_errors: set[int] = set()
        self._last_reclaimed_uuids: list[str] = []
        self._last_requeued_uuids: list[str] = []
        self._logger = get_jarvis_logger("factory.watchdog")

    def start(
        self,
        *,
        enabled: bool = True,
        stale_sec: float = WATCHDOG_DEFAULTS["stale_sec"],
        poll_interval_sec: float = WATCHDOG_DEFAULTS["poll_interval_sec"],
        max_sample_retries: int = 3,
        inflight_idle_grace_sec: float = WATCHDOG_DEFAULTS["inflight_idle_grace_sec"],
    ) -> None:
        if not enabled:
            return
        if self._thread is not None and self._thread.is_alive():
            return
        self.stale_sec = max(1.0, float(stale_sec))
        self.poll_interval_sec = max(0.1, float(poll_interval_sec))
        self.max_sample_retries = max(0, int(max_sample_retries))
        self.inflight_idle_grace_sec = max(0.0, float(inflight_idle_grace_sec))
        self._inflight_idle_since.clear()
        self._inflight_idle_identity.clear()
        self._snapshot_read_errors.clear()
        self._running = True

        def _loop() -> None:
            while self._running:
                try:
                    self.inspect_workers()
                except Exception as exc:
                    self._logger.warning("watchdog inspection failed -> %s", exc)
                time.sleep(self.poll_interval_sec)

        self._thread = threading.Thread(
            target=_loop,
            name="Jarvis-FactoryWatchdog",
            daemon=True,
        )
        self._thread.start()

    def stop(self, *, join_timeout: float = 2.0) -> bool:
        self._running = False
        if self._thread is not None:
            self._thread.join(timeout=join_timeout)
            if self._thread.is_alive():
                self._logger.warning("watchdog thread did not stop within timeout")
                return False
            self._thread = None
        return True

    @staticmethod
    def heartbeat_timestamp(heartbeat: dict[str, Any]) -> float:
        for key in ("last_heartbeat", "ts"):
            raw = heartbeat.get(key)
            if raw is None or raw == "":
                continue
            try:
                return float(raw)
            except (TypeError, ValueError):
                continue
        return 0.0

    def worker_heartbeat(self, worker_id: int) -> dict[str, Any]:
        redis = self._factory.redis
        if redis is None:
            return {}
        rows = redis.fetch_worker_status([str(worker_id)])
        return dict(rows.get(str(worker_id)) or {})

    def inspect_workers(self, *, report=None, healthy=None) -> None:
        # A candidate manager consumes observations without legacy recovery side effects.
        handle = report if report is not None else self.handle_worker_failure
        if report is None and self._factory.poll_startup_failure():
            return
        redis = self._factory.redis
        for worker in list(self._factory.workers):
            if not worker.is_alive():
                handle(worker, reason="process_exit")
                continue
            if redis is None:
                continue
            snapshot = self._read_snapshot(worker)
            if snapshot is None:
                continue
            heartbeat = snapshot["heartbeat"]
            # A replacement process must not inherit its predecessor's heartbeat.
            if self._heartbeat_matches_worker(worker, heartbeat):
                last_seen = self.heartbeat_timestamp(heartbeat)
            else:
                last_seen = 0.0
            ready = self._inflight_idle_ready(worker, snapshot)
            if last_seen <= 0:
                age = time.time() - worker._spawned_at  # AttributeError = bug
                if age > self.stale_sec:
                    handle(worker, reason="stale_heartbeat")
                elif ready:
                    handle(worker, reason="inflight_without_busy")
                continue
            if (time.time() - last_seen) > self.stale_sec:
                handle(worker, reason="stale_heartbeat")
                continue
            if ready:
                handle(worker, reason="inflight_without_busy")
            elif healthy is not None:
                healthy(worker)
            elif report is None:
                self._reset_cooldown_if_healthy(worker)
        if report is not None:
            return
        factory = self._factory
        evaluate = getattr(factory, "_evaluate_fuse", None)
        if callable(evaluate):
            evaluate()
        fill = getattr(factory, "_fill_empty_slots", None)
        if callable(fill):
            fill()

    def _clear_inflight_idle(self, worker_id: int) -> None:
        self._inflight_idle_since.pop(worker_id, None)
        self._inflight_idle_identity.pop(worker_id, None)

    def _read_snapshot(self, worker: Worker) -> dict[str, Any] | None:
        worker_id = int(worker.worker_id)
        try:
            snapshot = self._factory.redis._watchdog_snapshot(str(worker_id))
        except Exception as exc:
            self._clear_inflight_idle(worker_id)
            if worker_id not in self._snapshot_read_errors:
                self._logger.warning("worker %d watchdog read failed; deferring inspection -> %s", worker_id, exc)
                self._snapshot_read_errors.add(worker_id)
            return None
        self._snapshot_read_errors.discard(worker_id)
        return snapshot

    @staticmethod
    def _heartbeat_matches_worker(worker: Worker, heartbeat: Mapping[str, Any]) -> bool:
        pid = _optional_positive_pid(heartbeat.get("pid"))
        return pid is None or pid == worker.pid

    def _idle_identity(self, worker: Worker, snapshot: Mapping[str, Any]) -> tuple[Any, ...] | None:
        heartbeat = snapshot["heartbeat"]
        status = str(heartbeat.get("status") or "").strip().lower()
        task = snapshot.get("task") or {}
        uuid = str(task.get("uuid") or "").strip()
        if (
            int(snapshot["inflight_count"]) <= 0
            or status not in {"idle", "", "starting"}
            or not uuid
            or not self._heartbeat_matches_worker(worker, heartbeat)
        ):
            return None
        try:
            retry = int(task.get("_retry_count", 0) or 0)
        except (TypeError, ValueError):
            return None
        return (worker.pid, worker._spawned_at, uuid, retry)

    def _inflight_idle_ready(self, worker: Worker, snapshot: Mapping[str, Any]) -> bool:
        """Count only repeated observations of the same process/task attempt.

        BLMOVE precedes status=busy. Different tasks' transition windows must
        never accumulate into one apparent stall, even if every poll sees idle.
        """
        worker_id = int(worker.worker_id)
        identity = self._idle_identity(worker, snapshot)
        if identity is None:
            self._clear_inflight_idle(worker_id)
            return False
        now = time.monotonic()
        since = self._inflight_idle_since.get(worker_id)
        if since is None or self._inflight_idle_identity.get(worker_id) != identity:
            self._inflight_idle_identity[worker_id] = identity
            self._inflight_idle_since[worker_id] = now
            return self.inflight_idle_grace_sec <= 0.0
        return (now - since) >= self.inflight_idle_grace_sec

    def confirm_inflight_idle(self, worker: Worker) -> dict[str, Any] | None:
        """Recheck under Factory's recovery lock, immediately before SIGKILL."""
        worker_id = int(worker.worker_id)
        expected = self._inflight_idle_identity.get(worker_id)
        snapshot = self._read_snapshot(worker)
        if snapshot is None:
            return None
        if expected is None or self._idle_identity(worker, snapshot) != expected:
            self._clear_inflight_idle(worker_id)
            return None
        if not self._inflight_idle_ready(worker, snapshot):
            return None
        return snapshot

    def _reset_cooldown_if_healthy(self, worker: Worker) -> None:
        spawned = float(getattr(worker, "_spawned_at", 0.0) or 0.0)
        if spawned <= 0.0 or (time.time() - spawned) < self.stale_sec:
            return
        factory = self._factory
        consec = getattr(factory, "_consecutive_failures", None)
        if isinstance(consec, dict):
            consec[int(worker.worker_id)] = 0

    @staticmethod
    def force_stop_worker(worker: Worker) -> None:
        if not worker.is_alive():
            return
        if worker.pid is not None:
            try:
                os.kill(worker.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        worker.join(timeout=2.0)
        if worker.is_alive():
            worker.terminate()
            worker.join(timeout=2.0)

    def requeue_in_flight_task(
        self,
        heartbeat: dict[str, Any],
        *,
        worker_id: str,
    ) -> bool:
        self._last_reclaimed_uuids = []
        self._last_requeued_uuids = []
        redis = self._factory.redis
        if redis is None:
            return False

        def fail_exhausted(task: dict[str, Any], *, claimed: bool) -> None:
            uuid = str(task.get("uuid") or heartbeat.get("current_sample") or "")
            if not uuid:
                raise ValueError("exhausted task has no UUID")
            failure = {
                "uuid": uuid, "status": "Failed", "observables": {},
                "error": "worker_failure_retries_exhausted",
            }
            if task.get("sample_index") is not None:
                failure["sample_index"] = task["sample_index"]
            submit_terminal_result(
                redis, getattr(self._factory, "_worker_spawn_template", {}), failure,
                task=task, worker_id=worker_id if claimed else None,
            )

        # Keep retryable attempts recoverable until their replacements are
        # queued. Exhausted attempts consume their own claims separately.
        if isinstance(redis, RedisQueue):
            retries = []
            for raw, task in redis.inflight_attempts(worker_id):
                if int(task.get("_retry_count", 0) or 0) >= self.max_sample_retries:
                    fail_exhausted(task, claimed=True)
                    self._last_reclaimed_uuids.append(str(task["uuid"]))
                else:
                    retries.append((raw, task))
            if not redis.retry_inflight_tasks(worker_id, retries):
                return False
            self._last_requeued_uuids = [str(task["uuid"]) for _, task in retries]
            self._last_reclaimed_uuids.extend(self._last_requeued_uuids)
            return True

        # Compatibility for queue adapters without Redis claim transactions.
        reclaim = getattr(redis, "reclaim_inflight_task", None)
        if callable(reclaim):
            payloads = list(reclaim(worker_id) or [])
        else:
            task = redis.decode_heartbeat_task(heartbeat)
            payloads = [task] if task else []
        self._last_reclaimed_uuids.extend(str(task.get("uuid") or "") for task in payloads)
        to_requeue: list[dict[str, Any]] = []
        for task in payloads:
            retry_count = int(task.get("_retry_count", 0) or 0)
            if retry_count >= self.max_sample_retries:
                fail_exhausted(task, claimed=False)
                continue
            task["_retry_count"] = retry_count + 1
            to_requeue.append(task)
        if not to_requeue:
            return False
        # One MULTI for the whole newest-to-oldest LPUSH batch.
        lpush_tasks = getattr(redis, "lpush_tasks", None)
        if callable(lpush_tasks):
            lpush_tasks(to_requeue)
        else:
            lpush_task = getattr(redis, "lpush_task", None)
            for task in to_requeue:
                if callable(lpush_task):
                    lpush_task(task)
                else:
                    redis.push_task(task)
        self._last_requeued_uuids = [str(task.get("uuid") or "") for task in to_requeue]
        return True

    @staticmethod
    def kill_orphan_process_groups(pids: list[int]) -> int:
        """SIGKILL session-leader process groups orphaned by a dead Worker.

        Children run with ``start_new_session=True`` (calculators) or child-side
        ``os.setsid()`` (FileOperation), so killing the Worker does not kill
        them. Empty pgid is a no-op. Never ``os.kill`` a non-leader — that
        helper stays on FileOperation parent ``shutdown()`` only.

        Only ``getpgid(pid) == pid`` is killpg'd. A recycled pid that happens
        to be a session leader can still be hit; this does not close the
        theoretical PID-reuse hole. FileOperation title checks shrink that
        window but a reused leader whose ``ps`` command= also prefixes
        ``Jarvis-FileOperation`` can still be killed.

        Linux ``/proc/{pid}/comm`` truncates to 16 bytes (``Jarvis-FileOperat``),
        so ``startswith("Jarvis-FileOperation")`` would never match. Title
        checks must use ``ps -ax -o pid=,command=`` like
        ``process_cleanup.list_jarvis_processes``.
        """
        killed = 0
        for pid in pids:
            try:
                if os.getpgid(pid) != pid:
                    continue
                os.killpg(pid, signal.SIGKILL)
                killed += 1
            except (ProcessLookupError, PermissionError, OSError):
                continue
        return killed

    @staticmethod
    def kill_orphan_from_children_board(board: Mapping[str, Any]) -> int:
        """Kill session-leader pgids from a children board.

        Empty ``file_operation_pgid`` is a no-op (never ``os.kill`` the pid).
        FileOperation: require ``ps -ax -o pid=,command=`` prefix
        ``Jarvis-FileOperation`` (allow ``:<scan>``). Do not read
        ``/proc/{pid}/comm`` — Linux truncates comm to 16 bytes
        (``Jarvis-FileOperat``), so a startswith guard would never match.

        Calculator: session-leader only, no Jarvis- title check (binaries are
        not named Jarvis-). PID reuse of a session leader remains a residual
        risk; this does not close the factory.py PID-reuse hole.
        """
        if not board:
            return 0
        killed = 0
        fo_pgid = _optional_positive_pid(board.get("file_operation_pgid"))
        if fo_pgid is not None:
            commands = _ps_command_by_pid()
            try:
                if os.getpgid(fo_pgid) == fo_pgid and _is_file_operation_command(
                    commands.get(fo_pgid, "")
                ):
                    os.killpg(fo_pgid, signal.SIGKILL)
                    killed += 1
            except (ProcessLookupError, PermissionError, OSError):
                pass
        for pid in _parse_pid_list(board.get("calc_pgids")):
            if pid == fo_pgid:
                continue
            try:
                if os.getpgid(pid) != pid:
                    continue
                os.killpg(pid, signal.SIGKILL)
                killed += 1
            except (ProcessLookupError, PermissionError, OSError):
                continue
        return killed

    def handle_worker_failure(self, worker: Worker, *, reason: str) -> None:
        # Lifecycle recovery stays on TaskFactory so duck-typed unit stubs
        # (``TaskFactory._handle_worker_failure(fake, worker, ...)``) keep working.
        self._factory._handle_worker_failure(worker, reason=reason)


class TaskFactory:
    """Worker lifecycle + monitor + watchdog for Jarvis-HEP V2.

    Prefer constructing an instance and holding it on ``Jarvis2Core.factory``.
    ``get_instance`` remains as a deprecated compatibility shell for older tests
    and monitor attach.

    The Factory does **not** execute tasks, hold calculators, or own Sample
    objects. During a normal run it only manages Worker processes and serves
    read-only monitor snapshots (invariant #6 — one Sample per Worker).

    Internals (D9.4): ``_MonitorLoop`` owns snapshot collection; ``_Watchdog``
    owns dead-Worker recovery. Public methods stay on this facade.
    """

    _instance: TaskFactory | None = None
    _lock = threading.Lock()

    def __init__(self, redis_config: dict[str, Any] | None = None) -> None:
        self.redis_config = dict(redis_config or {})
        self.redis: RedisQueue | None = None
        self.workers: list[Worker] = []
        self._run_started_at: float | None = None
        self._peak_workers_alive = 0
        self._worker_spawn_template: dict[str, Any] = {}
        self._redis_connection_config: dict[str, Any] = {}
        self._recovery_lock = threading.Lock()
        self._last_recovered_pid: dict[int, int | None] = {}
        self._respawn_count = 0
        self._workers_total = 0
        self._cooldown_until: dict[int, float] = {}
        self._consecutive_failures: dict[int, int] = {}
        self._death_times: deque[float] = deque()
        self._scan_mode = "running"
        self._set_scan_mode: Callable[..., None] | None = None
        self._core: Any = None
        self._respawn_cooldown_sec_base = 5.0
        self._respawn_cooldown_sec_cap = 60.0
        self._death_window_sec = 60.0
        self._death_rate_abs_min = 10
        self._death_rate_frac = 0.20
        self._degraded_frac = 0.10
        self._pause_grace_sec = 60.0
        self._fuse_low_since: float | None = None
        self._fuse_zero_alive_since: float | None = None
        self._last_respawn_ts: float | None = None
        self._logger = get_jarvis_logger("factory")
        self._monitor = _MonitorLoop(self)
        self._watchdog = _Watchdog(self)
        self._archive_admission = None
        self._startup_failure: str | None = None
        self._startup_lock = threading.RLock()

    @staticmethod
    def _launch_worker(worker: Worker) -> None:
        enable = getattr(worker, "enable_startup_report", None)
        if callable(enable):
            enable()
        try:
            worker.start()
        except BaseException:
            close = getattr(worker, "close_startup_report", None)
            if callable(close):
                close()
            raise
        worker._spawned_at = time.time()

    def poll_startup_failure(self) -> str | None:
        with self._startup_lock:
            if self._startup_failure:
                return self._startup_failure
            for worker in list(self.workers):
                read = getattr(worker, "startup_status", None)
                status = read() if callable(read) else None
                if status and status.get("error"):
                    self._startup_failure = (
                        f"Worker {worker.worker_id} initialization failed: {status['error']}"
                    )
                    self._scan_mode = "stopping"
                    if callable(self._set_scan_mode):
                        self._set_scan_mode("stopping", stop_reason=self._startup_failure)
                    self.request_worker_shutdown()
                    break
            return self._startup_failure

    def raise_if_startup_failed(self) -> None:
        error = self.poll_startup_failure()
        if error:
            raise RuntimeError(error)

    def _wait_for_worker_startup(self, workers: list[Worker], timeout: float) -> None:
        pending = [worker for worker in workers if callable(getattr(worker, "startup_status", None))]
        deadline = time.monotonic() + timeout
        while pending:
            self.raise_if_startup_failed()
            for worker in list(pending):
                with self._startup_lock:
                    status = worker.startup_status()
                if status and status.get("ready"):
                    pending.remove(worker)
                elif not worker.is_alive():
                    # The pipe may become readable between the previous poll and exit.
                    self.raise_if_startup_failed()
                    raise RuntimeError(f"Worker {worker.worker_id} exited during initialization (exitcode={worker.exitcode})")
            if pending and time.monotonic() >= deadline:
                raise RuntimeError(f"Worker initialization timed out after {timeout:g}s")
            if pending:
                time.sleep(0.05)

    def wait_for_worker_startup(self, *, timeout: float = 120.0) -> None:
        """Wait after other services spawn, so startup can proceed concurrently."""
        try:
            self._wait_for_worker_startup(list(self.workers), timeout)
        except Exception:
            self._scan_mode = "stopping"
            self.stop_all_workers(graceful=True, join_timeout=5.0)
            for worker in self.workers:
                worker.close_startup_report()
            raise

    @classmethod
    def get_instance(cls, redis_config: dict[str, Any] | None = None) -> TaskFactory:
        """Deprecated process-local singleton shell.

        Prefer ``TaskFactory(redis_config)`` held by the caller (e.g. Jarvis2Core).
        """
        with cls._lock:
            if cls._instance is None:
                cls._instance = cls(redis_config)
            elif redis_config and not cls._instance.redis_config:
                # Only fill empty config; never silently overwrite an active factory.
                cls._instance.redis_config.update(redis_config)
            return cls._instance

    @classmethod
    def reset_instance(cls) -> None:
        """Reset the deprecated singleton shell (tests / monitor attach)."""
        with cls._lock:
            cls._instance = None

    def init_redis(self, *, client: Any = None) -> RedisQueue:
        """Build the control-process Redis client."""
        self.redis = RedisQueue(self.redis_config, client=client)
        self.redis.connect()
        return self.redis

    def _alive_workers(self) -> list[Worker]:
        return [worker for worker in self.workers if worker.is_alive()]

    def prepare_archive_admission(self, workers: int, policy: Mapping[str, Any]) -> str:
        from uuid import uuid4

        from jarvishep2.runtime.archive_backpressure import ArchiveAdmissionLoop

        assert self.redis is not None
        epoch = uuid4().hex
        self.redis.init_archive_admission(epoch, workers)
        self._archive_admission = ArchiveAdmissionLoop(
            self.redis, self._logger,
            high_water_sec=policy["high_water_sec"], low_water_sec=policy["low_water_sec"],
        )
        return epoch

    def start_workers(self, n: int, **worker_kwargs: Any) -> list[Worker]:
        """Spawn ``n`` Worker processes via the spawn context.

        Each :class:`Worker` receives only picklable connection settings derived
        from the control-process queue; child Workers open their own Redis clients
        in ``run()``.

        Raises:
            RuntimeError: If Redis is not initialized or workers are already running.
        """
        if n <= 0:
            return []
        if self.redis is None:
            raise RuntimeError(
                "TaskFactory.init_redis() must be called before start_workers()"
            )

        alive = self._alive_workers()
        if alive:
            raise RuntimeError(
                f"start_workers refused: {len(alive)} worker process(es) already running"
            )
        self.workers = [worker for worker in self.workers if worker.is_alive()]

        redis_config = self.redis.connection_config()
        shared_config = dict(worker_kwargs)
        self._redis_connection_config = dict(redis_config)
        self._worker_spawn_template = copy.deepcopy(shared_config)
        register_calculator_pools(self.redis, shared_config)
        started: list[Worker] = []
        self._startup_failure = None
        try:
            for worker_id in range(n):
                config = copy.deepcopy(shared_config)
                worker = Worker(worker_id, redis_config, config)
                self._launch_worker(worker)
                started.append(worker)
                self.workers.append(worker)
        except BaseException:
            self._scan_mode = "stopping"
            self.stop_all_workers(graceful=True, join_timeout=5.0)
            for worker in started:
                close = getattr(worker, "close_startup_report", None)
                if callable(close):
                    close()
            raise
        self._workers_total = max(int(getattr(self, "_workers_total", 0) or 0), n)
        if self._run_started_at is None:
            self._run_started_at = time.time()
        self._peak_workers_alive = max(
            self._peak_workers_alive, len(self._alive_workers())
        )
        self._logger.info("started %d worker process(es)", len(started))
        return started

    def get_run_metrics(self) -> dict[str, Any]:
        """Project run counters for run_summary (WP-D5.2). Honest ``None`` for untracked."""
        submitted = 0
        ok = 0
        failed = 0
        if self.redis is not None:
            stats = self.redis.fetch_sample_stats()
            lengths = self.redis.get_queue_lengths()
            ok = int(stats.get("completed", 0) or 0)
            failed = int(stats.get("failed", 0) or 0)
            running = int(stats.get("running", 0) or 0)
            queued = int(lengths.get("task_queue_length", 0) or 0)
            # op_count counts Redis sends, including watchdog retries.
            submitted = ok + failed + running + queued
        alive = sum(1 for worker in self.workers if worker.is_alive())
        return {
            "submitted": submitted,
            "ok": ok,
            "failed": failed,
            "configured_workers": len(self.workers),
            "peak_active_workers": max(self._peak_workers_alive, alive),
            # Instantaneous alive count is not a true mean; leave unset until tracked.
            "mean_active_workers": None,
            "total_point_eval_sec": None,
            "completed_durations_sec": None,
            "retry_count": None,
            "run_started_at": self._run_started_at,
        }

    def stop_all_workers(self, *, graceful: bool = True, join_timeout: float = 30.0) -> None:
        """Stop all tracked Workers; SIGTERM first, then guaranteed SIGKILL fallback."""
        if not self.workers:
            return
        if graceful:
            self.request_worker_shutdown()
            for worker in self.workers:
                if worker.is_alive():
                    worker.join(timeout=join_timeout)
        for worker in self.workers:
            if worker.is_alive():
                # Worker installs a SIGTERM handler, so Process.terminate()
                # merely repeats the graceful request and cannot break a stuck
                # scheduler/FileOperation wait.  The watchdog fallback uses
                # SIGKILL and joins the process.
                self._watchdog.force_stop_worker(worker)
        survivors = [worker for worker in self.workers if worker.is_alive()]
        if survivors:
            self._logger.error(
                "failed to stop Worker pid(s): %s",
                [worker.pid for worker in survivors],
            )
        self.workers = survivors

    def request_worker_shutdown(self) -> None:
        """Signal live Workers to stop after the current Sample."""
        if getattr(self, "_archive_admission", None) is not None:
            self._archive_admission.stop()
        for worker in self.workers:
            if worker.is_alive() and worker.pid is not None:
                try:
                    os.kill(worker.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass

    def get_monitor_snapshot(self) -> dict[str, Any]:
        """Return an in-memory deepcopy of the latest monitor snapshot."""
        return self._monitor.get_snapshot()

    # Compatibility aliases for pre-D9.4 tests that poked private fields.
    @property
    def _snapshot(self) -> dict[str, Any]:
        return self._monitor._snapshot

    @_snapshot.setter
    def _snapshot(self, value: dict[str, Any]) -> None:
        self._monitor._snapshot = value

    @property
    def _updater_thread(self) -> threading.Thread | None:
        return self._monitor._thread

    @property
    def _running(self) -> bool:
        return self._monitor._running

    @property
    def _watchdog_thread(self) -> threading.Thread | None:
        return self._watchdog._thread

    @property
    def _watchdog_running(self) -> bool:
        return self._watchdog._running

    @property
    def _watchdog_stale_sec(self) -> float:
        return self._watchdog.stale_sec

    @_watchdog_stale_sec.setter
    def _watchdog_stale_sec(self, value: float) -> None:
        self._watchdog.stale_sec = float(value)

    @property
    def _watchdog_poll_interval_sec(self) -> float:
        return self._watchdog.poll_interval_sec

    @_watchdog_poll_interval_sec.setter
    def _watchdog_poll_interval_sec(self, value: float) -> None:
        self._watchdog.poll_interval_sec = float(value)

    @property
    def _max_sample_retries(self) -> int:
        return self._watchdog.max_sample_retries

    @_max_sample_retries.setter
    def _max_sample_retries(self, value: int) -> None:
        self._watchdog.max_sample_retries = int(value)

    # --- thin facades kept for tests / call sites that reach into private methods ---
    def _collect_latest_status(self) -> dict[str, Any]:
        return self._monitor.collect_latest_status()

    def _worker_status(self) -> list[dict[str, Any]]:
        return self._monitor._worker_status()

    def _fetch_workers_redis(self) -> dict[str, dict[str, Any]]:
        return self._monitor._fetch_workers_redis()

    def _start_snapshot_updater(self, *, update_hz: float = 120.0) -> None:
        self._monitor.start(update_hz=update_hz)

    def start_monitor(self, *, update_hz: float = 120.0) -> None:
        """Launch the background snapshot updater thread."""
        self._monitor.start(update_hz=update_hz)

    def start_watchdog(
        self,
        *,
        enabled: bool = True,
        stale_sec: float = WATCHDOG_DEFAULTS["stale_sec"],
        poll_interval_sec: float = WATCHDOG_DEFAULTS["poll_interval_sec"],
        max_sample_retries: int = 3,
        respawn_cooldown_sec_base: float = 5.0,
        respawn_cooldown_sec_cap: float = 60.0,
        death_window_sec: float = 60.0,
        death_rate_abs_min: int = 10,
        death_rate_frac: float = 0.20,
        degraded_frac: float = 0.10,
        pause_grace_sec: float = 60.0,
        inflight_idle_grace_sec: float = WATCHDOG_DEFAULTS["inflight_idle_grace_sec"],
    ) -> None:
        """Launch the Worker watchdog (WP-D6.1 / D26.1 PB-11)."""
        self._respawn_cooldown_sec_base = max(0.0, float(respawn_cooldown_sec_base))
        self._respawn_cooldown_sec_cap = max(0.0, float(respawn_cooldown_sec_cap))
        self._death_window_sec = max(1.0, float(death_window_sec))
        self._death_rate_abs_min = max(0, int(death_rate_abs_min))
        self._death_rate_frac = max(0.0, float(death_rate_frac))
        self._degraded_frac = max(0.0, float(degraded_frac))
        self._pause_grace_sec = max(0.0, float(pause_grace_sec))
        self._watchdog.start(
            enabled=enabled,
            stale_sec=stale_sec,
            poll_interval_sec=poll_interval_sec,
            max_sample_retries=max_sample_retries,
            inflight_idle_grace_sec=inflight_idle_grace_sec,
        )

    @staticmethod
    def _heartbeat_timestamp(heartbeat: dict[str, Any]) -> float:
        return _Watchdog.heartbeat_timestamp(heartbeat)

    def _worker_heartbeat(self, worker_id: int) -> dict[str, Any]:
        watchdog = getattr(self, "_watchdog", None)
        if watchdog is not None:
            return watchdog.worker_heartbeat(worker_id)
        return {}

    def _inspect_workers(self) -> None:
        self._watchdog.inspect_workers()

    def _force_stop_worker(self, worker: Worker) -> None:
        _Watchdog.force_stop_worker(worker)

    def _requeue_in_flight_task(
        self,
        heartbeat: dict[str, Any],
        *,
        worker_id: str,
    ) -> bool:
        # Prefer composed watchdog when present; duck-typed stubs may override.
        watchdog = getattr(self, "_watchdog", None)
        if watchdog is not None:
            return watchdog.requeue_in_flight_task(heartbeat, worker_id=str(worker_id))
        return False

    @staticmethod
    def _kill_orphan_process_groups(pids: list[int]) -> int:
        return _Watchdog.kill_orphan_process_groups(pids)

    @staticmethod
    def _kill_orphan_from_children_board(board: Mapping[str, Any]) -> int:
        return _Watchdog.kill_orphan_from_children_board(board)

    def _handle_worker_failure(self, worker: Worker, *, reason: str) -> None:
        """Kill → sweep slots → requeue task → respawn (D6.1 recovery).

        Implemented on the factory so unit tests can call
        ``TaskFactory._handle_worker_failure(stub, worker, ...)`` with a
        SimpleNamespace that supplies the same private hooks.
        """
        worker_id = int(worker.worker_id)
        dead_pid = worker.pid
        watchdog = getattr(self, "_watchdog", None)
        with self._recovery_lock:
            if self._last_recovered_pid.get(worker_id) == dead_pid:
                return
            if self.redis is None:
                return

            if reason == "inflight_without_busy":
                if watchdog is None or not any(item is worker for item in self.workers):
                    return
                snapshot = watchdog.confirm_inflight_idle(worker)
                if snapshot is None:
                    return
                observed = snapshot["heartbeat"]
                self._logger.warning(
                    "stopping worker %d (reason=%s, pid=%s, inflight_uuid=%s, "
                    "retry_count=%s, status=%s, heartbeat_uuid=%s, "
                    "idle_elapsed_sec=%.3f, heartbeat_age_sec=%.3f)",
                    worker_id, reason, dead_pid, snapshot["task"]["uuid"],
                    snapshot["task"].get("_retry_count", 0), observed.get("status"),
                    observed.get("current_sample"),
                    time.monotonic() - watchdog._inflight_idle_since[worker_id],
                    time.time() - watchdog.heartbeat_timestamp(observed),
                )
            if watchdog is not None:
                watchdog._clear_inflight_idle(worker_id)

            # Kill first, sweep after: with stable PackIDs a slot IS its shadow
            # directory, so returning a stale-heartbeat Worker's slot while the
            # Worker is still alive would let a new owner write into the same
            # directory concurrently.
            self._force_stop_worker(worker)

            heartbeat = self._worker_heartbeat(worker_id)
            children_board: dict[str, Any] = {}
            read_board = getattr(self.redis, "read_children_board", None)
            if callable(read_board):
                try:
                    children_board = dict(read_board(str(worker_id)) or {})
                except Exception:
                    children_board = {}
            if children_board:
                kill_from_board = getattr(self, "_kill_orphan_from_children_board", None)
                if callable(kill_from_board):
                    orphans_killed = kill_from_board(children_board)
                else:
                    orphans_killed = _Watchdog.kill_orphan_from_children_board(
                        children_board
                    )
            else:
                orphan_pids = self.redis.decode_heartbeat_subprocess_pids(heartbeat)
                orphans_killed = self._kill_orphan_process_groups(orphan_pids)
            held_packs = self.redis.decode_heartbeat_held_packs(heartbeat)
            released = self.redis.sweep_held_calc_slots(held_packs)
            requeued = self._requeue_in_flight_task(
                heartbeat, worker_id=str(worker_id)
            )
            self.workers = [
                item for item in self.workers if item.worker_id != worker_id
            ]
            heartbeat_uuid = _inflight_uuid_from_heartbeat(self.redis, heartbeat)
            reclaimed_uuids = getattr(watchdog, "_last_reclaimed_uuids", [])
            requeued_uuids = getattr(watchdog, "_last_requeued_uuids", [])
            deaths = getattr(self, "_death_times", None)
            if deaths is not None:
                try:
                    deaths.append(time.time())
                except Exception:
                    pass
            consec = getattr(self, "_consecutive_failures", None)
            if isinstance(consec, dict):
                consec[worker_id] = int(consec.get(worker_id, 0) or 0) + 1
            evaluate = getattr(self, "_evaluate_fuse", None)
            if callable(evaluate):
                evaluate()
            now = time.time()
            scan_mode = str(getattr(self, "_scan_mode", "running") or "running")
            cooldown_until = getattr(self, "_cooldown_until", None)
            if not isinstance(cooldown_until, dict):
                cooldown_until = {}
            until = float(cooldown_until.get(worker_id, 0.0) or 0.0)
            skip_respawn = scan_mode in {"paused", "stopping", "draining"} or now < until
            self._last_recovered_pid[worker_id] = dead_pid
            logger = getattr(self, "_logger", None)
            if skip_respawn:
                if logger is not None:
                    logger.warning(
                        "cooldown skip respawn worker %d (reason=%s, requeued=%s, "
                        "heartbeat_uuid=%s, reclaimed_uuids=%s, requeued_uuids=%s, "
                        "cooldown=%.1f, scan_mode=%s)",
                        worker_id,
                        reason,
                        requeued,
                        heartbeat_uuid,
                        reclaimed_uuids,
                        requeued_uuids,
                        max(0.0, until - now),
                        scan_mode,
                    )
                return
            replacement = Worker(
                worker_id,
                self._redis_connection_config,
                copy.deepcopy(self._worker_spawn_template),
            )
            TaskFactory._launch_worker(replacement)
            self.workers.append(replacement)
            self._respawn_count += 1
            self._last_respawn_ts = time.time()
            self._peak_workers_alive = max(
                self._peak_workers_alive, len(self._alive_workers())
            )
            delay_fn = getattr(self, "_respawn_delay", None)
            delay = float(delay_fn(worker_id)) if callable(delay_fn) else 5.0
            cooldown_until[worker_id] = time.time() + delay
            try:
                self._cooldown_until = cooldown_until
            except Exception:
                pass
            if logger is not None:
                logger.warning(
                    "recovered dead worker %d (reason=%s, requeued=%s, "
                    "heartbeat_uuid=%s, reclaimed_uuids=%s, requeued_uuids=%s, "
                    "cooldown=%.1f, scan_mode=%s, "
                    "orphans_killed=%d, released_slots=%d, new_pid=%s)",
                    worker_id,
                    reason,
                    requeued,
                    heartbeat_uuid,
                    reclaimed_uuids,
                    requeued_uuids,
                    delay,
                    scan_mode,
                    orphans_killed,
                    released,
                    replacement.pid,
                )

    def _float_attr(self, name: str, default: float) -> float:
        if not hasattr(self, name):
            return float(default)
        raw = getattr(self, name)
        if raw is None:
            return float(default)
        return float(raw)

    def _int_attr(self, name: str, default: int) -> int:
        if not hasattr(self, name):
            return int(default)
        raw = getattr(self, name)
        if raw is None:
            return int(default)
        return int(raw)

    def _respawn_delay(self, worker_id: int) -> float:
        base = self._float_attr("_respawn_cooldown_sec_base", 5.0)
        cap = self._float_attr("_respawn_cooldown_sec_cap", 60.0)
        consec = getattr(self, "_consecutive_failures", None)
        n = 1
        if isinstance(consec, dict):
            n = max(1, int(consec.get(int(worker_id), 1)))
        delay = min(cap, base * (2 ** max(0, n - 1)))
        if str(getattr(self, "_scan_mode", "running") or "running") == "degraded":
            delay = max(delay, 20.0)
        return float(delay)

    def _fuse_thresholds(self) -> tuple[int, float, float]:
        total = self._int_attr("_workers_total", 0)
        if total <= 0:
            total = max(1, len(getattr(self, "workers", []) or []))
        degraded_frac = self._float_attr("_degraded_frac", 0.10)
        death_rate_frac = self._float_attr("_death_rate_frac", 0.20)
        abs_min = self._int_attr("_death_rate_abs_min", 10)
        return total, degraded_frac * total, max(float(abs_min), death_rate_frac * total)

    def _death_count_in_window(self, now: float) -> int:
        window = self._float_attr("_death_window_sec", 60.0)
        deaths = getattr(self, "_death_times", None)
        if deaths is None:
            return 0
        try:
            while deaths and (now - float(deaths[0])) > window:
                deaths.popleft()
        except Exception:
            return 0
        return len(deaths)

    def _evaluate_fuse(self) -> None:
        now = time.time()
        death_count = self._death_count_in_window(now)
        total, degraded_threshold, pause_threshold = self._fuse_thresholds()
        alive = sum(1 for worker in list(self.workers) if worker.is_alive())
        mode = str(getattr(self, "_scan_mode", "running") or "running")
        if mode in {"draining", "stopping"}:
            self._publish_fuse(mode, death_count=death_count, alive=alive)
            return
        pause_grace = self._float_attr("_pause_grace_sec", 60.0)
        below = death_count < degraded_threshold
        if below:
            low_since = getattr(self, "_fuse_low_since", None)
            if low_since is None:
                self._fuse_low_since = now
                low_since = now
            low_long_enough = (now - float(low_since)) >= pause_grace
        else:
            self._fuse_low_since = None
            low_long_enough = False
        new_mode = mode
        pause_reason = ""
        if mode == "running":
            if death_count >= pause_threshold:
                new_mode = "paused"
                pause_reason = "death_rate"
            elif death_count >= degraded_threshold:
                new_mode = "degraded"
                pause_reason = "death_rate"
        elif mode == "degraded":
            if death_count >= pause_threshold:
                new_mode = "paused"
                pause_reason = "death_rate"
            elif low_long_enough:
                new_mode = "running"
            else:
                pause_reason = "death_rate"
        elif mode == "paused":
            pause_reason = "death_rate"
            if alive == 0:
                zero_since = getattr(self, "_fuse_zero_alive_since", None)
                if zero_since is None:
                    self._fuse_zero_alive_since = now
                    zero_since = now
                if (now - float(zero_since)) >= pause_grace:
                    new_mode = "stopping"
                    pause_reason = "workers_alive=0"
            else:
                self._fuse_zero_alive_since = None
                if low_long_enough:
                    new_mode = "running"
                    pause_reason = ""
        if new_mode != mode:
            self._scan_mode = new_mode
            if new_mode == "running":
                self._fuse_low_since = None
                self._fuse_zero_alive_since = None
            logger = getattr(self, "_logger", None)
            if logger is not None:
                log = logger.error if new_mode in {"paused", "stopping"} else logger.warning
                log(
                    "scan_mode=%s death_rate_1m=%s workers_alive=%s pause_reason=%s",
                    new_mode,
                    death_count,
                    alive,
                    pause_reason,
                )
        if new_mode == "degraded" and not pause_reason:
            pause_reason = "death_rate"
        self._publish_fuse(
            new_mode,
            death_count=death_count,
            alive=alive,
            pause_reason=pause_reason,
        )
        if new_mode == "stopping" and mode != "stopping":
            self._request_fuse_interrupt(pause_reason=pause_reason or "workers_alive=0")
        if mode == "paused" and new_mode == "running":
            fill = getattr(self, "_fill_empty_slots", None)
            if callable(fill):
                fill()

    def _publish_fuse(
        self,
        scan_mode: str,
        *,
        death_count: int,
        alive: int,
        pause_reason: str = "",
    ) -> None:
        setter = getattr(self, "_set_scan_mode", None)
        if not callable(setter):
            core = getattr(self, "_core", None)
            setter = getattr(core, "_set_scan_mode", None) if core is not None else None
        if not callable(setter):
            return
        fields: dict[str, Any] = {
            "pause_reason": pause_reason,
            "workers_alive": int(alive),
            "workers_respawned": int(getattr(self, "_respawn_count", 0) or 0),
            "death_window_respawns": int(death_count),
            "death_rate_1m": int(death_count),
        }
        last_respawn = getattr(self, "_last_respawn_ts", None)
        if last_respawn is not None:
            fields["last_respawn_ts"] = last_respawn
        setter(scan_mode, **fields)

    def _request_fuse_interrupt(self, *, pause_reason: str) -> None:
        core = getattr(self, "_core", None)
        if core is not None:
            core._interrupt_requested = True
        redis = getattr(core, "redis", None) if core is not None else None
        if redis is None:
            redis = getattr(self, "redis", None)
        closer = getattr(redis, "close", None)
        if callable(closer):
            try:
                closer()
            except Exception:
                pass
        shutdown = getattr(self, "request_worker_shutdown", None)
        if callable(shutdown):
            shutdown()
        logger = getattr(self, "_logger", None)
        if logger is not None:
            logger.error(
                "scan_mode=stopping pause_reason=%s; closed core redis clients",
                pause_reason,
            )

    def _fill_empty_slots(self) -> None:
        mode = str(getattr(self, "_scan_mode", "running") or "running")
        if mode in {"paused", "stopping", "draining"}:
            return
        if getattr(self, "redis", None) is None:
            return
        total = int(getattr(self, "_workers_total", 0) or 0)
        if total <= 0:
            return
        present = {int(worker.worker_id) for worker in list(self.workers)}
        now = time.time()
        cooldown = getattr(self, "_cooldown_until", None)
        if not isinstance(cooldown, dict):
            cooldown = {}
        delay_fn = getattr(self, "_respawn_delay", None)
        for worker_id in range(total):
            if worker_id in present:
                continue
            until = float(cooldown.get(worker_id, 0.0) or 0.0)
            if now < until:
                continue
            replacement = Worker(
                worker_id,
                getattr(self, "_redis_connection_config", {}) or {},
                copy.deepcopy(getattr(self, "_worker_spawn_template", {}) or {}),
            )
            TaskFactory._launch_worker(replacement)
            self.workers.append(replacement)
            present.add(worker_id)
            self._last_recovered_pid[worker_id] = replacement.pid
            self._respawn_count += 1
            self._last_respawn_ts = time.time()
            delay = float(delay_fn(worker_id)) if callable(delay_fn) else 5.0
            cooldown[worker_id] = time.time() + delay
            try:
                self._cooldown_until = cooldown
            except Exception:
                pass
            self._peak_workers_alive = max(
                getattr(self, "_peak_workers_alive", 0),
                len(self._alive_workers()),
            )
            logger = getattr(self, "_logger", None)
            if logger is not None:
                logger.warning(
                    "filled empty worker slot %d (cooldown=%.1f, scan_mode=%s)",
                    worker_id,
                    delay,
                    mode,
                )

    def quiesce_workers(self, *, wait: bool = True) -> bool:
        """Stop result producers while keeping their Redis queues available."""
        self._scan_mode = "stopping"
        self.request_worker_shutdown()
        if getattr(self, "_archive_admission", None) is not None:
            self._archive_admission.join()
        watchdog_stopped = self._watchdog.stop()
        self.stop_all_workers(graceful=wait)
        return watchdog_stopped and not self.workers

    def shutdown(self, *, wait: bool = True) -> None:
        """Stop monitor, signal Workers, join, and close the Redis connection."""
        self._monitor.stop()
        self.quiesce_workers(wait=wait)
        for worker in self.workers:
            close = getattr(worker, "close_startup_report", None)
            if callable(close):
                close()
        if self.redis is not None:
            if getattr(self, "_archive_admission", None) is not None and not self.workers:
                try:
                    self.redis.clear_archive_admission()
                except Exception as exc:
                    self._logger.warning("archive admission cleanup failed -> %s", exc)
            self.redis.close()
            self.redis = None
        self._monitor.clear()
        self._run_started_at = None
        self._peak_workers_alive = 0
        self._worker_spawn_template.clear()
        self._redis_connection_config.clear()
        self._last_recovered_pid.clear()
        self._respawn_count = 0
        self._workers_total = 0
        self._cooldown_until.clear()
        self._consecutive_failures.clear()
        self._death_times.clear()
        self._scan_mode = "running"
        self._fuse_low_since = None
        self._fuse_zero_alive_since = None
        self._last_respawn_ts = None
        self._startup_failure = None
        self._archive_admission = None
        self._logger.info("TaskFactory shutdown complete")


def _inflight_uuid_from_heartbeat(redis: Any, heartbeat: dict[str, Any]) -> str:
    task = None
    decode = getattr(redis, "decode_heartbeat_task", None)
    if callable(decode):
        try:
            task = decode(heartbeat)
        except Exception:
            task = None
    if isinstance(task, dict) and task.get("uuid"):
        return str(task.get("uuid") or "")
    return str(
        heartbeat.get("current_sample")
        or heartbeat.get("current_uuid")
        or heartbeat.get("current_task")
        or ""
    )


__all__ = ["TaskFactory"]
