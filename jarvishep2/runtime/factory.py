#!/usr/bin/env python3
"""TaskFactory — Worker lifecycle manager for Jarvis-HEP V2.

D9.4: composition of private ``_MonitorLoop`` / ``_Watchdog`` collaborators;
explicit construction preferred over the deprecated singleton shell.
"""

from __future__ import annotations

import copy
import os
import signal
import threading
import time
from collections import deque
from collections.abc import Callable, Mapping
from typing import Any

from jarvishep2.management.team import ManagerTeam
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.redis_queue import RedisQueue
from jarvishep2.runtime_config import WATCHDOG_DEFAULTS
from jarvishep2.runtime.worker import Worker
from jarvishep2.monitoring.run_summary import ProgressRate, format_scan_progress



def _optional_positive_pid(value: Any) -> int | None:
    if value is None or value == "":
        return None
    try:
        pid = int(value)
    except (TypeError, ValueError):
        return None
    return pid if pid > 0 else None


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
        self._progress_start = None
        self._next_progress = 0.0
        self._progress_rate = ProgressRate()

    def get_snapshot(self) -> dict[str, Any]:
        with self._snapshot_lock:
            return copy.deepcopy(self._snapshot)

    def clear(self) -> None:
        self._last_op_counts.clear()
        self._progress_rate = ProgressRate()
        self._progress_start = None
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
        core = factory._core
        report = False
        if (core is not None and core._execution_started and not core._interrupt_requested
                and not core._shutdown_in_progress and not core._scan_completed):
            now = time.monotonic()
            if self._progress_start is None:
                self._progress_start = now
                self._next_progress = now + 10
            if now >= self._next_progress:
                report = True
                self._next_progress = now + 10
        snap["sample_stats"] = self._carry_forward_section(
            prev,
            "sample_stats",
            # Claiming a slow task changes running without bumping op_count.
            refresh=report or self._subsystem_refresh_needed(
                "sample", op_counts, prev, "sample_stats"
            ),
            supplier=redis.fetch_sample_stats,
        )

        self._last_op_counts = dict(op_counts)
        if self._progress_start is not None and core is not None:
            with self._snapshot_lock:
                if not core._scan_completed and not core._shutdown_in_progress:
                    self._progress(core, snap["sample_stats"], report=report)
        return snap

    def _progress(self, core, stats, *, report, final=False):
        now = time.monotonic()
        elapsed = now - (self._progress_start if self._progress_start is not None else now)
        restored = core._persisted_records_count if core._resume_policy == "resume" else 0
        finished = int(stats.get("completed", 0)) + int(stats.get("failed", 0))
        rate = self._progress_rate.observe(now, finished - restored)
        if report:
            options = dict(elapsed=elapsed, restored=restored, rate=rate, warming=not rate, final=final)
            args = (core.config, core.sampler, stats)
            self._logger.info(format_scan_progress(*args, **options), extra={
                "screen": True, "progress_done": final,
                "progress_line": format_scan_progress(*args, compact=True, **options),
            })

    def finish_progress(self, core, outcome):
        with self._snapshot_lock:
            stats = dict(completed=outcome.completed, failed=outcome.failed,
                         running=outcome.extras.get("running", 0))
            self._progress(core, stats, report=True, final=True)

    def start(self, *, update_hz: float) -> None:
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
    """Read-only Worker observations for the manager loop."""

    def __init__(self, factory: TaskFactory) -> None:
        self._factory = factory
        self.stale_sec = float(WATCHDOG_DEFAULTS["stale_sec"])
        self.poll_interval_sec = float(WATCHDOG_DEFAULTS["poll_interval_sec"])
        self.max_sample_retries = 3
        self.inflight_idle_grace_sec = float(WATCHDOG_DEFAULTS["inflight_idle_grace_sec"])
        self._inflight_idle_since: dict[int, float] = {}
        self._inflight_idle_identity: dict[int, tuple[Any, ...]] = {}
        self._snapshot_read_errors: set[int] = set()
        self._logger = get_jarvis_logger("factory.watchdog")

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

    def inspect_workers(self, *, report, healthy=None) -> None:
        """Report observations only. A heartbeat never authorizes a retry."""
        redis = self._factory.redis
        for worker in list(self._factory.workers):
            if not worker.is_alive():
                report(worker, reason="process_exit")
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
                    report(worker, reason="stale_heartbeat")
                elif ready:
                    report(worker, reason="inflight_without_busy")
                continue
            if (time.time() - last_seen) > self.stale_sec:
                report(worker, reason="stale_heartbeat")
                continue
            if ready:
                report(worker, reason="inflight_without_busy")
            elif healthy is not None:
                healthy(worker)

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

    def _reset_cooldown_if_healthy(self, worker: Worker) -> None:
        spawned = float(getattr(worker, "_spawned_at", 0.0) or 0.0)
        if spawned <= 0.0 or (time.time() - spawned) < self.stale_sec:
            return
        factory = self._factory
        consec = getattr(factory, "_consecutive_failures", None)
        if isinstance(consec, dict):
            consec[int(worker.worker_id)] = 0


class TaskFactory(ManagerTeam):
    """Worker lifecycle + monitor + watchdog for Jarvis-HEP V2.

    Prefer constructing an instance and holding it on ``Jarvis2Core.factory``.
    ``get_instance`` remains as a deprecated compatibility shell for older tests
    and monitor attach.

    The Factory does **not** execute tasks, hold calculators, or own Sample
    objects. During a normal run it only manages Worker processes and serves
    read-only monitor snapshots (invariant #6 — one Sample per Worker).

    Internals (D9.4): ``_MonitorLoop`` owns snapshot collection; ``_Watchdog``
    reports observations to WorkerManager. Public methods stay on this facade.
    """

    _instance: TaskFactory | None = None
    _lock = threading.Lock()

    def __init__(self, redis_config: dict[str, Any] | None = None) -> None:
        self.redis_config = dict(redis_config or {})
        self.redis: RedisQueue | None = None
        self.workers: list[Worker] = []
        self._run_started_at: float | None = None
        self._peak_workers_alive = 0
        self._respawn_count = 0
        self._workers_total = 0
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
        self._logger = get_jarvis_logger("factory")
        self._monitor = _MonitorLoop(self)
        self._watchdog = _Watchdog(self)
        self._archive_admission = None
        self._startup_failure: str | None = None
        self._startup_lock = threading.RLock()
        self._init_management()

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
        if self.ready:
            return None  # WorkerManager owns replacement handshakes.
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
        self.check_management()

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

    def get_run_metrics(self) -> dict[str, Any]:
        """Project run counters for run_summary (WP-D5.2). Honest ``None`` for untracked."""
        submitted = 0
        ok = 0
        failed = 0
        timings = {}
        if self.redis is not None:
            stats = self.redis.fetch_sample_stats()
            lengths = self.redis.get_queue_lengths()
            ok = int(stats.get("completed", 0) or 0)
            failed = int(stats.get("failed", 0) or 0)
            running = int(stats.get("running", 0) or 0)
            queued = int(lengths.get("task_queue_length", 0) or 0)
            # op_count counts Redis sends, including watchdog retries.
            submitted = ok + failed + running + queued
            if isinstance(self.redis, RedisQueue):
                timings = self.redis.fetch_run_timings()
        alive = sum(1 for worker in self.workers if worker.is_alive())
        return {
            "submitted": submitted,
            "ok": ok,
            "failed": failed,
            "configured_workers": self._workers_total or len(self.workers),
            "peak_alive_workers": max(self._peak_workers_alive, alive),
            "peak_active_workers": 0,
            # The summary computes mean busy Workers using elapsed wall time.
            "mean_active_workers": None,
            "total_point_eval_sec": None,
            "completed_durations_sec": None,
            "retry_count": None,
            "run_started_at": self._run_started_at,
            **timings,
        }

    @staticmethod
    def _force_stop_worker(worker: Worker) -> None:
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

    def stop_all_workers(self, *, graceful: bool = True, join_timeout: float = 30.0) -> None:
        """Stop all tracked Workers; SIGTERM first, then guaranteed SIGKILL fallback."""
        if not self.workers:
            return
        if graceful and self.manager is not None:
            self.quiesce_workers(interrupted=True, timeout=join_timeout)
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
                # scheduler/FileOperation wait.  Explicit shutdown uses
                # SIGKILL and joins the process.
                self._force_stop_worker(worker)
        survivors = [worker for worker in self.workers if worker.is_alive()]
        if survivors:
            self._logger.error(
                "failed to stop Worker pid(s): %s",
                [worker.pid for worker in survivors],
            )
        # A dead managed process still owns its registration until recovery.
        if self.manager is None:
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

    def start_monitor(self, *, update_hz: float = 2.0) -> None:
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
        """Configure observations. Only the manager loop can recover Workers."""
        self._respawn_cooldown_sec_base = max(0.0, float(respawn_cooldown_sec_base))
        self._respawn_cooldown_sec_cap = max(0.0, float(respawn_cooldown_sec_cap))
        self._death_window_sec = max(1.0, float(death_window_sec))
        self._death_rate_abs_min = max(0, int(death_rate_abs_min))
        self._death_rate_frac = max(0.0, float(death_rate_frac))
        self._degraded_frac = max(0.0, float(degraded_frac))
        self._pause_grace_sec = max(0.0, float(pause_grace_sec))
        self.observe = enabled
        self._watchdog.stale_sec = max(1.0, float(stale_sec))
        self._watchdog.poll_interval_sec = max(0.1, float(poll_interval_sec))
        self._watchdog.inflight_idle_grace_sec = max(0.0, float(inflight_idle_grace_sec))
        self._watchdog.max_sample_retries = max(0, int(max_sample_retries))
        if self.manager:
            self.tasks.retries = self._watchdog.max_sample_retries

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

    def shutdown(self, *, wait: bool = True, workers_aborted: bool = False) -> None:
        """Stop monitor, signal Workers, join, and close the Redis connection."""
        self._monitor.stop()
        if self.manager is not None:
            self.manager.stop()
        # A forced user stop leaves registrations and writer evidence for
        # recovery. It must never be retried here as a clean shutdown.
        if not self.drained and not workers_aborted:
            try:
                self.quiesce_workers(wait=wait)
            except Exception:
                self.stop_all_workers(graceful=False)
                raise
        if self._own_lease and self.redis is not None:
            try:
                if self.manager and not self.closed and not workers_aborted:
                    self.finish_management(clean=True)
            finally:
                self.redis.release_control_lock(self._own_lease)
                self._own_lease = None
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
        self._respawn_count = 0
        self._workers_total = 0
        self._consecutive_failures.clear()
        self._death_times.clear()
        self._scan_mode = "running"
        self._startup_failure = None
        self._archive_admission = None
        self._logger.info("TaskFactory shutdown complete")


__all__ = ["TaskFactory"]
