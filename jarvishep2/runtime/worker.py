#!/usr/bin/env python3
"""Redis-backed Worker process for Jarvis-HEP V2.

D25.5: this process owns the Redis loop, heartbeat, FileOperation lifetime,
and signals. Mapper / layered physics live on :class:`SampleExecutor`.
"""

from __future__ import annotations

import json
import os
import signal
import threading
import time
from collections.abc import Mapping
from typing import Any

from jarvishep2.async_subprocess import AsyncSubprocessScheduler, SubprocessRuntimeConfig
from jarvishep2.command_parser import CommandParser
from jarvishep2.env_setup import EnvCapture, resolve_env_setup_sources
from jarvishep2.expression import ExpressionContext
from jarvishep2.feedback_return import LIKELIHOOD_FEEDBACK_VERSION
from jarvishep2.archive_handoff import list_product_names, resolve_staging_dir, stage_sample_dir
from jarvishep2.file_ops import DEFAULT_DELETE_METHOD, normalize_delete_method
from jarvishep2.file_operation_service import FileOperationService
from jarvishep2.likelihood import LogLikelihoodEvaluator, require_log_density
from jarvishep2.Module.calculator import CalculatorModule
from jarvishep2.logging import get_jarvis_logger, setup_jarvis_logging
from jarvishep2.mapper import build_mapper
from jarvishep2.monitoring.timing import EvaluationTimer
from jarvishep2.mp_context import get_spawn_context
from jarvishep2.operas import preload_operas
from jarvishep2.operas_functions import (
    build_operas_expression_context,
    operas_expression_functions_required,
)
from jarvishep2.redis_queue import (
    RedisQueue,
    classify_control_lock,
    control_lock_missing_grace_sec,
    next_control_lock_watch,
)
from jarvishep2.log_kv import is_expected_failure
from jarvishep2.sample import Sample, materialize_failure_artifacts
from jarvishep2.sample import ExecutionStep

from jarvishep2.runtime.sample_executor import SampleExecutor, stamp_task_sample_bucket

_SPAWN_CTX = get_spawn_context()
Process = _SPAWN_CTX.Process


def _session_leader_pids(pids: list[int]) -> list[int]:
    """Return PIDs that are currently session leaders (``getpgid(pid) == pid``)."""
    if not hasattr(os, "getpgid"):
        return []
    leaders: list[int] = []
    for raw in pids:
        try:
            pid = int(raw)
        except (TypeError, ValueError):
            continue
        if pid <= 0:
            continue
        try:
            if os.getpgid(pid) == pid:
                leaders.append(pid)
        except (ProcessLookupError, PermissionError, OSError):
            continue
    return leaders


def submit_terminal_result(
    redis: RedisQueue, config: Mapping[str, Any], info: dict[str, Any], *,
    task: Mapping[str, Any] | None = None, worker_id: str | None = None, timing=None,
) -> bool:
    """Publish the terminal state. Return whether this also consumed the claim."""
    feedback = None
    queue = None
    if config.get("completion_feedback"):
        feedback = {
            "uuid": info["uuid"],
            "sample_index": info.get("sample_index"),
            "terminal_status": info["status"],
        }
    elif config.get("publish_feedback") or config.get(LIKELIHOOD_FEEDBACK_VERSION):
        from jarvishep2.feedback_return import build_feedback_record

        queue = (task or {}).get("feedback_queue")
        version = config.get(LIKELIHOOD_FEEDBACK_VERSION)
        source = info
        if version is None and "LogL" not in info.get("observables", {}):
            source = {**info, "observables": {**info.get("observables", {}), "LogL": float("-inf")}}
        feedback = build_feedback_record(source, spec=config.get("feedback_return"), terminal_version=version)

    if worker_id is not None and task is not None and isinstance(redis, RedisQueue):
        if not redis.commit_inflight_result(worker_id, task, info, feedback, queue=queue, timing=timing):
            raise RuntimeError(f"lost inflight ownership for {info['uuid']}")
        return True

    # Direct process_task callers and minimal queue adapters have no claim.
    redis.submit_result(info)
    if feedback is not None:
        if config.get("completion_feedback"):
            redis.publish_feedback(feedback)
        else:
            redis.publish_feedback(feedback, queue=queue)
    return False


class Worker(Process):
    """Long-lived process that pulls one Sample at a time from Redis.

    ``__init__`` accepts either a live :class:`RedisQueue` (from the Factory) or
    a picklable connection mapping. Only the connection **settings** are stored
    for spawn; the child process builds its own Redis client in ``run()``.
    Physics runs on :class:`~jarvishep2.sample_executor.SampleExecutor`.
    """

    def __init__(
        self,
        worker_id: int,
        redis: RedisQueue | Mapping[str, Any],
        worker_config: Mapping[str, Any],
    ) -> None:
        super().__init__(name=f"Jarvis-Worker-{worker_id}", daemon=False)
        self.worker_id = int(worker_id)
        self.redis_config = RedisQueue.extract_connection_config(redis)
        self.worker_config = dict(worker_config)
        self._redis: RedisQueue | None = None
        self._mapper = None
        self._operas: dict[str, Any] = {}
        self._calculators: dict[str, CalculatorModule] = {}
        self._likelihood: LogLikelihoodEvaluator | None = None
        self._nuisance_profiler = None  # Profile1DProfiler | None
        self._expression_context: ExpressionContext | None = None
        self._scheduler: AsyncSubprocessScheduler | None = None
        self._command_parser: CommandParser | None = None
        self._delete_method = DEFAULT_DELETE_METHOD
        self._file_ops: FileOperationService | None = None
        self._children_board_open = True
        self._staging_dir = ""
        self._handoff_to_staging = False
        self._sample_buckets_enabled = True
        self._observables_lock: threading.Lock | None = None
        self._is_running = True
        self._current_sample_uuid: str | None = None
        self._sample_monitor = False
        self._current_task: dict[str, Any] | None = None
        # Created child-side in _init_redis: locks/events are not spawn-picklable.
        self._heartbeat_lock: threading.Lock | None = None
        self._heartbeat_publish_lock: threading.Lock | None = None
        self._calculator_waits = {}
        self._sample_started = None
        self._next_progress_log = 0.0
        self._last_status = "starting"
        self._heartbeat_stop: threading.Event | None = None
        self._heartbeat_thread: threading.Thread | None = None
        self._lease_missing_since: float | None = None
        self._inflight_submitted = False
        self._claimed_task: dict[str, Any] | None = None
        self._inflight_acked = False
        self._writer_pids = None
        self._startup_reader = None
        self._startup_writer = None
        self._startup_status = None

    def enable_startup_report(self) -> None:
        """Create a parent/child handshake before spawn (no Redis dependency)."""
        # Single writer (the scheduler event loop), read by the controller only
        # after this Worker exits. No lock can be stranded by SIGKILL.
        slots = max(1, len(self.worker_config.get("calculator_modules") or ()),
                    int(self.worker_config.get("subprocess_max_concurrency") or 0))
        directory = self.worker_config.get("_calculator_fence")
        if directory or getattr(self, "management_pools", None):
            from jarvishep2.management.writer_fence import WriterSlots
            self._writer_pids = WriterSlots(directory, self.management_instance, slots + 1)
        else:
            self._writer_pids = _SPAWN_CTX.RawArray("i", slots + 1)
        self._startup_reader, self._startup_writer = _SPAWN_CTX.Pipe(duplex=True)

    def start(self) -> None:
        super().start()
        if self._startup_writer is not None:
            self._startup_writer.close()
            self._startup_writer = None

    def startup_status(self):
        reader = self._startup_reader
        if reader is not None and self._startup_status is None and reader.poll():
            try:
                self._startup_status = reader.recv()
            except EOFError:
                self._startup_status = {"error": "Worker exited before reporting startup"}
            if not self._startup_status.get("ready"):
                reader.close()
                self._startup_reader = None
        return self._startup_status

    def confirm_activation(self) -> None:
        """Wake this specific process once, after its Redis registration commits."""
        reader = self._startup_reader
        if reader is not None:
            try:
                reader.send(self.management_instance)
            finally:
                reader.close()
                self._startup_reader = None

    def close_startup_report(self) -> None:
        for connection in (self._startup_reader, self._startup_writer):
            if connection is not None:
                connection.close()
        self._startup_reader = self._startup_writer = None

    def _report_startup(self, error: BaseException | None = None) -> None:
        writer = self._startup_writer
        if writer is not None:
            try:
                writer.send({"ready": error is None, "error": (
                    f"{type(error).__name__}: {error}" if error is not None else None
                )})
                if error is None:
                    # A signal still breaks the wait if management stops before
                    # activation. Redis checks remain authoritative on every claim.
                    while self._is_running:
                        if writer.poll(0.2):
                            if writer.recv() != self.management_instance:
                                self._is_running = False
                            break
            except (EOFError, OSError):
                self._is_running = False
            finally:
                writer.close()
                self._startup_writer = None

    def _get_executor(self) -> SampleExecutor:
        executor = getattr(self, "_executor", None)
        if executor is None:
            self._executor = SampleExecutor(self)
        return self._executor

    def _handle_signal(self, signum: int, _frame: Any) -> None:
        self._is_running = False

    def _hb_lock(self) -> threading.Lock:
        """Heartbeat-state lock, created lazily child-side (not spawn-picklable).

        First touch happens single-threaded (``_init_redis`` in the child, or
        the test harness driving Worker methods in-process), so lazy creation
        is race-free.
        """
        lock = self._heartbeat_lock
        if lock is None:
            lock = threading.Lock()
            self._heartbeat_lock = lock
            self._heartbeat_publish_lock = threading.Lock()
        return lock

    def _init_redis(self) -> None:
        """Connect to Redis in the child process (spawn-safe). Do not publish idle."""
        self._hb_lock()
        from jarvishep2.management.tasks import ManagedQueue
        from jarvishep2.management.execution import ManagedCalculator

        identity = getattr(self, "management_identity", None)
        if identity is None:
            raise RuntimeError("Worker requires a TaskFactory registration")
        self._redis = ManagedQueue(self.redis_config, identity)
        self._redis.connect()
        self._redis._dispatch_epoch = self.worker_config.get("_archive_admission_epoch")
        self._managed_calculators = {
            name: ManagedCalculator(self, pool, slot)
            for slot, (name, pool) in enumerate(self.management_pools.items(), 1)
        }
        self._redis.managed_pools = self.management_pools

    def _init_runtime(self) -> None:
        self._observables_lock = threading.Lock()
        self._delete_method = normalize_delete_method(
            self.worker_config.get("delete_method", DEFAULT_DELETE_METHOD)
        )
        # Dedicated FileOperation process (save/copy/delete). Inline mode for tests.
        file_ops_mode = str(
            self.worker_config.get("file_operation_mode")
            or self.worker_config.get("file_ops_mode")
            or "process"
        ).strip().lower()
        if file_ops_mode not in {"process", "inline"}:
            file_ops_mode = "process"
        scan_name = str(self.worker_config.get("scan_name") or "").strip()
        if not scan_name:
            sample_config = self.worker_config.get("sample_config") or {}
            if isinstance(sample_config, Mapping):
                scan_name = str(sample_config.get("scan_name") or "").strip()
        self._file_ops = FileOperationService.start(
            mode=file_ops_mode,
            delete_method=self._delete_method,
            scan_name=scan_name or None,
        )
        if self._writer_pids is not None:
            # No file operation can be submitted before this publication.
            self._writer_pids[0] = self._file_ops.pid or 0
        self._publish_children_board(reason="spawn")
        if "handoff_to_staging" in self.worker_config:
            self._handoff_to_staging = bool(self.worker_config.get("handoff_to_staging"))
        else:
            # Direct SAMPLE handoff is the only V2 task-card behavior. Tests
            # and internal callers may still opt into the low-level staging
            # helper explicitly with ``handoff_to_staging``.
            self._handoff_to_staging = False
        # Never mkdir staging/ for direct handoff (default).
        self._staging_dir = str(self.worker_config.get("staging_dir") or "").strip()
        if self._handoff_to_staging and not self._staging_dir:
            sample_config = self.worker_config.get("sample_config") or {}
            task_result_dir = str(sample_config.get("task_result_dir") or "").strip()
            if task_result_dir:
                self._staging_dir = resolve_staging_dir(task_result_dir, create=True)
        sample_dir_cfg = self.worker_config.get("sample_directory") or {}
        if isinstance(sample_dir_cfg, dict):
            self._sample_buckets_enabled = bool(sample_dir_cfg.get("enabled", True))
        self._mapper = build_mapper(self.worker_config.get("mapper"))
        expression_payload = {
            "opera_modules": self.worker_config.get("opera_modules"),
            "calculator_modules": self.worker_config.get("calculator_modules"),
            "likelihood_expressions": self.worker_config.get("likelihood_expressions"),
        }
        if operas_expression_functions_required(expression_payload):
            expression_context = build_operas_expression_context(required=True)
        else:
            expression_context = ExpressionContext()
        opera_configs = self.worker_config.get("opera_modules") or {}
        if isinstance(opera_configs, list):
            opera_configs = {
                str(item.get("name", f"Operas{index}")): item
                for index, item in enumerate(opera_configs)
            }
        self._operas = preload_operas(
            opera_configs,
            expression_context=expression_context,
        )
        expected_units = self.worker_config.get("unit_declarations")
        if expected_units is not None:
            from jarvishep2.operas_units import plan_identity, UnitBridgeError
            actual = [plan_identity(m._unit_plan) for m in self._operas.values() if m.units_enabled]
            if actual != expected_units:
                raise UnitBridgeError("Worker unit declarations differ from control preflight")
        calculator_configs = self.worker_config.get("calculator_modules") or []
        if isinstance(calculator_configs, dict):
            calculator_configs = list(calculator_configs.values())
        self._calculators = CalculatorModule.from_config_list(calculator_configs)
        layer_width = max(
            1,
            int(self.worker_config.get("subprocess_max_concurrency", 0) or 0),
            # The task already carries its resolved layers. Only calculators in
            # the current layer are submitted to this subprocess scheduler.
            len(self._calculators),
        )
        self._scheduler = AsyncSubprocessScheduler(
            SubprocessRuntimeConfig(
                max_concurrency=layer_width,
                log_policy="quiet",
                progress_interval_sec=3600.0,
            ),
            logger=get_jarvis_logger(
                "worker",
                worker_id=self.worker_id,
            ),
            on_active_pids_changed=self._on_active_calc_pids_changed,
            writer_pids=self._writer_pids,
        )
        self._scheduler.start()
        self._command_parser = CommandParser.from_picklable(self.worker_config.get("command_parser"))
        for module in self._calculators.values():
            module.attach_scheduler(self._scheduler)
            module.attach_portal_loops(self._get_executor().portal_loops)
            module.attach_command_parser(self._command_parser)
            module.attach_expression_context(expression_context)
            module.attach_file_ops(self._file_ops)
            sources = resolve_env_setup_sources(
                module.env_setup,
                command_parser=self._command_parser,
            )
            if sources:
                module.bind_env(EnvCapture.merged_env(sources))
        likelihood_exprs = self.worker_config.get("likelihood_expressions") or []
        self._likelihood = LogLikelihoodEvaluator(
            likelihood_exprs,
            expression_context=expression_context,
            strict=bool(self.worker_config.get(LIKELIHOOD_FEEDBACK_VERSION)),
        )
        self._expression_context = expression_context
        nuisance_cfg = self.worker_config.get("nuisance_config")
        if isinstance(nuisance_cfg, Mapping) and nuisance_cfg:
            from jarvishep2.Module.profile1d import Profile1DProfiler

            # Wrap the normalized internal block in its canonical YAML location.
            self._nuisance_profiler = Profile1DProfiler.from_config(
                {"Sampling": {"Nuisance": dict(nuisance_cfg)}},
                context=expression_context,
            )
        else:
            self._nuisance_profiler = None

    def _board_ttl_sec(self) -> int | None:
        raw = self.worker_config.get("board_ttl_sec")
        if raw is None or raw == "":
            return None
        try:
            return max(1, int(raw))
        except (TypeError, ValueError):
            return None

    def _file_operation_pgid(self) -> int | None:
        file_ops = self._file_ops
        if file_ops is None:
            return None
        raw = getattr(file_ops, "pgid", None)
        if raw is None or raw == "":
            return None
        try:
            pid = int(raw)
        except (TypeError, ValueError):
            return None
        return pid if pid > 0 else None

    def _calc_session_leader_pgids(self) -> list[int]:
        scheduler = self._scheduler
        if scheduler is None:
            return []
        return _session_leader_pids(scheduler.active_subprocess_pids())

    def _publish_children_board(self, *, reason: str = "heartbeat") -> None:
        if not self._children_board_open:
            return
        redis = self._redis
        if redis is None:
            return
        file_ops = self._file_ops
        fo_pid = file_ops.pid if file_ops is not None else None
        redis.publish_children_board(
            str(self.worker_id),
            file_operation_pid=fo_pid,
            file_operation_pgid=self._file_operation_pgid(),
            calc_pgids=self._calc_session_leader_pgids(),
            reason=reason,
            ttl_sec=self._board_ttl_sec(),
        )

    def _on_active_calc_pids_changed(self, _pids: list[int]) -> None:
        try:
            self._publish_children_board(reason="spawn" if _pids else "reap")
        except Exception as exc:
            try:
                get_jarvis_logger("worker", worker_id=self.worker_id).warning(
                    "children board publish failed -> %s", exc
                )
            except Exception:
                return

    def _publish_sample_overlay(self, action: str) -> None:
        """Sibling of process_task start/finally. Never called from heartbeat()."""
        if self._redis is None:
            return
        try:
            wid = str(int(self.worker_id))
            if action == "end":
                self._redis.clear_sample_overlay(wid)
                return
            self._redis.publish_sample_overlay(
                wid,
                {
                    "uuid": str(self._current_sample_uuid or ""),
                    "pid": os.getpid(),
                    "step": "",
                    "t0": time.time(),
                },
                subscribed=True,
            )
        except Exception as exc:
            try:
                get_jarvis_logger("worker", worker_id=self.worker_id).warning(
                    "sample overlay publish failed -> %s", exc
                )
            except Exception:
                return

    def _heartbeat(self, status: str | None = None) -> None:
        # Serialize snapshot AND publication. Otherwise a delayed idle snapshot
        # can overwrite busy from the main thread on a different Redis connection.
        self._hb_lock()
        assert self._heartbeat_publish_lock is not None
        with self._heartbeat_publish_lock:
            self._publish_heartbeat(status)

    def _publish_heartbeat(self, status: str | None = None) -> None:
        if self._redis is None:
            return
        now = time.time()
        # Publish status and sample together. Only the manager slot record
        # owns PackIDs, including across a delayed heartbeat.
        with self._hb_lock():
            if status is not None:
                self._last_status = status
            publish_status = self._last_status
            current_sample = self._current_sample_uuid
            waiting = sorted(self._calculator_waits)
        active_pids: list[int] = []
        if self._scheduler is not None:
            active_pids = list(self._scheduler.active_subprocess_pids())
        file_operation_pid = self._file_ops.pid if self._file_ops is not None else None
        if file_operation_pid is not None:
            active_pids.append(file_operation_pid)
        hb_fields: dict[str, Any] = {
            "status": publish_status,
            "pid": self.pid,
            "current_sample": current_sample,
            "last_heartbeat": now,
            "ts": now,
            "active_subprocess_pids": json.dumps(active_pids),
            "file_operation_pid": file_operation_pid,
            "file_operation_mode": (
                self._file_ops.mode if self._file_ops is not None else ""
            ),
            "board_ttl_sec": self._board_ttl_sec(),
        }
        if self.worker_config.get("_archive_admission_epoch"):
            hb_fields["wait_reason"] = (
                "archive_backpressure"
                if publish_status == "idle" and self._redis._dispatch_wait_reason == "paused"
                else ""
            )
        hb_fields["waiting_calculators"] = ",".join(waiting)
        if waiting:
            hb_fields["wait_reason"] = "waiting_calculator"
        else:
            hb_fields.setdefault("wait_reason", "")
        if self._children_board_open:
            hb_fields["file_operation_pgid"] = self._file_operation_pgid()
            hb_fields["calc_pgids"] = self._calc_session_leader_pgids()
            hb_fields["children_updated_reason"] = "heartbeat"
        if status == "busy":
            self._sample_monitor = self._redis.heartbeat(
                str(self.worker_id), check_sample_monitor=True, **hb_fields
            ) is True
        else:
            self._redis.heartbeat(str(self.worker_id), **hb_fields)

    def _log_long_sample(self, now: float) -> None:
        """Diagnostic only. Long calculations and resource waits are both valid."""
        with self._hb_lock():
            uuid = self._current_sample_uuid
            started = self._sample_started
            if not uuid or started is None or now < self._next_progress_log:
                return
            self._next_progress_log = now + 300
            waits = {name: round(now - since, 1) for name, since in self._calculator_waits.items()}
            held = {name: claim.pack for name, managed in self._managed_calculators.items()
                    if (claim := managed.active_claim) is not None}
            pids = list(self._writer_pids or ())
        get_jarvis_logger("worker", worker_id=self.worker_id).info(
            "Long sample worker=%s instance=%s uuid=%s elapsed=%.1fs "
            "waiting_seconds=%s active_packs=%s file_pid=%s calculator_groups=%s",
            self.worker_id, self.management_instance, uuid, now - started, waits, held,
            pids[0] if pids else None, [pid for pid in pids[1:] if pid],
        )

    def _heartbeat_loop(self, stop: threading.Event, interval_sec: float) -> None:
        """Refresh the heartbeat while long calculator commands run.

        The manager treats delayed heartbeats as observations only.
        """
        while not stop.wait(interval_sec):
            try:
                self._heartbeat()
                expected_owner = str(
                    self.worker_config.get("control_lock_owner") or ""
                ).strip()
                if expected_owner and self._redis is not None:
                    status = classify_control_lock(
                        self._redis.get_control_lock_owner(), expected_owner
                    )
                    decision, self._lease_missing_since = next_control_lock_watch(
                        status,
                        missing_since=self._lease_missing_since,
                        now=time.monotonic(),
                        grace_sec=control_lock_missing_grace_sec(),
                    )
                    if decision in {"shutdown_stolen", "shutdown_missing"}:
                        try:
                            get_jarvis_logger(
                                "worker", worker_id=self.worker_id
                            ).warning(
                                "control lock %s; Worker %s shutting down",
                                (
                                    "stolen"
                                    if decision == "shutdown_stolen"
                                    else "missing past grace"
                                ),
                                self.worker_id,
                            )
                        except Exception:
                            pass
                        self._is_running = False
                        return
                self._log_long_sample(time.monotonic())
            except Exception:  # pragma: no cover - heartbeat must never kill the Worker
                continue

    def _start_heartbeat_thread(self) -> None:
        interval = float(self.worker_config.get("heartbeat_interval_sec", 5.0) or 5.0)
        if interval <= 0:
            return
        self._heartbeat_stop = threading.Event()
        self._heartbeat_thread = threading.Thread(
            target=self._heartbeat_loop,
            args=(self._heartbeat_stop, max(0.1, interval)),
            name="JarvisWorkerHeartbeat",
            daemon=True,
        )
        self._heartbeat_thread.start()

    def _stop_heartbeat_thread(self) -> None:
        if self._heartbeat_stop is not None:
            self._heartbeat_stop.set()
        if self._heartbeat_thread is not None:
            self._heartbeat_thread.join(timeout=2.0)
        self._heartbeat_stop = None
        self._heartbeat_thread = None

    def _shutdown_runtime(self, worker_log: Any) -> None:
        """Best-effort child cleanup; one subsystem must never skip the next."""
        executor = getattr(self, "_executor", None)
        if executor is not None:
            try:
                executor.close()
            except Exception as exc:
                worker_log.warning("Calculator pool shutdown failed -> %s", exc)
        try:
            self._stop_heartbeat_thread()
        except Exception as exc:
            worker_log.warning("heartbeat shutdown failed -> %s", exc)
        try:
            self._heartbeat("stopped")
        except Exception as exc:
            worker_log.warning("final heartbeat failed -> %s", exc)
        self._children_board_open = False
        if self._scheduler is not None:
            try:
                disable = getattr(self._scheduler, "disable_active_pids_callback", None)
                if callable(disable):
                    disable()
            except Exception:
                pass
            try:
                self._scheduler.shutdown(wait=True)
            except Exception as exc:
                # Cleanup is deliberately independent: a scheduler timeout
                # must never skip FileOperation termination.
                worker_log.warning("scheduler shutdown failed -> %s", exc)
            finally:
                self._scheduler = None
        if self._redis is not None:
            try:
                owner_id = str(self.worker_id)
                self._redis.drop_proc_board("worker", owner_id=owner_id)
                self._redis.drop_proc_board("children", owner_id=owner_id)
            except Exception as exc:
                worker_log.warning("proc board drop failed -> %s", exc)
        if self._file_ops is not None:
            try:
                self._file_ops.shutdown()
            except Exception as exc:
                worker_log.warning("FileOperation shutdown failed -> %s", exc)
            finally:
                self._file_ops = None
        if self._redis is not None:
            try:
                self._redis.close()
            except Exception as exc:
                worker_log.warning("Worker Redis close failed -> %s", exc)
            finally:
                self._redis = None

    def _run_calculator_step(
        self,
        step_name: str,
        sample: Sample,
        *,
        selection_checked: bool = False,
    ) -> None:
        return self._get_executor()._run_calculator_step(step_name, sample, selection_checked=selection_checked)

    def _merge_calculator_observables(
        self,
        sample: Sample,
        step_name: str,
        pack_id: str,
        updated: Mapping[str, Any],
    ) -> None:
        return self._get_executor()._merge_calculator_observables(sample, step_name, pack_id, updated)

    def _force_serial_layers(self) -> bool:
        """Rollback switch: run same-layer calculators one after another."""
        return self._get_executor()._force_serial_layers()

    def _run_shared_mode_group(self, steps: list[ExecutionStep], sample: Sample) -> None:
        """Run one parent's modes serially, greedily preferring a warm mode."""
        return self._get_executor()._run_shared_mode_group(steps, sample)

    def _run_calculator_steps(self, calc_steps: list[ExecutionStep], sample: Sample) -> None:
        """Fan out independent calculators, but serialize shared-pack siblings."""
        return self._get_executor()._run_calculator_steps(calc_steps, sample)

    def _run_layer(self, layer: list[ExecutionStep], sample: Sample) -> None:
        """Run one execution-plan layer; fan out same-layer calculators concurrently."""
        return self._get_executor()._run_layer(layer, sample)

    def _rerun_physics_pipeline(self, sample: Sample) -> None:
        """Re-run calculator + opera steps (nuisance profile attempts)."""
        return self._get_executor()._rerun_physics_pipeline(sample)

    def _run_nuisance_optimize(self, sample: Sample) -> None:
        """Profile nuisance parameters (D13.4 Profile1D) and merge results."""
        return self._get_executor()._run_nuisance_optimize(sample)

    def _run_opera_step(self, step_name: str, sample: Sample) -> None:
        return self._get_executor()._run_opera_step(step_name, sample)

    def _run_likelihood(self, sample: Sample) -> None:
        return self._get_executor()._run_likelihood(sample)

    def _collect_cleanup_paths(self, sample: Sample) -> list[str]:
        if not isinstance(sample.info, dict):
            return []
        paths: list[str] = []
        for key in ("cleanup_paths", "staging_paths"):
            raw = sample.info.get(key)
            if isinstance(raw, str) and raw.strip():
                paths.append(raw.strip())
            elif isinstance(raw, list):
                paths.extend(str(item).strip() for item in raw if str(item).strip())
        return paths

    def _cleanup_transient_paths(self, sample: Sample) -> None:
        paths = self._collect_cleanup_paths(sample)
        if not paths:
            return
        if self._file_ops is not None:
            self._file_ops.delete(paths, missing_ok=True)
            return
        from jarvishep2.file_ops import delete_paths

        delete_paths(paths, method=self._delete_method, missing_ok=True)

    def _handoff_sample_to_staging(self, sample: Sample) -> None:
        """Fast metadata-only move of materialized work dirs into staging (WP-D4.1)."""
        if not sample.info.get("store_samples", True):
            return
        if not self._handoff_to_staging or not self._staging_dir:
            return
        if not isinstance(sample.info, dict):
            return
        save_dir = str(sample.info.get("save_dir") or "").strip()
        if not save_dir or not os.path.isdir(save_dir):
            return

        # Logger must already be closed (sample.close writes SUMMARY first).
        sample.close_logger()
        staging_path = stage_sample_dir(save_dir, self._staging_dir, sample.uuid)
        sample.record_handoff(
            staging_path=staging_path,
            product_list=list_product_names(staging_path),
            clear_save_dir=True,
        )

    def _stage_and_submit(self, sample: Sample) -> None:
        if self._redis is None:
            return
        self._inflight_submitted = False
        info = sample.to_info_dict()
        if self.worker_config.get("completion_feedback"):
            info["sample_index"] = sample.sample_index
        claimed = getattr(self, "_claimed_task", None)
        task = claimed or getattr(self, "_current_task", None)
        if task is None and getattr(sample, "feedback_queue", None):
            task = {"feedback_queue": sample.feedback_queue}
        self._inflight_acked = submit_terminal_result(
            self._redis, self.worker_config, info, task=task,
            worker_id=str(self.worker_id) if claimed is not None else None,
            timing=getattr(self, "_evaluation_timing", None),
        )
        self._inflight_submitted = True

    def process_task(self, task: Mapping[str, Any]) -> None:
        """Core pipeline: rebuild Sample, execute workflow, submit result."""
        self._evaluation_timer = EvaluationTimer()
        sample, sample_config, top = self._prepare_task(task)
        self._finish_task(sample, sample_config, top)

    def _prepare_task(self, task):
        sample_config = dict(self.worker_config.get("sample_config") or {})
        store_samples = sample_config.get("store_samples", True)
        payload = stamp_task_sample_bucket(
            self._redis,
            dict(task),
            enabled=self._sample_buckets_enabled and store_samples,
        )
        if not store_samples:
            for key in ("bucket_dir", "bucket_id", "bucket_name", "_bucket_parent"):
                payload.pop(key, None)

        sample = Sample.from_task_dict(payload)
        with self._hb_lock():
            self._current_task = payload
            self._current_sample_uuid = sample.uuid
        if self._claimed_task is None:  # The managed loop already published the claim.
            self._heartbeat("busy")
        if self._sample_monitor:
            self._publish_sample_overlay("start")
        top = get_jarvis_logger(
            "worker",
            worker_id=self.worker_id,
        ).bind(sample_uuid=sample.uuid)
        # Stamp bucket parent before set_config so materialize lands under SAMPLE/<bucket>/<uuid>.
        if payload.get("bucket_dir"):
            sample_config["_bucket_parent"] = payload["bucket_dir"]
            sample_config["bucket_dir"] = payload["bucket_dir"]
        if payload.get("bucket_id") is not None:
            sample_config["bucket_id"] = payload["bucket_id"]
        if payload.get("bucket_name"):
            sample_config["bucket_name"] = payload["bucket_name"]
        if task.get("_retry_count") and self._claimed_task is task:
            sample_config["_worker_retry"] = True
        # The Worker reports each failure. Forward the duplicate per-Sample
        # transcript to the console only for explicit debug sessions.
        sample_config.setdefault("_sample_worker_id", self.worker_id)
        sample_config.setdefault(
            "sample_log_to_console",
            str(self.worker_config.get("console_level") or "").upper() == "DEBUG",
        )
        sample_config.setdefault(
            "sample_log_silence",
            bool(self.worker_config.get("log_silence", False)),
        )
        sample_config.setdefault(
            "sample_console_level",
            "DEBUG"
            if str(self.worker_config.get("console_level") or "WARNING").upper() == "DEBUG"
            else "ERROR",
        )
        return sample, sample_config, top

    def _finish_task(self, sample, sample_config, top, *, batch_time=None, error=None):
        try:
            if error is not None:
                raise error
            if batch_time is None:
                sample.set_config(sample_config)
                sample.start()
                self._get_executor().process(sample)
            else:
                self._get_executor().process(sample, after_calculator=True)
            if self.worker_config.get(LIKELIHOOD_FEEDBACK_VERSION) and sample.status != "Failed":
                require_log_density(sample.observables.get("LogL"))
        except Exception as exc:
            if getattr(self, "_management_unresolved", False):
                raise
            sample.record_failure(exc)
            materialize_failure_artifacts(sample.info, error=exc)
            sample.log_failure_traceback(exc)
            # Multi-line command failures embed cwd/cmd/stderr; keep them intact.
            # Other errors carry their traceback to the worker log file.
            top.error("sample failed ->\n%s", exc, exc_info=not is_expected_failure(exc),
                      extra={"sample_failure": True})
        finally:
            if getattr(self, "_management_unresolved", False):
                # Leave inflight and scratch intact until recovery proves writer exit.
                self._is_running = False
                raise RuntimeError("managed Calculator recovery required")
            try:
                # Write Sample SUMMARY while the file logger is still open, then stage.
                sample.close()
                self._handoff_sample_to_staging(sample)
                self._evaluation_timing = self._evaluation_timer.finish()
                if batch_time is not None:
                    self._evaluation_timing = tuple(a + b for a, b in zip(self._evaluation_timing, batch_time))
                self._stage_and_submit(sample)
                # Managed attempts complete their bucket in the ACK script.
                if getattr(self, "_claimed_task", None) is None and self._redis is not None:
                    bucket_id = sample.info.get("bucket_id")
                    if bucket_id is not None:
                        self._redis.finish_sample_bucket(bucket_id)
                self._cleanup_transient_paths(sample)
            except Exception as cleanup_exc:
                top.error("sample cleanup failed after release -> %s", cleanup_exc, exc_info=True)
            finally:
                try:
                    sample.cleanup_transient_directory()
                except Exception as cleanup_exc:
                    top.error("sample scratch cleanup failed -> %s", cleanup_exc, exc_info=True)
            if self._sample_monitor:
                self._publish_sample_overlay("end")
            with self._hb_lock():
                self._current_sample_uuid = None
                self._current_task = None

    def _batch_module(self, task):
        # The fast path shares one pack for the first step. Other plans still
        # run through the regular layer executor with a single file pair.
        if (len(self._calculators) != 1 or self._nuisance_profiler or self._sample_monitor
                or self.worker_config.get("unit_execution_identity")):
            return None
        module = next(iter(self._calculators.values()))
        if not module.execution.get("batch_size") or module.spec.mode_parent:
            return None
        plan = task.get("execution_plan") or []
        if (plan and plan[0].get("type") == "calculator" and plan[0].get("name") == module.name
                and all(step.get("type") in ("opera", "likelihood") for step in plan[1:])):
            return module
        return None

    def _process_batch(self, module, attempts):
        """Keep each task independently bound, logged, scored, acknowledged and replayable."""
        self._evaluation_timer = EvaluationTimer()
        pending = []
        selected = []
        errors = {}
        for attempt in attempts:
            self._claimed_task = self._redis.bind_attempt(attempt)
            sample, config, top = self._prepare_task(attempt[0])
            pending.append((attempt, sample, config, top))
            try:
                sample.set_config(config)
                sample.start()
                self._get_executor().prepare_sample(sample)
                if module.should_run(sample.info):
                    selected.append(sample)
            except Exception as exc:
                errors[sample.uuid] = exc
        if selected:
            step = module.name
            managed = self._managed_calculators[step]
            try:
                pack, results = managed.run(module, step, selected[0], "", batch=selected)
            except Exception as exc:
                if getattr(self, "_management_unresolved", False):
                    raise
                errors.update((sample.uuid, exc) for sample in selected)
            else:
                for sample, result in zip(selected, results, strict=True):
                    if isinstance(result, Exception):
                        errors[sample.uuid] = result
                        continue
                    try:
                        self._merge_calculator_observables(sample, step, pack, result)
                    except Exception as exc:
                        errors[sample.uuid] = exc

        batch_time = self._evaluation_timer.finish(len(pending))
        for attempt, sample, config, top in pending:
            self._claimed_task = self._redis.bind_attempt(attempt)
            with self._hb_lock():
                self._current_sample_uuid = sample.uuid
                self._current_task = dict(attempt[0])
            self._inflight_submitted = self._inflight_acked = False
            self._evaluation_timer = EvaluationTimer()
            self._finish_task(sample, config, top, batch_time=batch_time, error=errors.get(sample.uuid))
            if not self._inflight_submitted or not self._inflight_acked:
                break

    def _main_loop(self) -> None:
        assert self._redis is not None
        pull_timeout = int(self.worker_config.get("pull_timeout", 5))
        wid = str(self.worker_id)
        while self._is_running:
            # Flip in-memory status before BLMOVE so the 5s heartbeat thread
            # cannot refresh status=idle after occupancy is visible in Redis.
            with self._hb_lock():
                self._last_status = "busy"
            task = self._redis.pull_task_to_inflight(wid, timeout=pull_timeout)
            if task is None:
                # Only ManagedQueue can authorize a moved task. A heartbeat
                # or an inflight list entry never authorizes execution.
                reason = self._redis._dispatch_wait_reason
                if reason == "stopped":
                    break
                self._heartbeat("idle")
                if self._redis._dispatch_epoch and self._is_running:
                    self._redis._wait_for_admission()
                elif reason == "paused":
                    time.sleep(0.1)
                continue
            uuid = str(task.get("uuid") or "")
            self._inflight_submitted = False
            self._inflight_acked = False
            self._claimed_task = task
            with self._hb_lock():
                self._current_task = dict(task)
                self._current_sample_uuid = uuid or None
                self._sample_started = time.monotonic()
                self._next_progress_log = self._sample_started + 300
            self._heartbeat("busy")
            module = self._batch_module(task)
            if module is None:
                self.process_task(task)
            else:
                attempts = self._redis.batch_attempts(task, module.execution["batch_size"])
                self._process_batch(module, attempts)
            self._claimed_task = None
            # ACK is part of the guarded terminal transaction. An unconfirmed
            # response must never be followed by a UUID-only acknowledgement.
            if not (uuid and self._inflight_submitted and self._inflight_acked):
                self._is_running = False
                self._heartbeat("idle")
                break
            self._heartbeat("idle")

    def run(self) -> None:
        if self._startup_reader is not None:
            self._startup_reader.close()
            self._startup_reader = None
        try:
            self._run_worker()
        except BaseException as exc:
            # Includes failures in logging/title setup before the Redis/runtime
            # cleanup boundary. After ready, the writer is already closed.
            self._report_startup(exc)
            raise
        finally:
            self.close_startup_report()

    def _run_worker(self) -> None:
        from jarvishep2.proc_title import set_process_title, worker_title

        # Prefer explicit worker_config.scan_name; fall back to sample_config.
        scan_name = str(self.worker_config.get("scan_name") or "").strip()
        if not scan_name:
            sample_config = self.worker_config.get("sample_config") or {}
            if isinstance(sample_config, dict):
                scan_name = str(sample_config.get("scan_name") or "").strip()
        set_process_title(worker_title(self.worker_id, scan_name=scan_name or None))
        # Always logs/<scan>/worker-NN.log under the project (never cwd jarvis_worker_PID).
        from jarvishep2.logging import component_log_path, scan_logs_dir

        logs_dir = str(self.worker_config.get("logs_dir") or "").strip()
        if not logs_dir:
            sample_config = self.worker_config.get("sample_config") or {}
            if not isinstance(sample_config, dict):
                sample_config = {}
            task_root = str(
                self.worker_config.get("task_root")
                or sample_config.get("task_root")
                or ""
            ).strip()
            task_result_dir = str(sample_config.get("task_result_dir") or "").strip()
            if not task_root and task_result_dir:
                trd = os.path.abspath(task_result_dir)
                parent = os.path.dirname(trd)
                if os.path.basename(parent) == "outputs":
                    task_root = os.path.dirname(parent)
                else:
                    task_root = parent
            if not task_root:
                task_root = os.getcwd()
            scan_for_logs = scan_name or "scan"
            logs_dir = scan_logs_dir(task_root, scan_for_logs)
        log_path = component_log_path(logs_dir, "worker", worker_id=self.worker_id)
        silence = bool(self.worker_config.get("log_silence", False))
        console_level = str(self.worker_config.get("console_level") or "WARNING")
        setup_jarvis_logging(
            role="worker",
            component="worker",
            worker_id=self.worker_id,
            console=not silence,
            console_level=console_level,
            silence=silence,
            use_queue=True,
            scan_logs_dir=logs_dir,
            log_path=log_path,
        )
        worker_log = get_jarvis_logger(
            "worker",
            worker_id=self.worker_id,
        )
        try:
            worker_log.info(
                "Worker process started pid=%s scan=%s log_path=%s",
                self.pid,
                scan_name or "?",
                log_path,
            )
        except Exception:
            pass
        signal.signal(signal.SIGTERM, self._handle_signal)
        signal.signal(signal.SIGINT, self._handle_signal)
        runtime_ready = False
        try:
            # Keep initialization inside the cleanup boundary: FileOperation
            # starts early in _init_runtime, and any later setup exception must
            # still shut it down. Redis connect used to sit *outside* this try
            # so connect failures left only "Worker process started" in the log.
            # Heartbeat thread starts before FileOperation/calculator bind so a
            # hung init is visible to the watchdog as status=starting.
            self._init_redis()
            self._heartbeat("starting")
            self._start_heartbeat_thread()
            self._init_runtime()
            self._heartbeat("idle")
            runtime_ready = True
            self._report_startup()
            self._main_loop()
        except Exception as exc:
            if not runtime_ready:
                self._report_startup(exc)
            try:
                worker_log.exception("Worker crashed -> %s", exc)
            except Exception:
                pass
            raise
        finally:
            self._shutdown_runtime(worker_log)
            self.close_startup_report()


__all__ = ["Worker"]
