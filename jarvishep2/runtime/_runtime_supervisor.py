#!/usr/bin/env python3
"""RuntimeSupervisor collaborator for Jarvis2Core (D25.3)."""

from __future__ import annotations

import os
import signal
import threading
import time
from collections.abc import Mapping
from typing import Any

from jarvishep2.archiver import ArchiverProcess, SimpleArchiver
from jarvishep2.command_parser import CommandParser, prepare_calculator_modules
from jarvishep2.calculator_modes import expand_calculator_modes, mode_info
from jarvishep2.io.sample_bucket import resume_bucket_start
from jarvishep2.management.team import WorkerStopTimeout
from jarvishep2.library import LibraryInstaller
from jarvishep2.runtime.factory import TaskFactory
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.redis_queue import CONTROL_LOCK_TTL_SEC, PROC_BOARD_TTL_SEC, RedisQueue
from jarvishep2.runtime_metadata import write_scan_metadata
from jarvishep2.sampling.telemetry import sampler_status_json
from jarvishep2.runtime_config import (
    WATCHDOG_DEFAULTS,
    get_archive_backpressure_config,
    get_archiver_config,
    get_delete_method,
    get_redis_config,
    get_runtime_block,
    get_sample_directory_config,
    get_watchdog_config,
    pack_buckets_enabled,
)
from jarvishep2.runtime.worker_config import build_command_parser, build_worker_config
from jarvishep2.Module.runtime_preparer import (
    prepare_install_controls,
    refresh_install_control_summaries,
)
from jarvishep2.database import prepare_hdf5_database_for_writer
from jarvishep2.Sampling.runtime_checkpoint import (
    prepare_resume,
    uses_checkpoint_resume_protocol,
)
from jarvishep2.sampling.sample_checkpoint import uses_mcmc_checkpoint

# 1s supervise tick; lock refresh stays TTL/3. Ping failures get this grace
# before interrupt; a dead managed redis-server interrupts immediately.
REDIS_UNREACH_GRACE_SEC = 15.0
INTERRUPT_WORKER_GRACE_SEC = 5.0
_SUPERVISE_TICK_SEC = 1.0
_ARCHIVER_STALE_WARN_INTERVAL_SEC = 30.0
_FUSE_SCAN_MODES = frozenset({"running", "degraded", "paused", "stopping"})
_FUSE_BOARD_FIELDS = frozenset(
    {
        "pause_reason",
        "workers_alive",
        "workers_respawned",
        "death_window_respawns",
        "death_rate_1m",
        "last_respawn_ts",
        "ts",
    }
)


class _RuntimeSupervisor:
    """Private Jarvis2Core collaborator (D25.3)."""

    def __init__(self, core: Any) -> None:
        self._core = core

    def bootstrap_distributed_runtime(self) -> None:
        """Bring up Redis, Workers, and Archiver for a distributed run."""
        core = self._core

        if not core.is_redis_runtime():
            raise RuntimeError("distributed runtime requires the internal Redis runtime")
        from jarvishep2.process_cleanup import ensure_scan_name_available

        scan_name = str(core.info.get("scan_name") or core.config.get("scan_name") or "scan")
        if core._plugin_preflight is None:
            core.init_logger()
        core.check_environment_requirements()
        from jarvishep2.unit_runtime import preflight_units
        preflight_units(core, resume=core._resume_policy == "resume",
                        check=bool(core.config.get("_check_modules_sample_layout")))
        if core._plugin_preflight is None:
            core.preflight_sampler_plugin()
        ensure_scan_name_available(scan_name, cleanup_stale=core._resume_policy == "resume")
        db_path = os.path.join(core._resolve_database_dir(), "samples.hdf5")
        boundary = (getattr(core, "_resume_checkpoint_payload", None) or {}).get("_archive_boundary")
        if isinstance(boundary, Mapping):
            from jarvishep2.runtime.checkpoint_store import verify_prefix
            verify_prefix(os.path.dirname(db_path), boundary)
        elif core._resume_policy == "resume":
            try:
                # Control must not open samples.hdf5 for append (write lock would
                # block Archiver). Only clear SWMR flags / reclaim stale Archivers.
                # Logs a single summary line internally when recovery runs.
                prepare_hdf5_database_for_writer(
                    db_path,
                    logger=core._logger,
                    scan_name=scan_name,
                    probe_append=False,
                )
            except Exception as exc:
                # Non-fatal at this early stage — Archiver will retry recover on open.
                core._logger.warning(
                    "Early HDF5 prepare failed (will retry at Archiver start): %s",
                    exc,
                )
        if core._resume_policy == "resume":
            core._load_persisted_database_state(os.path.dirname(db_path))
        # Preflight remains before command setup, Redis, Workers, and Archiver,
        # while init_logger above ensures all outcomes reach core.log.
        # A plug-in sampler is imported and prepared here, so its errors stop
        # the run before Redis, Workers or the Archiver start.
        # LibDeps is globally shared.  Resolve its V1 tokens with no registered
        # executable side effects, install/reuse it once, then register tools.
        root_path = core._environment_summary.get("ROOT path")
        library_parser = build_command_parser(
            core.config,
            root_path=str(root_path) if root_path else None,
            register_executables=False,
        )
        core.prepare_libraries(parser=library_parser)
        core.init_command_parser()
        if core.config.get("LibDeps") and getattr(core, "_checkpoint_task_id", None):
            from jarvishep2.runtime.checkpoint_store import bind_evaluation_files
            bind_evaluation_files(core)
        core.init_redis()
        core._claim_redis_control_lock()
        from jarvishep2.unit_runtime import publish_unit_manifest
        publish_unit_manifest(core)
        core._publish_runtime_metadata()
        if core._resume_policy != "resume":
            core._reset_redis_for_fresh_run()
        self._publish_core_proc_board()
        core.init_sampler_from_config()
        from jarvishep2.runtime.core import Jarvis2Core

        Jarvis2Core._bind_sampler_persistence(core)
        core._init_sample_buckets()
        core.init_factory()
        # Immediately before Archiver spawn: reclaim orphan Archivers only —
        # still no append-open in Control (probe_append=False).
        if core._resume_policy == "resume" and os.path.isfile(db_path):
            try:
                # Only re-runs work if the file is still dirty; one summary log max.
                prepare_hdf5_database_for_writer(
                    db_path,
                    logger=core._logger,
                    scan_name=scan_name,
                    probe_append=False,
                )
            except Exception as exc:
                core._logger.warning(
                    "Pre-Archiver HDF5 prepare failed (Archiver will retry): %s",
                    exc,
                )
        # Load historical rows before handing the live shard to the Archiver.
        if (core._resume_policy == "resume" or core.config.get("_check_modules_sample_layout")
                or not uses_checkpoint_resume_protocol(core.config)):
            core._load_persisted_database_state(os.path.dirname(db_path))
        core.init_archiver(db_path)
        archive = getattr(core.factory, "archive_manager", None) if isinstance(core.factory, TaskFactory) else None
        core.factory.wait_for_worker_startup()
        if archive is not None:
            archive.start(core)
            core._logger.info("Manager Team active (TaskFactory)")
        Jarvis2Core._bind_sampler_persistence(core)
        if core._resume_policy == "resume" and getattr(core.sampler, "uses_sample_checkpoint", False) is True:
            unfinished = getattr(core.sampler, "_unfinished", None)
            if unfinished is not None:
                core._logger.info(
                    "Restored sampler completions: completed=%d failed=%d unfinished=%d",
                    core.sampler._completed_count, core.sampler._failed_count,
                    len(unfinished),
                )
            elif hasattr(core.sampler, "_pool_call_index"):
                core._logger.info(
                    "Restored sampler checkpoint: cursor=%d",
                    int(getattr(core.sampler, "_pool_call_index", 0) or 0),
                )
            elif uses_mcmc_checkpoint(core.config):
                core._logger.info(
                    "Restored MCMC checkpoint: generation=%d pending=%d",
                    core.sampler._generation, len(core.sampler._pending_uuids),
                )
            else:
                core._logger.info(
                    "Restored sampler checkpoint: points=%d pending=%d",
                    len(getattr(core.sampler, "_points", ()) or ()),
                    len(getattr(core.sampler, "_pending_uuids", ()) or ()),
                )
        elif core._resume_policy == "resume":
            core._logger.info(
                "Resume DATABASE reconciliation found prefix=%d, "
                "completed=%d failed=%d, %d legacy UUID(s)",
                core._persisted_index_prefix,
                max(0, core._persisted_records_count - core._persisted_failed_count),
                core._persisted_failed_count,
                len(core._persisted_uuids),
            )
            # Nested / feedback engines: ensure runtime state was applied once Redis
            # and DATABASE facts exist (idempotent if set_sampler already imported).
            # Indexed samplers have already advanced from their safe checkpoint
            # to the durable prefix above; importing it again would rewind them.
            if not bool(getattr(core.sampler, "uses_indexed_resume", False)):
                core._import_sampler_checkpoint_state(core.sampler)
            ckpt = core.checkpoint_file()
            core._logger.info(
                "Resume checkpoint path → %s (payload=%s)",
                ckpt,
                "yes" if core._resume_checkpoint_payload is not None else "MISSING",
            )
        core.start_runtime_checkpoint()
        # The live sampler owns the restored state and replay queue now.
        # Keep the archive boundary and counts for Archiver restarts.
        payload = core._resume_checkpoint_payload
        if payload and "_archive_boundary" in payload:
            boundary = payload["_archive_boundary"]
            state = payload.get("sampler_state") or {}
            replay = len(payload.get("replay_feedback", ()))
            pending = len(state.get("unfinished", ())) + len(state.get("pending", ()))
            get_jarvis_logger("checkpoint").info(
                "Checkpoint restored -> version=%s archived=%d failed=%d replay_feedback=%d recompute=%d",
                boundary.get("version"), boundary["rows"], boundary["failed"], replay, pending - replay,
            )
            payload.pop("sampler_state", None)
            payload.pop("replay_feedback", None)
        core._export_workflow_flowchart()

    def init_redis(self, *, client: Any = None) -> RedisQueue:
        # EnvReqs.V2.redis (optional) overlays INTERNAL_REDIS_CONFIG defaults.
        core = self._core
        from jarvishep2.core import RedisQueue

        redis_config = get_redis_config(core.config)
        raw_runtime = core.config.get("Runtime")
        raw_redis = raw_runtime.get("redis") if isinstance(raw_runtime, Mapping) else None
        # Task cards always use a Jarvis-managed local broker.  Programmatic
        # callers (including the multiprocessing fakeredis integration suite)
        # may deliberately attach to an already-running broker instead.  This
        # internal Runtime marker is not a task-card YAML setting.
        use_managed_redis = not (
            isinstance(raw_redis, Mapping) and raw_redis.get("managed") is False
        )
        # Prefer a Jarvis-managed redis-server so `ps` shows Jarvis-Redis:<scan>.
        # A port collision is reassigned into the project's default YAML first.
        if client is None and use_managed_redis:
            core._ensure_managed_redis(redis_config)
            redis_config = get_redis_config(core.config)
        queue = RedisQueue(redis_config, client=client) if client is not None else RedisQueue(redis_config)
        try:
            queue.connect()
            if not queue.ping():
                raise RuntimeError("Redis did not answer PING")
        except Exception as exc:
            queue.close()
            raise RuntimeError(f"Redis connection failed: {exc}") from exc
        # Shutdown must never try to write metadata through an unready client.
        core.redis = queue
        return queue

    def _ensure_managed_redis(self, redis_config: Mapping[str, Any]) -> None:
        """Start redis-server as Jarvis-Redis:<scan> when the port is free."""
        core = self._core
        from jarvishep2.core import (
            ManagedRedisServer,
            find_available_redis_port,
            redis_port_open,
            update_default_redis_port,
        )
        from jarvishep2.queue.redis_server import RedisServerNotFoundError

        if core._managed_redis is not None and core._managed_redis.started_by_us:
            return
        redis_config = dict(redis_config)
        reassigned = False
        host = str(redis_config.get("host") or "127.0.0.1")
        requested_port = int(redis_config.get("port") or 6379)
        if redis_port_open(host, requested_port):
            defaults_path = core.config.get("environment_defaults_path")
            if not defaults_path or core.config.get("redis_port_task_override"):
                if core.config.get("redis_port_task_override"):
                    fix = (
                        "Remove EnvReqs.V2.redis.port from the task YAML so Jarvis can "
                        "pick a free port in the project's default environment YAML."
                    )
                else:
                    fix = (
                        "Stop that program (for example a Redis service you started "
                        "yourself), or use a task card that loads the project's default "
                        "environment (EnvReqs.Check_default_dependencies.default_yaml_path, "
                        "as in the cards made by `Jarvis project create`); Jarvis then "
                        "picks a free port."
                    )
                raise RuntimeError(
                    f"Redis port {host}:{requested_port} is already used by another "
                    f"program. Jarvis starts its own Redis for each scan. {fix}"
                )
            selected_port = find_available_redis_port(host, requested_port + 1)
            update_default_redis_port(str(defaults_path), selected_port)
            redis_config["port"] = selected_port
            core._set_runtime_redis_config(redis_config)
            reassigned = True
            core._logger.warning(
                "Redis port %s:%s is occupied; reassigned this project to %s and updated %s",
                host,
                requested_port,
                selected_port,
                defaults_path,
            )
        scan_name = str(
            core.info.get("scan_name") or core.config.get("scan_name") or "scan"
        ).strip()
        task_result_dir = str(
            core.info.get("task_result_dir")
            or core.config.get("task_result_dir")
            or os.getcwd()
        )
        work_dir = os.path.join(task_result_dir, ".redis")
        managed = ManagedRedisServer.from_redis_config(
            redis_config,
            scan_name=scan_name,
            work_dir=work_dir,
        )
        # Cleanup also owns a child that started but failed its readiness probe.
        core._managed_redis = managed
        try:
            started = managed.ensure(
                scan_name=scan_name,
                work_dir=work_dir,
                force_start=reassigned,
            )
        except RedisServerNotFoundError:
            raise
        except Exception as exc:
            raise RuntimeError(
                f"Redis startup failed at {host}:{redis_config.get('port') or requested_port} -> {exc}"
            ) from exc
        if started:
            core._logger.info(
                "started managed redis-server as %s on %s:%s",
                managed.title,
                managed.host,
                managed.port,
            )
        else:
            core._logger.info(
                "using existing Redis at %s:%s "
                "(process title is only set when Jarvis starts redis-server)",
                managed.host,
                managed.port,
            )

    def _set_runtime_redis_config(self, redis_config: Mapping[str, Any]) -> None:
        """Keep the loaded task in sync with an automatically reassigned port."""
        core = self._core

        normalized = dict(redis_config)
        envreqs = dict(core.config.get("EnvReqs") or {})
        v2 = dict(envreqs.get("V2") or {})
        v2["redis"] = normalized
        envreqs["V2"] = v2
        core.config["EnvReqs"] = envreqs
        runtime = dict(core.config.get("Runtime") or {})
        runtime.pop("redis", None)
        core.config["Runtime"] = runtime
        core.config["Runtime"] = get_runtime_block(core.config)
        core.runtime = core.config["Runtime"]

    def _control_lock_owner_id(self) -> str:
        core = self._core

        run_id = str(core.info.get("run_id") or "jarvis2-run")
        return f"{os.uname().nodename}:{os.getpid()}:{run_id}"

    def _calculator_module_names(self) -> list[str]:
        core = self._core

        modules = (core.config.get("Calculators") or {}).get("Modules") or []
        names: list[str] = []
        if isinstance(modules, list):
            for item in expand_calculator_modes(modules):
                if isinstance(item, Mapping):
                    info = mode_info(item)
                    name = info[0] if info is not None else str(item.get("name") or "").strip()
                    if name:
                        names.append(name)
        return list(dict.fromkeys(names))

    def _claim_redis_control_lock(self) -> None:
        """Refuse to start if another Jarvis still holds the Redis control lease."""
        core = self._core

        if core.redis is None:
            raise RuntimeError("init_redis() must run before claiming the control lock")
        owner = core._control_lock_owner_id()
        if core.redis.claim_control_lock(owner, ttl_sec=CONTROL_LOCK_TTL_SEC):
            core._control_lock_owner = owner
            core._start_control_lease_refresh()
            core._logger.info("claimed Redis control lock (%s)", owner)
            return
        current = core.redis.get_control_lock_owner()
        if core._resume_policy == "resume" and current:
            parts = str(current).split(":", 2)
            same_host = bool(parts and parts[0] == os.uname().nodename)
            stale_pid = False
            if same_host and len(parts) >= 2:
                try:
                    os.kill(int(parts[1]), 0)
                except ProcessLookupError:
                    stale_pid = True
                except (OSError, ValueError):
                    stale_pid = False
            if stale_pid:
                core.redis.release_control_lock(str(current))
                if core.redis.claim_control_lock(owner, ttl_sec=CONTROL_LOCK_TTL_SEC):
                    core._control_lock_owner = owner
                    core._start_control_lease_refresh()
                    core._logger.warning(
                        "took over stale Redis control lease from dead pid %s", parts[1]
                    )
                    return
        raise RuntimeError(
            "another Jarvis instance already holds the Redis control lock "
            f"({current!r}). Stop residual Jarvis/HEP2-Worker processes "
            "(do not leave runs suspended with ^Z), then retry. "
            "Emergency: redis-cli DEL hep:control:lock"
        )

    def _control_lease_loop(self, stop: threading.Event, owner: str) -> None:
        # PR-7 lease ticks may overlay LEASE fields on hep:proc:core but must
        # omit scan_mode and must not call _publish_core_proc_board.
        core = self._core

        refresh_interval = max(1.0, CONTROL_LOCK_TTL_SEC / 3.0)
        next_refresh = time.monotonic() + refresh_interval
        while not stop.wait(_SUPERVISE_TICK_SEC):
            now = time.monotonic()
            redis = core.redis
            if redis is None or core._shutdown_done:
                return
            if now >= next_refresh:
                try:
                    if not redis.refresh_control_lock(owner, ttl_sec=CONTROL_LOCK_TTL_SEC):
                        core._logger.error("lost Redis control lease; requesting shutdown")
                        core._interrupt_requested = True
                        return
                except Exception as exc:
                    core._logger.warning("control lease refresh failed -> %s", exc)
                next_refresh = now + refresh_interval
            # Keep renewing the control lease until the archive is sealed.
            if getattr(core, "_shutdown_in_progress", False) is True or core._interrupt_requested:
                continue
            # Local check only. Never extend a stalled manager's work permit
            # from the independent control lease.
            factory = getattr(core, "factory", None)
            health = getattr(type(factory), "check_management", None)
            if health is not None:
                try:
                    health(factory)
                except RuntimeError as exc:
                    core._logger.error("management failed, requesting shutdown: %s", exc)
                    core._interrupt_requested = True
                    return
            try:
                self._ensure_archiver_alive()
            except Exception as exc:
                core._logger.warning("archiver liveness check failed -> %s", exc)
            try:
                self._ensure_managed_redis_alive(now=now)
            except Exception as exc:
                core._logger.warning("managed redis liveness check failed -> %s", exc)

    def _start_control_lease_refresh(self) -> None:
        core = self._core

        owner = str(core._control_lock_owner or "")
        if not owner:
            return
        core._stop_control_lease_refresh()
        stop = threading.Event()
        thread = threading.Thread(
            target=core._control_lease_loop,
            args=(stop, owner),
            name="Jarvis-ControlLease",
            daemon=True,
        )
        core._control_lease_stop = stop
        core._control_lease_thread = thread
        thread.start()

    def _stop_control_lease_refresh(self) -> None:
        core = self._core

        if core._control_lease_stop is not None:
            core._control_lease_stop.set()
        if core._control_lease_thread is not None:
            core._control_lease_thread.join(timeout=2.0)
        core._control_lease_stop = None
        core._control_lease_thread = None

    def _ensure_archiver_alive(self) -> None:
        """Observe the writer. Only ArchiveManager can authorize a replacement."""
        core = self._core
        if (core._shutdown_done or core._interrupt_requested
                or getattr(core, "_shutdown_in_progress", False) is True):
            return
        factory = getattr(core, "factory", None)
        archive = getattr(factory, "archive_manager", None) if isinstance(factory, TaskFactory) else None
        if archive is not None:
            archive.notify()
        archiver = core.archiver
        if not isinstance(archiver, ArchiverProcess):
            return
        if archiver.is_alive():
            self._warn_if_archiver_board_stale()
        elif archive is None:
            core._logger.error("Archiver exited without a manager to verify delivery")
            core._interrupt_requested = True

    def _archiver_board_stale_limit_sec(self) -> float:
        poll = _SUPERVISE_TICK_SEC
        try:
            watchdog = get_watchdog_config(self._core.config)
            poll = float(watchdog.get("poll_interval_sec") or _SUPERVISE_TICK_SEC)
        except Exception:
            poll = _SUPERVISE_TICK_SEC
        return max(float(PROC_BOARD_TTL_SEC), 2.0 * max(0.1, poll))

    def _archiver_observed_age_sec(self) -> float:
        """Seconds since this Archiver pid was first seen by the supervise tick."""
        core = self._core
        pid = getattr(core.archiver, "pid", None)
        now = time.monotonic()
        state = getattr(core, "_archiver_observed", None)
        if not isinstance(state, tuple) or len(state) != 2 or state[0] != pid:
            core._archiver_observed = (pid, now)
            core._archiver_stale_warned_at = None
            return 0.0
        return max(0.0, now - float(state[1]))

    def _warn_if_archiver_board_stale(self) -> None:
        core = self._core
        redis = core.redis
        if redis is None:
            return
        process_age = self._archiver_observed_age_sec()
        try:
            board = redis.read_proc_board("archiver")
        except Exception:
            return
        limit = self._archiver_board_stale_limit_sec()
        raw_ts = board.get("ts") if board else None
        if raw_ts in (None, ""):
            # Expired or never published (HDF5 prepare runs before first publish).
            # Quiet only for the post-spawn race: process younger than the limit.
            if process_age <= limit:
                core._archiver_stale_warned_at = None
                return
            age = process_age
        else:
            try:
                age = time.time() - float(raw_ts)
            except (TypeError, ValueError):
                if process_age <= limit:
                    core._archiver_stale_warned_at = None
                    return
                age = process_age
            else:
                if age <= limit:
                    core._archiver_stale_warned_at = None
                    return
        now = time.monotonic()
        last = getattr(core, "_archiver_stale_warned_at", None)
        if last is not None and (now - float(last)) < _ARCHIVER_STALE_WARN_INTERVAL_SEC:
            return
        core._archiver_stale_warned_at = now
        core._logger.warning(
            "Archiver process is alive but board ts is stale "
            "(age=%.1fs, limit=%.1fs); not killing (packing may exceed 30s)",
            age,
            limit,
        )

    def _ensure_managed_redis_alive(self, *, now: float | None = None) -> None:
        """Detect a dead/unreachable broker. Never empty-restart redis-server."""
        core = self._core
        if core._shutdown_done or core._interrupt_requested:
            return
        redis = core.redis
        if redis is None:
            return
        now_mono = time.monotonic() if now is None else float(now)
        managed = getattr(core, "_managed_redis", None)
        started_by_us = bool(
            managed is not None and getattr(managed, "started_by_us", False)
        )
        process = getattr(managed, "process", None) if managed is not None else None
        redis_pid: Any = ""
        if started_by_us:
            if process is None:
                self._handle_managed_redis_death()
                return
            redis_pid = getattr(process, "pid", "") or ""
            try:
                poll = process.poll()
            except Exception:
                poll = 0
            if poll is not None:
                self._handle_managed_redis_death()
                return

        ping_ok = False
        try:
            ping_ok = bool(redis.ping())
        except Exception as exc:
            self._note_redis_unreachable(now_mono, exc)
            if core._interrupt_requested:
                return
        else:
            if ping_ok:
                core._redis_unreach_since = None
            else:
                self._note_redis_unreachable(now_mono, None)
                if core._interrupt_requested:
                    return

        try:
            self._publish_lease_proc_boards(
                redis_alive=1 if ping_ok else 0,
                redis_status="running" if ping_ok else "unreachable",
                redis_pid=redis_pid if started_by_us else "",
                started_by_us=started_by_us,
                last_pong_ts=time.time() if ping_ok else None,
            )
        except Exception as exc:
            core._logger.warning("proc board lease publish failed -> %s", exc)

    def _handle_managed_redis_death(self) -> None:
        core = self._core
        core._logger.error(
            "managed redis-server died; refusing empty restart; use --resume"
        )
        # Queues/inflight/stats live in redis-server; do not
        # ManagedRedisServer.ensure() an empty instance (that drops them).
        # Resume with --resume.
        self._interrupt_for_redis_loss(status="stopped")

    def _note_redis_unreachable(self, now: float, exc: BaseException | None) -> None:
        core = self._core
        since = getattr(core, "_redis_unreach_since", None)
        if since is None:
            core._redis_unreach_since = now
            since = now
        elapsed = max(0.0, float(now) - float(since))
        if elapsed < REDIS_UNREACH_GRACE_SEC:
            core._logger.warning(
                "redis control ping failed (unreachable for %.1fs, grace=%.1fs) -> %s",
                elapsed,
                REDIS_UNREACH_GRACE_SEC,
                exc,
            )
            return
        core._logger.error(
            "redis control unreachable for %.0fs; requesting shutdown",
            elapsed,
        )
        self._interrupt_for_redis_loss(status="unreachable")

    def _interrupt_for_redis_loss(self, *, status: str) -> None:
        core = self._core
        core._interrupt_requested = True
        redis = core.redis
        if redis is not None:
            try:
                drop = getattr(redis, "drop_monitor_keys", None)
                if callable(drop):
                    drop()
            except Exception:
                pass
            try:
                lock = getattr(core, "_proc_board_lock", None)
                if lock is None:
                    redis.publish_proc_board("core", scan_mode="stopping")
                    redis.publish_proc_board("redis", role="redis", status=status)
                else:
                    with lock:
                        redis.publish_proc_board("core", scan_mode="stopping")
                        redis.publish_proc_board("redis", role="redis", status=status)
            except Exception:
                pass
            try:
                redis.close()
            except Exception:
                pass
        factory = getattr(core, "factory", None)
        request = getattr(factory, "request_worker_shutdown", None) if factory is not None else None
        if callable(request):
            try:
                request()
            except Exception:
                pass

    def _publish_lease_proc_boards(
        self,
        *,
        redis_alive: int,
        redis_status: str | None = None,
        redis_pid: Any = "",
        started_by_us: bool = False,
        last_pong_ts: float | None = None,
    ) -> None:
        """LEASE overlay on hep:proc:core plus hep:proc:redis. Never scan_mode=."""
        core = self._core
        redis = core.redis
        if redis is None:
            return
        now = time.time()
        archiver = core.archiver
        archiver_alive = 0
        archiver_pid: Any = ""
        if isinstance(archiver, ArchiverProcess):
            if archiver.is_alive():
                archiver_alive = 1
                archiver_pid = getattr(archiver, "pid", "") or ""
        elif archiver is not None:
            archiver_alive = 1
            archiver_pid = os.getpid()
        managed = getattr(core, "_managed_redis", None)
        port: Any = ""
        title = ""
        if managed is not None:
            port = getattr(managed, "port", "") or ""
            title = str(getattr(managed, "title", "") or "")
        if port in (None, ""):
            port = (getattr(redis, "config", None) or {}).get("port", "")
        if not redis_status:
            redis_status = "running" if int(redis_alive) else "unreachable"
        pid_field: Any = redis_pid if started_by_us and redis_pid not in (None, "") else ""
        lease_fields: dict[str, Any] = {
            "lease_owner": str(getattr(core, "_control_lock_owner", None) or ""),
            "lease_ts": now,
            "archiver_pid": archiver_pid if archiver_pid not in (None, "") else "",
            "archiver_alive": int(archiver_alive),
            "redis_pid": pid_field if pid_field not in (None, "") else "",
            "redis_alive": int(redis_alive),
            "pid": os.getpid(),
            "ts": now,
        }
        sampler = getattr(core, "sampler", None)
        if sampler is not None:
            lease_fields["sampler_status"] = sampler_status_json(sampler)
        redis_fields: dict[str, Any] = {
            "role": "redis",
            "status": str(redis_status),
            "pid": pid_field if pid_field not in (None, "") else "",
            "port": port if port not in (None, "") else "",
            "title": title,
            "started_by_us": 1 if started_by_us else 0,
            "host": os.uname().nodename,
            "ts": now,
        }
        if last_pong_ts is not None:
            redis_fields["last_pong_ts"] = last_pong_ts
        lock = getattr(core, "_proc_board_lock", None)
        if lock is None:
            lock = threading.Lock()
            core._proc_board_lock = lock
        with lock:
            redis.publish_proc_board("core", **lease_fields)
            redis.publish_proc_board("redis", **redis_fields)

    def _reset_redis_for_fresh_run(self) -> None:
        """Drop ephemeral queues/stats/calc pools before Workers are spawned."""
        core = self._core

        if core.redis is None:
            return
        workers = int(core.runtime.get("workers", 0) or 0)
        result = core.redis.reset_run_ephemeral_keys(
            calculator_names=core._calculator_module_names(),
            worker_ids=max(workers, 32),
        )
        core.redis.clear_archived_uuids(str(core.info.get("scan_name") or "scan"))
        core._logger.info(
            "reset Redis run keys (deleted=%s sample_stats_reset=%s)",
            result.get("deleted_keys"),
            result.get("sample_stats_reset"),
        )

    def _release_redis_control_lock(self) -> None:
        core = self._core

        core._stop_control_lease_refresh()
        owner = getattr(core, "_control_lock_owner", None)
        if not owner or core.redis is None:
            return
        try:
            core.redis.release_control_lock(str(owner))
            core._logger.info("released Redis control lock (%s)", owner)
        except Exception as exc:
            core._logger.warning("failed to release Redis control lock -> %s", exc)
        core._control_lock_owner = None

    def _publish_core_proc_board(self) -> None:
        """One-shot MAIN partition of hep:proc:core. Do not reuse from lease ticks.

        MAIN owns run_id / started_at / workers_total and shutdown
        draining|stopping. ``scan_mode=running|degraded|paused`` is manager-owned
        via ``_set_scan_mode``. PR-7 lease publishes must omit ``scan_mode`` and
        must not call this method.
        """
        core = self._core
        if core.redis is None:
            return
        lock = getattr(core, "_proc_board_lock", None)
        if lock is None:
            lock = threading.Lock()
            core._proc_board_lock = lock
        now = time.time()
        fields: dict[str, Any] = {
            "role": "core",
            "pid": os.getpid(),
            "host": os.uname().nodename,
            "scan_name": str(
                core.info.get("scan_name") or core.config.get("scan_name") or ""
            ),
            "owner": str(getattr(core, "_control_lock_owner", None) or ""),
            "ts": now,
            "started_at": now,
        }
        run_id = core.info.get("run_id")
        if run_id:
            fields["run_id"] = str(run_id)
        workers = None
        runtime = getattr(core, "runtime", None)
        if isinstance(runtime, Mapping):
            workers = runtime.get("workers")
        if workers is not None:
            try:
                fields["workers_total"] = int(workers)
            except (TypeError, ValueError):
                pass
        sampler = getattr(core, "sampler", None)
        if sampler is not None:
            fields["sampler_status"] = sampler_status_json(sampler)
        with lock:
            core.redis.publish_proc_board("core", **fields)

    def _set_scan_mode(self, scan_mode: str, **fields: Any) -> None:
        """Overlay manager status fields on hep:proc:core. Never rewrite MAIN."""
        core = self._core
        if core.redis is None:
            return
        mode = str(scan_mode or "").strip().lower()
        if mode not in _FUSE_SCAN_MODES:
            raise ValueError(f"invalid fuse scan_mode {scan_mode!r}")
        lock = getattr(core, "_proc_board_lock", None)
        if lock is None:
            lock = threading.Lock()
            core._proc_board_lock = lock
        stale_sec = float(WATCHDOG_DEFAULTS["stale_sec"])
        try:
            stale_sec = float(get_watchdog_config(core.config)["stale_sec"])
        except Exception:
            pass
        ttl = max(int(PROC_BOARD_TTL_SEC), int(2 * stale_sec))
        payload: dict[str, Any] = {"scan_mode": mode, "ts": time.time()}
        for key, value in fields.items():
            if key not in _FUSE_BOARD_FIELDS or value is None:
                continue
            payload[key] = value
        if mode == "stopping":
            try:
                drop = getattr(core.redis, "drop_monitor_keys", None)
                if callable(drop):
                    drop()
            except Exception:
                pass
        with lock:
            core.redis.publish_proc_board("core", ttl_sec=ttl, **payload)

    def _publish_runtime_metadata(self) -> None:
        core = self._core

        if core.redis is None:
            return
        redis_config = core.redis.connection_config()
        preflight = getattr(core, "_plugin_preflight", None)
        plugin = preflight.runtime_metadata() if preflight is not None else None
        path = write_scan_metadata(
            config=core.config, info=core.info, redis=redis_config, plugin=plugin,
        )
        core.redis.set_runtime_metadata_path(path)
        core.info["runtime_metadata_path"] = path

    def init_command_parser(self) -> CommandParser:
        """Run Phase-1 static command resolution for the loaded task config."""
        core = self._core

        root_path = core._environment_summary.get("ROOT path")
        core.command_parser = build_command_parser(
            core.config,
            root_path=str(root_path) if root_path else None,
        )
        return core.command_parser

    def prepare_libraries(self, *, parser: CommandParser | None = None) -> dict[str, dict[str, Any]]:
        """Install or reuse LibDeps before Redis, Workers, or an Archiver start."""
        core = self._core

        root_path = core._environment_summary.get("ROOT path")
        library_parser = parser or build_command_parser(
            core.config,
            root_path=str(root_path) if root_path else None,
            register_executables=False,
        )
        result = LibraryInstaller(
            core.config,
            parser=library_parser,
            logger=core._logger,
            skip_installation=core._skip_library_installation,
        ).prepare()
        if result:
            core.info["library_installations"] = result
        return result

    def _apply_command_parser_to_worker_config(self, worker_config: dict[str, Any]) -> dict[str, Any]:
        core = self._core

        if core.command_parser is None:
            core.init_command_parser()
        assert core.command_parser is not None
        merged = dict(worker_config)
        calculator_modules = merged.get("calculator_modules")
        if calculator_modules:
            merged["calculator_modules"] = prepare_calculator_modules(
                calculator_modules,
                core.command_parser,
            )
        merged["command_parser"] = core.command_parser.to_picklable()
        return merged

    def build_worker_config(self, **overrides: Any) -> dict[str, Any]:
        """Build a picklable Worker blueprint with Phase-1 command resolution applied."""
        core = self._core

        task_result_dir = str(
            overrides.pop("task_result_dir", None)
            or core.info.get("task_result_dir")
            or core.config.get("task_result_dir")
            or os.getcwd()
        )
        # Propagate CLI console policy to every Worker process.
        overrides.setdefault("log_silence", bool(getattr(core, "_log_silence", False)))
        console_level = str(getattr(core, "_console_level", "WARNING")).strip().upper()
        overrides.setdefault("console_level", console_level)
        sample_config = dict(overrides.get("sample_config") or {})
        sample_config.setdefault(
            "sample_console_level",
            "DEBUG" if console_level == "DEBUG" else "ERROR",
        )
        sample_config.setdefault(
            "sample_log_silence",
            bool(getattr(core, "_log_silence", False)),
        )
        overrides["sample_config"] = sample_config
        # Prefer control-resolved scan logs dir so Workers never land in cwd/logs/jarvis_worker_*.
        if core.info.get("logs_dir"):
            overrides.setdefault("logs_dir", str(core.info["logs_dir"]))
        if core.info.get("scan_name"):
            overrides.setdefault("scan_name", str(core.info["scan_name"]))
        if core.info.get("task_root"):
            overrides.setdefault("task_root", str(core.info["task_root"]))
        if core._control_lock_owner:
            overrides.setdefault("control_lock_owner", str(core._control_lock_owner))
        extra = dict(overrides or {})
        if core.config.get("_unit_execution"):
            descriptor = core.config["_unit_execution"]
            extra["unit_execution_identity"] = descriptor["execution_identity"]
            extra["unit_declarations"] = descriptor["identity_payload"]["declarations"]
        # Stamp active sampler into feedback_return resolution (D13.8).
        if "sampler" not in extra and core.sampler is not None:
            extra["sampler"] = core.sampler
        # Prefer Jarvis check SAMPLE/test (or any resolved sample_root) over SAMPLE/.
        sample_dirs = extra.pop("sample_dirs", None)
        if sample_dirs is None:
            sample_dirs = core._resolve_sample_root()
        return build_worker_config(
            core.config,
            task_result_dir=task_result_dir,
            parser=core.command_parser,
            calculator_modules=extra.pop("calculator_modules", None),
            likelihood_expressions=extra.pop("likelihood_expressions", None),
            opera_modules=extra.pop("opera_modules", None),
            sample_dirs=sample_dirs,
            extra=extra or None,
        )

    def init_factory(self, worker_config: Mapping[str, Any] | None = None) -> TaskFactory | None:
        core = self._core

        if not core.is_redis_runtime():
            core._logger.info("Runtime.mode != redis; skipping TaskFactory bring-up")
            return None

        redis_config = get_redis_config(core.config)
        # Explicit instance ownership (D9.4) — not the deprecated singleton shell.
        if core.factory is None:
            core.factory = TaskFactory(redis_config)
        elif redis_config and not core.factory.redis_config:
            core.factory.redis_config.update(redis_config)
        if core.redis is not None:
            core.factory.redis = core.redis
        else:
            core.factory.init_redis()
        core.factory._core = core
        # Control-only hook for adaptive waits and replacement Worker failures.
        core.factory.redis._worker_startup_check = core.factory.raise_if_startup_failed
        core.factory._set_scan_mode = core._set_scan_mode

        workers = int(core.runtime.get("workers", 1) or 1)
        if workers <= 0:
            workers = 1

        if worker_config is None:
            if core.command_parser is None:
                core.init_command_parser()
            merged_config = core.build_worker_config()
        else:
            merged_config = dict(worker_config)
            if "command_parser" not in merged_config:
                merged_config = core._apply_command_parser_to_worker_config(merged_config)
        from jarvishep2.sampling.sample_checkpoint import uses_completion_feedback

        if uses_completion_feedback(core.config):
            merged_config.update(publish_feedback=True, completion_feedback=True)
        else:
            from jarvishep2.feedback_return import LIKELIHOOD_FEEDBACK_VERSION, uses_log_density
            from jarvishep2.cardload.task_config import sampling_method

            if uses_log_density(sampling_method(core.config)):
                merged_config[LIKELIHOOD_FEEDBACK_VERSION] = 1
                merged_config["publish_feedback"] = True
        if core._control_lock_owner:
            merged_config.setdefault("control_lock_owner", str(core._control_lock_owner))
        # Direct Python callers may supply the public parent/mode shape as a
        # prebuilt worker config.  Normalize here as well as in the standard
        # config builder so Redis and the Worker always agree on dotted names.
        merged_config["calculator_modules"] = expand_calculator_modes(
            merged_config.get("calculator_modules") or []
        )
        boundary = (getattr(core, "_resume_checkpoint_payload", None) or {}).get("_archive_boundary")
        if isinstance(boundary, Mapping):
            from jarvishep2.runtime.checkpoint_store import logical_scan_id, retire_orphan_board
            merged_config["_checkpoint_scan_id"] = logical_scan_id(boundary)
            if not merged_config["calculator_modules"]:
                retire_orphan_board(core.redis, core._control_lock_owner, boundary)
        if merged_config["calculator_modules"]:
            merged_config["_calculator_fence"] = os.path.join(
                core._resolve_database_dir(), ".calculator-writers"
            )
        reserve = getattr(type(core.factory), "reserve_calculators", None)
        if reserve is not None:
            reserve(core.factory, merged_config)
        try:
            # Calculator install control is single-writer: bump epochs and write
            # jarvis_install.json in this control process before Workers spawn.
            merged_config["calculator_modules"] = prepare_install_controls(
                merged_config.get("calculator_modules") or [],
                logger=core._logger,
            )
            core._install_control_modules = merged_config.get("calculator_modules") or []
            if core._resume_policy == "resume":
                if isinstance(boundary, Mapping):
                    from jarvishep2.runtime.checkpoint_store import isolate_current_tail
                    isolate_current_tail(core, boundary)
                prepare_resume(
                    core.redis,
                    worker_config={},
                    persisted_count=core._persisted_records_count,
                    persisted_failed=core._persisted_failed_count,
                )
            if core._control_lock_owner and isinstance(core.redis, RedisQueue):
                core.redis.init_archive_budget(core._control_lock_owner)
            policy = get_archive_backpressure_config(core.config)
            if policy["enabled"]:
                merged_config["_archive_admission_epoch"] = core.factory.prepare_archive_admission(
                    workers, policy
                )
            core.factory.start_workers(workers, **merged_config)
        except BaseException:
            # Preflight only writes synchronous install metadata. External
            # commands cannot run until the manager publishes its board.
            cancel = getattr(type(core.factory), "cancel_reservation", None)
            if cancel is not None:
                cancel(core.factory)
            raise
        core.factory.start_monitor()
        watchdog = get_watchdog_config(core.config)
        core.factory.start_watchdog(**watchdog)
        core._logger.info("TaskFactory started with %d worker(s)", workers)
        return core.factory

    def init_archiver(self, db_path: str | None = None) -> SimpleArchiver | ArchiverProcess:
        core = self._core

        if core.redis is None:
            raise RuntimeError("init_redis() must run before init_archiver()")
        database_dir = core._resolve_database_dir()
        sample_root = core._resolve_sample_root()
        os.makedirs(database_dir, exist_ok=True)
        if get_runtime_block(core.config)["store_samples"]:
            os.makedirs(sample_root, exist_ok=True)
        resolved_db_path = db_path or os.path.join(database_dir, "samples.hdf5")
        archiver_config = dict(get_archiver_config(core.config))
        archiver_config["pack_buckets"] = pack_buckets_enabled(core.config)
        archiver_config["compress_level"] = get_sample_directory_config(core.config)["compress_level"]
        archiver_config["archive_backpressure"] = get_archive_backpressure_config(core.config)["enabled"]
        if bool(core.config.get("_check_modules_sample_layout")):
            # Belt-and-suspenders: never tar SAMPLE/test during check smoke.
            archiver_config["pack_buckets"] = False
        from jarvishep2.sampling.archive_receipts import needs_archive_receipts

        if (getattr(core, "_plugin_preflight", None) is not None
                or not needs_archive_receipts(getattr(core, "sampler", None))):
            archiver_config["publish_uuid_receipts"] = False
        # Same CLI console policy as Workers.
        archiver_config.setdefault("log_silence", bool(getattr(core, "_log_silence", False)))
        archiver_config.setdefault("console_level", str(getattr(core, "_console_level", "WARNING")))
        if core._control_lock_owner:
            archiver_config["control_lock_owner"] = str(core._control_lock_owner)
            archiver_config["_archive_budget"] = isinstance(core.redis, RedisQueue)
        factory = getattr(core, "factory", None)
        archive = getattr(factory, "archive_manager", None) if isinstance(factory, TaskFactory) else None
        if archive is not None:
            if not archive.token and core._resume_policy == "resume":
                archive.initial_results = core._persisted_records_count
            payload = core._resume_checkpoint_payload or {}
            # Verified built-in histories must enforce uniqueness across runs.
            allow_replay = (core._resume_policy == "resume"
                            and "_archive_boundary" not in payload)
            archive.configure(archiver_config, resolved_db_path, resume=allow_replay,
                              check=bool(core.config.get("_check_modules_sample_layout")))
        elif archiver_config.get("_archive_budget"):
            from jarvishep2.io.bucket_journal import configure
            configure(core.redis, archiver_config, resolved_db_path)
        delete_method = get_delete_method(core.config)
        redis_config = get_redis_config(core.config)
        if core.redis is not None:
            # Prefer the live connection if init_redis already bound a client.
            try:
                redis_config = dict(core.redis.connection_config())
            except Exception:
                pass

        from jarvishep2.logging import component_log_path

        scan_name = str(core.info.get("scan_name") or "").strip() or None
        logs_dir = str(core.info.get("logs_dir") or "").strip() or None
        if str(archiver_config.get("mode", "process")).strip().lower() == "process":
            archiver_log = component_log_path(logs_dir, "archiver") if logs_dir else None
            core.archiver = ArchiverProcess(
                redis_config,
                db_path=resolved_db_path,
                sample_root=sample_root,
                delete_method=delete_method,
                archiver_config=archiver_config,
                scan_name=scan_name,
                log_dir=logs_dir,
                log_path=archiver_log,
            )
            core.archiver.start()
            core._logger.info(
                "Archiver process started (own logger → %s)",
                archiver_log or "logs/<scan>/archiver.log",
            )
        else:
            # Thread mode: same process as control; Archiver logger → archiver.log.
            core.archiver = SimpleArchiver(
                core.redis,
                resolved_db_path,
                sample_root=sample_root,
                delete_method=delete_method,
                archiver_config=archiver_config,
                scan_name=scan_name,
                logger=get_jarvis_logger("archiver"),
            )
            core.archiver.start()
            core._logger.info("Archiver thread started (Jarvis-HEP.Archiver)")
        if archive is not None and archive.thread is None:
            if factory.ready:
                archive.start(core)
            else:
                archive.attach(core)
        return core.archiver

    def _archiver_records_written(self) -> int:
        core = self._core

        archiver = core.archiver
        if archiver is None:
            return 0
        factory = getattr(core, "factory", None)
        archive = getattr(factory, "archive_manager", None) if isinstance(factory, TaskFactory) else None
        if archive is not None and archive.restarts:
            from jarvishep2.management.general import BOARD
            return int(core.redis._ctrl().hget(BOARD, "archive_rows") or 0)
        counter = getattr(archiver, "records_written", 0)
        if hasattr(counter, "value"):
            return int(counter.value)
        return int(counter)

    def _init_sample_buckets(self) -> None:
        """Register Redis SAMPLE bucket meta (numbering + active/completed state)."""
        core = self._core

        if core.redis is None:
            return
        sample_dir = get_sample_directory_config(core.config)
        sample_root = core._resolve_sample_root()
        if get_runtime_block(core.config)["store_samples"]:
            os.makedirs(sample_root, exist_ok=True)
        enabled = bool(sample_dir.get("enabled", True))
        start_bucket = int(sample_dir.get("start_bucket", 1))
        if enabled and core._resume_policy == "resume":
            start_bucket = resume_bucket_start(sample_root, start_bucket=start_bucket)
        meta = core.redis.init_sample_buckets(
            sample_root=sample_root,
            limit=int(sample_dir.get("limit", 200)),
            width=int(sample_dir.get("width", 6)),
            start_bucket=start_bucket,
            pack=pack_buckets_enabled(core.config),
            enabled=enabled,
            observe=get_archive_backpressure_config(core.config)["enabled"],
        )
        core.info["sample_root"] = sample_root
        core.info["sample_directory"] = dict(sample_dir)
        core._logger.info(
            "SAMPLE ready -> root=%s enabled=%s limit=%s width=%s pack=%s start_bucket=%s",
            sample_root,
            enabled,
            meta.get("limit"),
            meta.get("width"),
            bool(int(meta.get("pack", 0))),
            start_bucket,
        )

    def _install_control_signal_handlers(self) -> None:
        """SIGINT/SIGTERM → clean shutdown; refuse Ctrl+Z suspend."""
        core = self._core

        if core._signal_handlers_installed:
            return

        def _stop_handler(signum: int, _frame: Any) -> None:
            if signum == signal.SIGINT and (core._shutdown_in_progress or core._user_interrupt):
                # Never acquire an Event lock in a signal handler or interrupt
                # the result flush. The normal join loop cancels only packing.
                if isinstance(core.archiver, (SimpleArchiver, ArchiverProcess)):
                    core.archiver.skip_final_packing.value = True
                return
            if not core._interrupt_requested:
                core._user_interrupt = True
            core._interrupt_requested = True
            # Unwind the main thread so run()'s finally → shutdown() always runs.
            raise KeyboardInterrupt

        def _refuse_suspend(signum: int, _frame: Any) -> None:
            try:
                core._logger.warning(
                    "Ctrl+Z / SIGTSTP ignored — process suspend leaves Workers and "
                    "Redis half-alive. Use Ctrl+C to stop the scan cleanly."
                )
            except Exception:
                pass

        for sig in (signal.SIGINT, signal.SIGTERM):
            try:
                core._previous_signal_handlers[sig] = signal.getsignal(sig)
                signal.signal(sig, _stop_handler)
            except (ValueError, OSError):
                # Not in main thread or signal unsupported.
                pass
        if hasattr(signal, "SIGTSTP"):
            try:
                core._previous_signal_handlers[signal.SIGTSTP] = signal.getsignal(
                    signal.SIGTSTP
                )
                signal.signal(signal.SIGTSTP, _refuse_suspend)
            except (ValueError, OSError):
                pass
        core._signal_handlers_installed = True

    def _restore_control_signal_handlers(self) -> None:
        core = self._core

        if not core._signal_handlers_installed:
            return
        for sig, previous in list(core._previous_signal_handlers.items()):
            try:
                signal.signal(sig, previous)
            except (ValueError, OSError):
                pass
        core._previous_signal_handlers.clear()
        core._signal_handlers_installed = False

    def _stop_managed_redis(self) -> None:
        core = self._core

        managed = core._managed_redis
        if managed is None:
            return
        core._managed_redis = None
        try:
            if managed.started_by_us:
                try:
                    core._logger.info(
                        "stopping managed redis-server (%s)",
                        managed.title or "Jarvis-Redis",
                    )
                except Exception:
                    pass
            managed.stop()
        except Exception as exc:
            try:
                core._logger.warning("managed redis stop failed -> %s", exc)
            except Exception:
                pass

    def _atexit_cleanup(self) -> None:
        """Best-effort stop of managed Redis if the process dies unexpectedly."""
        core = self._core

        writer = getattr(core, "checkpoint_process", None)
        if writer is not None:
            try:
                writer.finish(timeout=1.0)
            except Exception:
                pass
        if core._shutdown_done:
            return
        try:
            core._stop_managed_redis()
        except Exception:
            pass

    def shutdown(self, *, wait: bool = True, write_run_summary: bool = False) -> None:
        """Attempt every teardown step; trim only after a clean Archiver exit.

        Failures are raised after Workers, locks and managed Redis have had
        their cleanup attempts. Incomplete teardown remains retryable.
        """
        core = self._core
        if core._shutdown_done:
            core._stop_managed_redis()
            return
        if getattr(core, "_shutdown_in_progress", False) is True:
            return
        core._shutdown_in_progress = True
        errors: list[str] = []

        def failed(stage: str, exc: Exception) -> None:
            errors.append(f"{stage}: {exc}")
            core._logger.warning("%s failed -> %s", stage, exc)

        try:
            archive = getattr(core.factory, "archive_manager", None) if isinstance(core.factory, TaskFactory) else None
            if archive is not None:
                try:
                    archive.stop()
                except Exception as exc:
                    failed("archive supervision", exc)
            writer = getattr(core, "checkpoint_process", None)
            if writer is not None:
                # Checkpoint failures must never turn factory shutdown into a
                # failed scan. Stop the owned child before Redis is released.
                try:
                    if writer.finish():
                        core.checkpoint_process = None
                except Exception as exc:
                    core._logger.warning("Checkpoint process shutdown -> %s", exc)
            if core.sampler is not None and hasattr(core.sampler, "shutdown_checkpointing"):
                try:
                    core.sampler.shutdown_checkpointing()
                except Exception as exc:
                    failed("sampler checkpoint shutdown", exc)
            producers_stopped = False
            workers_aborted = False
            interrupted = getattr(core, "_user_interrupt", False) is True
            if wait and isinstance(core.factory, TaskFactory):
                try:
                    # The pool can already exist when archive startup fails.
                    if interrupted:
                        producers_stopped = core.factory.quiesce_workers(
                            interrupted=True, timeout=INTERRUPT_WORKER_GRACE_SEC,
                        ) is True
                    else:
                        producers_stopped = core.factory.quiesce_workers() is True
                except WorkerStopTimeout as exc:
                    # Stop Workers under the lease. Detached Calculator groups
                    # still own their directories until recovery proves exit.
                    groups = []
                    try:
                        core.factory.stop_all_workers(graceful=False)
                        workers_aborted = not any(w.is_alive() for w in core.factory.workers)
                        for worker in core.factory.workers:
                            if worker.is_alive():
                                continue
                            for name, pid in zip(worker.management_pools, list(worker._writer_pids)[1:]):
                                if pid:
                                    groups.append(f"{name} PGID {pid}" if pid > 0 else f"{name} PGID unknown")
                    except Exception as stop_exc:
                        failed("forced Worker stop", stop_exc)
                    detail = f" (last recorded: {', '.join(groups)})" if groups else ""
                    core._interrupt_warning = (
                        f"{exc}. External Calculators may still be running in the background{detail}. "
                        "Wait for them to exit before restarting or resuming this scan."
                    )
                    errors.append(core._interrupt_warning)
                    core._logger.warning("%s", core._interrupt_warning, extra={"screen": True})
                except Exception as exc:
                    failed("worker quiesce", exc)
            # An explicit stop can leave unclaimed tasks for checkpoint replay.
            # Only flush after all current writers have proved they are done.
            drain = (not core._interrupt_requested or interrupted) and (
                archive is None or producers_stopped
            )
            if drain:
                try:
                    core._finalize_sample_buckets()
                except Exception as exc:
                    failed("sample bucket finalization", exc)
            archiver_stopped = core.archiver is None
            archiver_clean = archiver_stopped and getattr(core, "_archiver_shutdown_failed", False) is not True
            if not archiver_clean and core.archiver is None:
                failed("archiver stop", RuntimeError("previous Archiver exit was unclean"))
            if core.archiver is not None:
                archiver = core.archiver
                try:
                    if isinstance(archiver, ArchiverProcess):
                        timeout = 30.0 if drain else 5.0
                        stopped = archiver.stop(
                            wait=wait, timeout=timeout, drain=drain,
                            producers_stopped=producers_stopped,
                            **({"interrupted": True} if interrupted else {}),
                        )
                        archiver_stopped = not archiver.is_alive()
                        if stopped is False or not archiver_stopped:
                            raise TimeoutError(f"Archiver did not stop within {timeout}s")
                        if archiver.exitcode not in (None, 0):
                            raise RuntimeError(f"Archiver exited with code {archiver.exitcode}")
                    else:
                        stopped = archiver.stop(
                            wait=wait, drain=drain,
                            **({"producers_stopped": True} if producers_stopped else {}),
                            **({"interrupted": True} if interrupted else {}),
                        )
                        archiver_stopped = (
                            not archiver.is_alive() if isinstance(archiver, SimpleArchiver)
                            else stopped is not False
                        )
                        if not archiver_stopped:
                            raise TimeoutError("Archiver thread is still running")
                    archiver_clean = True
                except Exception as exc:
                    failed("archiver stop", exc)
                    # A forced exit is cleanup, not evidence of a complete flush,
                    # even if terminate/kill succeeds.
                    if isinstance(archiver, ArchiverProcess):
                        core._archiver_shutdown_failed = True
                        try:
                            if archiver.is_alive():
                                archiver.terminate()
                                archiver.join(timeout=5.0)
                            if archiver.is_alive():
                                archiver.kill()
                                archiver.join(timeout=5.0)
                            archiver_stopped = not archiver.is_alive()
                        except Exception as stop_exc:
                            failed("archiver forced stop", stop_exc)
                try:
                    core._final_archived_records = core._archiver_records_written()
                except Exception:
                    core._final_archived_records = None
                if archiver_stopped:
                    core.archiver = None
            if archive is not None and archive.token and archiver_clean and producers_stopped and drain and not errors:
                try:
                    core._final_archived_records = archive.seal()
                    if interrupted:
                        core._final_sample_counters = core._live_sample_counters()
                except Exception as exc:
                    failed("archive seal", exc)
            if write_run_summary and core.factory is not None and (archive is None or archive.sealed):
                try:
                    core.write_run_summary()
                except Exception as exc:
                    failed("run_summary write", exc)
            if core.redis is not None:
                try:
                    core.redis.clear_runtime_metadata_path()
                except Exception as exc:
                    failed("runtime metadata clear", exc)
            finish_management = getattr(type(core.factory), "finish_management", None)
            if finish_management is not None and not workers_aborted:
                try:
                    if archiver_clean and producers_stopped and not errors and core.factory.manager:
                        core.factory.guard.verify()
                        refresh_install_control_summaries(getattr(core, "_install_control_modules", []))
                    finish_management(
                        core.factory,
                        clean=archiver_clean and producers_stopped and drain and not errors,
                        check_archiver_stopped=bool(
                            core.config.get("_check_modules_sample_layout")
                            and archiver_stopped and producers_stopped
                        ),
                    )
                except Exception as exc:
                    failed("managed shutdown", exc)
            # A completed scan can return before bootstrap on its next run.
            # Publish only after releasing Pack markers, still under the lease.
            if archive is not None and archive.sealed and not errors:
                try:
                    from jarvishep2.runtime.checkpoint_store import record_completion
                    record_completion(core, archive)
                except Exception as exc:
                    failed("checkpoint completion", exc)
            try:
                core._release_redis_control_lock()
            except Exception as exc:
                failed("Redis control lock release", exc)
            if core.factory is not None:
                try:
                    core.factory.shutdown(wait=wait, **({"workers_aborted": True} if workers_aborted else {}))
                    core.factory = None
                except Exception as exc:
                    failed("factory shutdown", exc)
            elif core.redis is not None:
                try:
                    core.redis.close()
                except Exception as exc:
                    failed("Redis connection close", exc)
            if core.factory is None:
                core.redis = None
            try:
                if finish_management is None:
                    refresh_install_control_summaries(getattr(core, "_install_control_modules", []))
            except Exception as exc:
                core._logger.debug("install-control summary refresh skipped -> %s", exc)
        finally:
            try:
                core._stop_managed_redis()
            finally:
                core._shutdown_in_progress = False
                core._shutdown_done = not errors
        if errors and not core._interrupt_requested:
            raise RuntimeError("Runtime shutdown failed: " + "; ".join(errors))
