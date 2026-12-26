#!/usr/bin/env python3
from __future__ import annotations

import asyncio
import concurrent.futures
import errno
import json
import os
import signal
import subprocess
import threading
import time
import traceback
from collections.abc import Callable
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping
from uuid import uuid4

from jarvishep2.log_kv import (
    format_command_header,
    format_command_summary,
    format_two_column_log,
)
from jarvishep2.sample_logger import SampleLogger


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).isoformat()


def _safe_json(obj: Any) -> Any:
    try:
        json.dumps(obj)
        return obj
    except Exception:
        return str(obj)


def _emit_log_line(logger_obj: Any | None, message: str, *, raw: bool = False) -> None:
    if logger_obj is None:
        return

    payload = str(message)
    target = logger_obj
    if raw:
        binder = getattr(logger_obj, "bind", None)
        if callable(binder):
            try:
                target = binder(raw=True)
            except Exception:
                target = logger_obj

    try:
        target.info(payload)
    except Exception:
        return


def _normalize_cmd_for_shell(raw: str | Iterable[str]) -> str:
    if isinstance(raw, str):
        return raw
    return " ".join(str(x) for x in raw)


def _normalize_cmd_for_exec(raw: str | Iterable[str]) -> list[str]:
    if isinstance(raw, str):
        return [raw]
    return [str(x) for x in raw]


def _confirmed_spawn_failure(exc, cwd, target):
    """Only trust a failure *inside* POSIX Popen, never a later transport error.

    CPython allocates pipes before creating a child. On other implementations
    or when traceback evidence is absent, leave the writer quarantined.
    """
    constructor = getattr(subprocess.Popen.__init__, "__code__", None)
    for frame, _ in traceback.walk_tb(exc.__traceback__):
        if frame.f_code is not constructor:
            continue
        child = frame.f_locals.get("self")
        if (getattr(child, "_child_created", None) is False
                and getattr(child, "pid", None) is None):
            return True
        # A chdir/exec error is reported after reaping the failed child.
        return (getattr(child, "returncode", None) is not None
                and isinstance(exc, OSError) and exc.filename is not None
                and exc.filename in (cwd, target)
                and exc.errno in (errno.ENOENT, errno.ENOTDIR, errno.EACCES,
                                  errno.ENOEXEC, errno.EPERM, errno.E2BIG))
    return False


def _best_effort_fd_count() -> int | None:
    # Linux
    for p in ("/proc/self/fd", "/dev/fd"):
        try:
            return len(os.listdir(p))
        except Exception:
            continue
    return None


def _best_effort_rss_mb() -> float | None:
    try:
        import resource

        rss = float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        # macOS reports bytes, Linux reports KB.
        if rss > 10_000_000:
            return rss / (1024.0 * 1024.0)
        return rss / 1024.0
    except Exception:
        return None


@dataclass
class SubprocessRuntimeConfig:
    max_concurrency: int = 8
    max_pending: int = 256
    queue_put_timeout_sec: float = 30.0
    per_task_timeout_sec: float | None = None
    terminate_grace_sec: float = 5.0
    chunk_size: int = 65536
    log_policy: str = "logger"  # logger | file | quiet | tee-limited
    progress_interval_sec: float = 5.0
    diagnostics_enabled: bool = False
    diagnostics_interval_sec: float = 10.0

    def __post_init__(self):
        self.max_concurrency = max(1, int(self.max_concurrency))
        self.max_pending = max(1, int(self.max_pending))
        self.queue_put_timeout_sec = max(0.1, float(self.queue_put_timeout_sec))
        if self.per_task_timeout_sec is not None:
            self.per_task_timeout_sec = max(0.1, float(self.per_task_timeout_sec))
        self.terminate_grace_sec = max(0.1, float(self.terminate_grace_sec))
        self.chunk_size = max(1024, int(self.chunk_size))
        self.progress_interval_sec = max(0.2, float(self.progress_interval_sec))
        self.diagnostics_interval_sec = max(0.2, float(self.diagnostics_interval_sec))
        mode = str(self.log_policy).strip().lower()
        if mode not in {"logger", "file", "quiet", "tee-limited"}:
            mode = "logger"
        self.log_policy = mode


@dataclass
class SubprocessJob:
    cmd: str | list[str]
    cwd: str | None = None
    env: Mapping[str, str] | None = None
    shell: bool = True
    timeout_sec: float | None = None
    log_dir: str | None = None
    log_policy: str | None = None
    task_id: str | None = None
    stream_logger: Any | None = None
    meta: Dict[str, Any] | None = None
    invocation: Any | None = None

    def __post_init__(self):
        if self.task_id is None:
            self.task_id = str(uuid4())


@dataclass
class SubprocessResult:
    task_id: str
    returncode: int
    started_at: str
    finished_at: str
    duration_sec: float
    timed_out: bool
    stdout_path: str | None
    stderr_path: str | None
    stdout_bytes: int
    stderr_bytes: int
    cmd_display: str
    cwd: str | None = None
    # Last decoded bytes of each stream (for failure diagnostics when logs are elsewhere).
    stdout_tail: str = ""
    stderr_tail: str = ""

    @property
    def ok(self) -> bool:
        return int(self.returncode) == 0 and not bool(self.timed_out)


class SubprocessExecutionError(RuntimeError):
    def __init__(self, message: str, result: SubprocessResult | None = None):
        super().__init__(message)
        self.result = result


class AsyncSubprocessScheduler:
    """Single-loop bounded scheduler for subprocess workloads.

    - Fixed worker count (== max_concurrency)
    - Bounded pending queue for producer backpressure
    - Streaming stdout/stderr draining to avoid pipe deadlocks
    """

    def __init__(
        self,
        config: SubprocessRuntimeConfig | None = None,
        logger=None,
        status_path: str | None = None,
        on_active_pids_changed: Callable[[list[int]], None] | None = None,
        writer_pids=None,
    ) -> None:
        self.config = config or SubprocessRuntimeConfig()
        self.logger = logger
        self.status_path = status_path
        self._on_active_pids_changed = on_active_pids_changed
        self._writer_pids = writer_pids
        self._launching = set()

        self._loop: asyncio.AbstractEventLoop | None = None
        self._thread: threading.Thread | None = None
        self._ready = threading.Event()
        self._stopped = threading.Event()
        self._shutdown_lock = threading.Lock()

        self._queue: asyncio.Queue | None = None
        self._semaphore: asyncio.Semaphore | None = None
        self._workers: list[asyncio.Task] = []
        self._diagnostics_task: asyncio.Task | None = None
        self._progress_task: asyncio.Task | None = None
        self._shutdown_started = False

        self._submitted = 0
        self._completed = 0
        self._failed = 0
        self._running = 0
        self._peak_running = 0
        self._timed_out = 0

        # PIDs of in-flight children. They run in their own sessions
        # (start_new_session=True). Heartbeats are diagnostic only. Recovery
        # uses the per-instance shared slots even before the first heartbeat.
        self._active_pids: set[int] = set()
        self._active_pids_lock = threading.Lock()
        self._pid_notify_lock = threading.Lock()
        self._pid_notify_timer: threading.Timer | None = None
        self._pid_notify_debounce_sec = 0.2

    def active_subprocess_pids(self) -> list[int]:
        """PIDs (== process-group ids) of children currently executing."""
        with self._active_pids_lock:
            return sorted(self._active_pids)

    def _register_active_pid(self, pid: int | None) -> None:
        if pid is None:
            return
        with self._active_pids_lock:
            self._active_pids.add(int(pid))
        self._schedule_active_pids_callback()

    def _unregister_active_pid(self, pid: int | None) -> None:
        if pid is None:
            return
        with self._active_pids_lock:
            self._active_pids.discard(int(pid))
        self._schedule_active_pids_callback()

    def _schedule_active_pids_callback(self) -> None:
        with self._pid_notify_lock:
            if self._on_active_pids_changed is None:
                return
            if self._pid_notify_timer is not None:
                return
            timer = threading.Timer(
                self._pid_notify_debounce_sec,
                self._fire_active_pids_callback,
            )
            timer.daemon = True
            self._pid_notify_timer = timer
            timer.start()

    def _fire_active_pids_callback(self) -> None:
        with self._pid_notify_lock:
            self._pid_notify_timer = None
            callback = self._on_active_pids_changed
        if callback is None:
            return
        try:
            callback(self.active_subprocess_pids())
        except Exception:
            return

    def disable_active_pids_callback(self) -> None:
        """Cancel a pending timer and drop the callback so unregister cannot republish."""
        with self._pid_notify_lock:
            timer = self._pid_notify_timer
            self._pid_notify_timer = None
            self._on_active_pids_changed = None
        if timer is not None:
            timer.cancel()

    def start(self) -> None:
        if self._thread and self._thread.is_alive():
            return
        self._thread = threading.Thread(
            target=self._thread_main,
            name="JarvisSubprocessScheduler",
            daemon=True,
        )
        self._thread.start()
        if not self._ready.wait(timeout=10.0):
            raise RuntimeError("AsyncSubprocessScheduler failed to start event loop thread.")

    def snapshot(self) -> Dict[str, Any]:
        pending = 0
        if self._queue is not None:
            try:
                pending = int(self._queue.qsize())
            except Exception:
                pending = 0
        return {
            "submitted": int(self._submitted),
            "completed": int(self._completed),
            "failed": int(self._failed),
            "running": int(self._running),
            "peak_running": int(self._peak_running),
            "timed_out": int(self._timed_out),
            "pending": int(pending),
            "fd_count": _best_effort_fd_count(),
            "rss_mb": _best_effort_rss_mb(),
        }

    def submit(self, job: SubprocessJob) -> concurrent.futures.Future:
        self.start()
        if self._loop is None or self._queue is None:
            raise RuntimeError("Subprocess scheduler not initialized.")
        if self._shutdown_started:
            raise RuntimeError("Subprocess scheduler is shutting down; reject new jobs.")

        out_future: concurrent.futures.Future = concurrent.futures.Future()
        entry = (job, out_future)

        async def _enqueue() -> None:
            assert self._queue is not None
            await asyncio.wait_for(self._queue.put(entry), timeout=self.config.queue_put_timeout_sec)

        put_future = asyncio.run_coroutine_threadsafe(_enqueue(), self._loop)
        try:
            put_future.result(timeout=self.config.queue_put_timeout_sec + 0.5)
        except concurrent.futures.TimeoutError as exc:
            put_future.cancel()
            out_future.set_exception(
                TimeoutError(
                    "Scheduler pending queue is full; put timed out. "
                    "Consider reducing producer speed or increasing max_pending."
                )
            )
            raise exc
        except TimeoutError as exc:
            put_future.cancel()
            out_future.set_exception(
                TimeoutError(
                    "Scheduler pending queue is full; put timed out. "
                    "Consider reducing producer speed or increasing max_pending."
                )
            )
            raise exc
        except Exception:
            if not out_future.done():
                out_future.set_exception(RuntimeError("Failed to enqueue subprocess job."))
            raise
        return out_future

    async def arun(self, job: SubprocessJob) -> SubprocessResult:
        fut = self.submit(job)
        return await asyncio.wrap_future(fut)

    def run(self, job: SubprocessJob, timeout: float | None = None) -> SubprocessResult:
        fut = self.submit(job)
        return fut.result(timeout=timeout)

    def shutdown(self, wait: bool = True, timeout: float = 30.0) -> None:
        self.disable_active_pids_callback()
        with self._shutdown_lock:
            if self._shutdown_started:
                if wait:
                    self._stopped.wait(timeout=max(0.1, timeout))
                return
            self._shutdown_started = True
        if self._loop is None:
            self._stopped.set()
            return

        close_future = asyncio.run_coroutine_threadsafe(self._async_shutdown(), self._loop)

        def _stop_loop(_fut):
            if self._loop is not None:
                self._loop.call_soon_threadsafe(self._loop.stop)

        close_future.add_done_callback(_stop_loop)
        if wait:
            close_future.result(timeout=max(0.1, timeout))
            self._stopped.wait(timeout=max(0.1, timeout))

    def _thread_main(self) -> None:
        self._loop = asyncio.new_event_loop()
        asyncio.set_event_loop(self._loop)
        self._queue = asyncio.Queue(maxsize=self.config.max_pending)
        self._semaphore = asyncio.Semaphore(self.config.max_concurrency)

        for ii in range(self.config.max_concurrency):
            self._workers.append(self._loop.create_task(self._worker(ii)))

        if self.config.diagnostics_enabled and self.status_path:
            self._diagnostics_task = self._loop.create_task(self._diagnostics_loop())
        self._progress_task = self._loop.create_task(self._progress_loop())

        self._ready.set()
        try:
            self._loop.run_forever()
        finally:
            pending = [t for t in asyncio.all_tasks(loop=self._loop) if not t.done()]
            for task in pending:
                task.cancel()
            if pending:
                self._loop.run_until_complete(asyncio.gather(*pending, return_exceptions=True))
            self._loop.close()
            self._stopped.set()

    async def _async_shutdown(self) -> None:
        if self._queue is None:
            return

        await self._queue.join()
        for _ in self._workers:
            await self._queue.put(None)
        if self._workers:
            await asyncio.gather(*self._workers, return_exceptions=True)
        self._workers = []

        if self._diagnostics_task is not None:
            self._diagnostics_task.cancel()
            await asyncio.gather(self._diagnostics_task, return_exceptions=True)
            self._diagnostics_task = None
        if self.config.diagnostics_enabled and self.status_path:
            self._write_status_snapshot(reason="shutdown-final")
        if self._progress_task is not None:
            self._progress_task.cancel()
            await asyncio.gather(self._progress_task, return_exceptions=True)
            self._progress_task = None

        loop = asyncio.get_running_loop()
        if loop.get_debug() and self.logger is not None:
            dangling = [
                t
                for t in asyncio.all_tasks(loop=loop)
                if t is not asyncio.current_task(loop=loop) and not t.done()
            ]
            if dangling:
                self.logger.warning(
                    f"AsyncSubprocessScheduler shutdown with {len(dangling)} dangling task(s)."
                )

    async def _worker(self, worker_id: int):
        assert self._queue is not None
        while True:
            item = await self._queue.get()
            if item is None:
                self._queue.task_done()
                return

            job, out_future = item
            if out_future.cancelled():
                self._queue.task_done()
                continue

            self._submitted += 1
            self._running += 1
            if self._running > self._peak_running:
                self._peak_running = self._running

            try:
                if self._semaphore is None:
                    result = await self._run_job(job)
                else:
                    async with self._semaphore:
                        result = await self._run_job(job)
                if not out_future.done():
                    out_future.set_result(result)
                self._completed += 1
                if result.timed_out:
                    self._timed_out += 1
            except Exception as exc:
                self._failed += 1
                if not out_future.done():
                    out_future.set_exception(exc)
            finally:
                self._running = max(0, self._running - 1)
                self._queue.task_done()

    async def _run_job(self, job: SubprocessJob) -> SubprocessResult:
        if job.invocation is not None:
            job.invocation.begin(job.task_id)
        stdout_fh = stderr_fh = None
        # Invocation.begin must precede even opening logs. Until the first
        # spawn call there is no possible child, so undo only this job.
        try:
            mode = (job.log_policy or self.config.log_policy or "logger").strip().lower()
            if mode not in {"logger", "file", "quiet", "tee-limited"}:
                mode = "logger"

            if job.shell:
                cmd_display = _normalize_cmd_for_shell(job.cmd)
            else:
                exec_cmd = _normalize_cmd_for_exec(job.cmd)
                if not exec_cmd:
                    raise SubprocessExecutionError("empty executable command")
                cmd_display = " ".join(exec_cmd)

            stdout_path = None
            stderr_path = None

            task_id = str(job.task_id or uuid4())
            run_meta = dict(job.meta or {})
            stream_logger = getattr(job, "stream_logger", None)

            if mode in {"file", "tee-limited"} and job.log_dir:
                task_dir = Path(job.log_dir).expanduser().resolve()
                task_dir.mkdir(parents=True, exist_ok=True)
                stdout_path = str(task_dir / "stdout.log")
                stderr_path = str(task_dir / "stderr.log")
                stdout_fh = open(stdout_path, "wb")
                stderr_fh = open(stderr_path, "wb")

            started_ts = time.monotonic()
            started_at = _utc_now_iso()
            timeout = job.timeout_sec
            if timeout is None:
                timeout = self.config.per_task_timeout_sec
            timed_out = False
            stdout_bytes = 0
            stderr_bytes = 0

            job_logger = self.logger
            if job_logger is not None:
                module_name = str(run_meta.get("module") or "Subprocess").strip() or "Subprocess"
                pack_id = run_meta.get("pack_id")
                if pack_id not in (None, "", "None"):
                    module_name = f"{module_name}-{pack_id}"
                binder = getattr(job_logger, "bind", None)
                if callable(binder):
                    try:
                        job_logger = binder(module=module_name)
                    except Exception:
                        job_logger = self.logger
            # Prefer the calculator sample logger when requested (header/stdout/summary).
            if bool(run_meta.get("command_log_to_stream")) and stream_logger is not None:
                command_logger = stream_logger
            elif job_logger is not None:
                command_logger = job_logger
            else:
                command_logger = stream_logger
            if (
                command_logger is not None
                and mode in {"logger", "tee-limited"}
                and not bool(run_meta.get("suppress_command_header"))
            ):
                stage = str(run_meta.get("stage") or "").strip()
                command_logger.info(format_command_header(cmd_display, job.cwd, stage=stage))

            env = None
            if isinstance(job.env, Mapping):
                env = dict(os.environ)
                env.update({str(k): str(v) for k, v in job.env.items()})

            slot = None
            gate = None
            if self._writer_pids is not None and job.invocation is not None:
                # ManagedCalculator serializes commands within a physical pool.
                # A stable slot identifies that pool after Worker death, even
                # when independent Workflow branches run concurrently.
                slot = job.invocation.slot
                if slot is None:
                    slot = next((i for i in range(1, len(self._writer_pids))
                                 if self._writer_pids[i] == 0 and i not in self._launching), None)
                if (slot is None or not 0 < slot < len(self._writer_pids)
                        or self._writer_pids[slot] or slot in self._launching):
                    raise SubprocessExecutionError("no free Calculator writer slot")
                if job.invocation.slot and job.shell and hasattr(self._writer_pids, "births"):
                    gate = os.pipe()
                    self._launching.add(slot)
                else:
                    # A raw launch has no barrier. Missing PID is not proof of exit.
                    self._writer_pids[slot] = -1
        except Exception:
            for stream in (stdout_fh, stderr_fh):
                if stream is not None:
                    stream.close()
            if job.invocation is not None:
                job.invocation.not_started(job.task_id)
            raise

        try:
            if job.shell:
                command = cmd_display
                options = {}
                if gate:
                    # Only the read end survives exec. Worker death before GO
                    # yields EOF without touching the user's command or stdin.
                    command = (f"IFS= read -r _jarvis_go </dev/fd/{gate[0]} || exit 125\n"
                               '[ "$_jarvis_go" = GO ] || exit 125\nunset _jarvis_go\n'
                               + cmd_display)
                    options["pass_fds"] = (gate[0],)
                process = await asyncio.create_subprocess_shell(
                    command,
                    **options,
                    cwd=job.cwd,
                    env=env,
                    stdout=asyncio.subprocess.PIPE,
                    stderr=asyncio.subprocess.PIPE,
                    start_new_session=True,
                )
            else:
                process = await asyncio.create_subprocess_exec(
                    *exec_cmd,
                    cwd=job.cwd,
                    env=env,
                    stdout=asyncio.subprocess.PIPE,
                    stderr=asyncio.subprocess.PIPE,
                    start_new_session=True,
                )
            if gate:
                import psutil
                try:
                    self._writer_pids.births[slot] = psutil.Process(process.pid).create_time()
                except psutil.Error as exc:
                    raise OSError("cannot verify Calculator process identity") from exc
                self._writer_pids[slot] = process.pid
                os.write(gate[1], b"GO\n")
            elif slot is not None:
                self._writer_pids[slot] = process.pid
        except (OSError, ValueError) as exc:
            for stream in (stdout_fh, stderr_fh):
                if stream is not None:
                    stream.close()
            target = "/bin/sh" if job.shell else exec_cmd[0]
            if job.invocation is not None and (gate or _confirmed_spawn_failure(exc, job.cwd, target)):
                job.invocation.not_started(job.task_id)
                if slot is not None:
                    self._writer_pids[slot] = 0
            fd_hint = (
                "Likely file-descriptor pressure. Check 'ulimit -n' and lower max_concurrency."
                if getattr(exc, "errno", None) in {errno.ENFILE, errno.EMFILE}
                else ""
            )
            raise SubprocessExecutionError(
                f"Failed to spawn subprocess: {exc}. {fd_hint}".strip()
            ) from exc
        finally:
            if gate:
                self._launching.discard(slot)
                os.close(gate[1])
                os.close(gate[0])

        def _emit_command_raw(text: str) -> None:
            if command_logger is not None:
                _emit_log_line(command_logger, text, raw=True)
            if (
                stream_logger is not None
                and stream_logger is not command_logger
                and not bool(run_meta.get("command_log_to_stream"))
            ):
                _emit_log_line(stream_logger, text, raw=True)

        # Keep a short rolling tail so failure exceptions can quote the stream
        # even when stdout/stderr only went to Sample_running.log.
        stream_tail_limit = 800
        # Flush complete lines once per pipe read for file-only sample output.
        # Other sinks and terminal forwarding retain their per-line events.
        batch_lines = (
            command_logger is stream_logger
            and isinstance(command_logger, SampleLogger)
            and command_logger.can_batch_raw_info()
        )

        async def _drain_stream(stream, sink_fh, stream_name: str) -> tuple[int, str]:
            total = 0
            emitted = 0
            text_buffer = ""
            tail_text = ""

            def _emit_text(text: str) -> None:
                _emit_command_raw(text)

            while True:
                chunk = await stream.read(self.config.chunk_size)
                if not chunk:
                    break
                total += len(chunk)
                decoded = chunk.decode(errors="replace")
                if decoded:
                    tail_text = (tail_text + decoded)[-stream_tail_limit:]
                if sink_fh is not None:
                    sink_fh.write(chunk)
                if mode == "logger" and command_logger is not None:
                    lines = (text_buffer + decoded).split("\n")
                    text_buffer = lines.pop()
                    complete = [line for raw in lines if (line := raw.rstrip("\r"))]
                    if batch_lines and complete:
                        _emit_text("\n".join(complete))
                    else:
                        for line in complete:
                            _emit_text(line)
                if mode == "tee-limited" and command_logger is not None and emitted < 3:
                    text = decoded
                    if text.strip():
                        emitted += 1
                        _emit_text(text.strip()[:200])
            if mode == "logger" and command_logger is not None:
                tail = text_buffer.rstrip("\r")
                if tail:
                    _emit_text(tail)
            if sink_fh is not None:
                sink_fh.flush()
            return total, tail_text.strip()

        drain_out = asyncio.create_task(_drain_stream(process.stdout, stdout_fh, "stdout"))
        drain_err = asyncio.create_task(_drain_stream(process.stderr, stderr_fh, "stderr"))

        self._register_active_pid(process.pid)
        try:
            if timeout is None:
                rc = await process.wait()
            else:
                rc = await asyncio.wait_for(process.wait(), timeout=float(timeout))
        except asyncio.TimeoutError:
            timed_out = True
            await self._terminate_with_fallback(process)
            rc = await process.wait()
        finally:
            self._unregister_active_pid(process.pid)
            try:
                (stdout_bytes, stdout_tail), (stderr_bytes, stderr_tail) = await asyncio.gather(
                    drain_out, drain_err, return_exceptions=False
                )
            finally:
                if stdout_fh is not None:
                    stdout_fh.close()
                if stderr_fh is not None:
                    stderr_fh.close()

        finished_at = _utc_now_iso()
        duration = max(0.0, time.monotonic() - started_ts)
        timer = getattr(job.invocation, "timer", None)
        if timer is not None:
            timer.command(started_ts, duration)
        result = SubprocessResult(
            task_id=task_id,
            returncode=int(rc),
            started_at=started_at,
            finished_at=finished_at,
            duration_sec=duration,
            timed_out=timed_out,
            stdout_path=stdout_path,
            stderr_path=stderr_path,
            stdout_bytes=int(stdout_bytes),
            stderr_bytes=int(stderr_bytes),
            cmd_display=cmd_display,
            cwd=str(job.cwd) if job.cwd else None,
            stdout_tail=str(stdout_tail or ""),
            stderr_tail=str(stderr_tail or ""),
        )

        if bool(run_meta.get("emit_command_summary")):
            stage = str(run_meta.get("stage") or "command").strip() or "command"
            try:
                command_index = int(run_meta.get("command_index", 0))
            except (TypeError, ValueError):
                command_index = 0
            _emit_command_raw(
                format_command_summary(
                    stage,
                    command_index,
                    returncode=result.returncode,
                    duration_sec=result.duration_sec,
                    output_bytes=result.stdout_bytes,
                    stderr_bytes=result.stderr_bytes,
                    timed_out=result.timed_out,
                )
            )

        if job.log_dir:
            meta_path = str(Path(job.log_dir).expanduser().resolve() / "meta.json")
            payload = {
                "task_id": result.task_id,
                "cmd": result.cmd_display,
                "cwd": job.cwd,
                "returncode": result.returncode,
                "timed_out": result.timed_out,
                "started_at": result.started_at,
                "finished_at": result.finished_at,
                "duration_sec": result.duration_sec,
                "stdout_path": result.stdout_path,
                "stderr_path": result.stderr_path,
                "stdout_bytes": result.stdout_bytes,
                "stderr_bytes": result.stderr_bytes,
                "meta": _safe_json(run_meta),
            }
            try:
                tmp_meta = meta_path + ".tmp"
                with open(tmp_meta, "w", encoding="utf-8") as f:
                    json.dump(payload, f, indent=2, ensure_ascii=False)
                os.replace(tmp_meta, meta_path)
            except Exception:
                if self.logger is not None:
                    self.logger.warning(
                        format_two_column_log(
                            "Failed to write subprocess meta file",
                            [
                                ("meta_path", meta_path),
                                ("error", traceback.format_exc().strip()),
                            ],
                        )
                    )

        if job.invocation is not None:
            job.invocation.ended(job.task_id, process.pid)
            if slot is not None:
                self._writer_pids[slot] = 0
        return result

    async def _terminate_with_fallback(self, process: asyncio.subprocess.Process) -> None:
        pid = int(getattr(process, "pid", 0) or 0)
        try:
            if pid > 0:
                os.killpg(pid, signal.SIGTERM)
            else:
                process.terminate()
        except Exception:
            try:
                process.terminate()
            except Exception:
                pass

        try:
            await asyncio.wait_for(process.wait(), timeout=self.config.terminate_grace_sec)
            return
        except Exception:
            pass

        try:
            if pid > 0:
                os.killpg(pid, signal.SIGKILL)
            else:
                process.kill()
        except Exception:
            try:
                process.kill()
            except Exception:
                pass

    async def _progress_loop(self):
        while True:
            await asyncio.sleep(self.config.progress_interval_sec)
            if self.logger is None:
                continue
            snap = self.snapshot()
            if snap["submitted"] <= 0:
                continue
            self.logger.warning(
                format_two_column_log(
                    "Subprocess scheduler progress",
                    [
                        ("submitted", snap["submitted"]),
                        ("completed", snap["completed"]),
                        ("failed", snap["failed"]),
                        ("running", snap["running"]),
                        ("pending", snap["pending"]),
                        ("peak_running", snap["peak_running"]),
                    ],
                )
            )

    async def _diagnostics_loop(self):
        while True:
            await asyncio.sleep(self.config.diagnostics_interval_sec)
            self._write_status_snapshot(reason="periodic")

    def _write_status_snapshot(self, reason: str) -> None:
        if not self.status_path:
            return
        status_path = Path(self.status_path).expanduser().resolve()
        status_path.parent.mkdir(parents=True, exist_ok=True)
        snap = self.snapshot()
        payload = {
            "ts": _utc_now_iso(),
            "component": "subprocess_scheduler",
            "reason": str(reason),
            **snap,
        }
        try:
            with open(status_path, "a", encoding="utf-8") as f:
                f.write(json.dumps(payload, ensure_ascii=False) + "\n")
        except Exception:
            if self.logger is not None:
                self.logger.warning(
                    format_two_column_log(
                        "Failed to write diagnostics status file",
                        [
                            ("status_path", status_path),
                            ("error", traceback.format_exc().strip()),
                        ],
                    )
                )
