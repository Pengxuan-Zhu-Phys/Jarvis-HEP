"""Lazy checkpoint handle shared by built-in scans. No child before activation."""

from __future__ import annotations

from dataclasses import dataclass
import threading
import time
from typing import Callable

START_AFTER = 600.0
INTERVAL = 300.0


@dataclass(frozen=True)
class Progress:
    done: int = 0
    total: int | None = None
    finished: bool = False

    def needs_checkpoint(self):
        return not self.finished and (self.total is None or 2 * self.done < self.total)


class CheckpointPolicy:
    """The controller decides once. Only the sampler touches the writer."""

    def __init__(self, create: Callable, logger, *, resumed=False, clock=time.monotonic, core=None):
        self.create = create
        self.core = core
        self.logger = logger
        self.clock = clock
        self.writer = None
        self.enabled = True if resumed else None
        self.progress = Progress()
        self.started = self.paused = None
        self._lock = threading.Lock()
        self.closed = False
        self.requested_at = None
        self._retry_after = 0.0
        self._next_check = 0.0
        self._dead = False
        self.restarts = 0
        self._observed_writes = (0, 0)
        self._due = None

    def begin(self):
        if self.started is None:
            self.started = self.clock()

    def tick(self, user_paused=False):
        if self.started is None or self.closed or self.enabled is False:
            return
        if self.enabled:
            now = self.clock()
            if self.writer is not None and not self._dead and now >= self._next_check:
                with self._lock:
                    self._next_check = now + 1
                    if not self.closed and self.writer is not None and not self.writer.supervise(now):
                        self._dead = True
                        self._retry_after = now + min(30, 2 ** min(5, self.restarts))
                        self.logger.warning("Checkpoint writer exited, retry in %.1fs",
                                            self._retry_after - now)
                    elif not self.closed and self.writer is not None:
                        self._schedule(now)
            return
        with self._lock:
            if self.enabled is not None:
                return
            now = self.clock()
            if user_paused:
                if self.paused is None:
                    self.paused = now
                return
            if self.paused is not None:
                self.started += now - self.paused
                self.paused = None
            if now - self.started > START_AFTER:
                progress = self.progress
                self.enabled = progress.needs_checkpoint()
                self.logger.info("Checkpoint %s at %.1fs, progress=%s/%s",
                                 "enabled" if self.enabled else "skipped", now - self.started,
                                 progress.done, progress.total if progress.total is not None else "unknown")

    def _schedule(self, now):
        # Manager-side timer. Coalesce requests until the sampler reaches a barrier.
        writer = self.writer
        writes = writer._written.value, writer._failures.value
        if writes != self._observed_writes:
            failed = writes[1] != self._observed_writes[1]
            self._observed_writes = writes
            self._due = now + (min(30, writer.interval) if failed else writer.interval)
        if self._due is not None and now >= self._due:
            writer.request_snapshot()
            self._due = None

    def observe(self, done=0, total=None, finished=False):
        if self.enabled is None:
            # Preserve the last completed transition across a long generation.
            if self.started is not None and self.paused is None and self.clock() - self.started > START_AFTER:
                self.tick()
            self.progress = Progress(done, total, finished)

    def requested(self):
        if self.closed or self.started is None or not self.enabled:
            return False
        if self._retry_after:
            if self.clock() < self._retry_after:
                return False
            self._retry_after = 0.0
        if self._dead:
            with self._lock:
                if self.closed or not self.writer.finish(timeout=0):
                    return False
                self.writer = None
                self._dead = False
                self.restarts += 1
                self.requested_at = None
        if self.writer is None:
            try:
                writer = self.create()
                if not writer.start():
                    raise RuntimeError("checkpoint writer unavailable")
                self._observed_writes = (0, 0)
                self._due = None
                self.writer = writer
                writer.request_snapshot()
            except Exception as exc:
                self._retry_after = self.clock() + 30
                self.logger.warning("Cannot start checkpoint writer: %s", exc)
                return False
        if self.writer.requested():
            if self.requested_at is None:
                self.requested_at = time.time()
            return True
        return False

    def available(self):
        return not self.closed and self.writer is not None and self.writer.available()

    def wait(self, timeout=10.0):
        return self.writer is not None and self.writer.wait(timeout)

    def submit(self, payload):
        if not self.available():
            return False
        if self.core is not None:
            from jarvishep2.runtime.checkpoint_store import capture
            try:
                capture(self.core, payload, self.requested_at)
            except Exception as exc:
                self._retry_after = self.clock() + 30
                self.logger.warning("Checkpoint capture failed: %s", exc)
                return False
        if self.writer.submit(payload):
            self.requested_at = None
            return True
        return False

    def finish(self, timeout=120.0):
        with self._lock:
            self.closed = True
        return self.writer is None or self.writer.finish(timeout)
