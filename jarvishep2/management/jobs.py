"""Per-invocation completion evidence for the synchronous Calculator adapter."""

from __future__ import annotations

from dataclasses import replace
import os
import threading


class Invocation:
    """A timed-out waiter can close admission, but cannot declare a running job finished."""

    def __init__(self, scheduler, *, slot=None, timer=None):
        self.timer = timer
        self.slot = slot
        self.scheduler = scheduler
        self._lock = threading.Lock()
        self._sealed = False
        self._running = set()

    def begin(self, job_id):
        # Called in the scheduler thread before any work, including creating log files.
        with self._lock:
            if self._sealed or job_id in self._running:
                raise RuntimeError("calculator invocation closed or duplicate job")
            self._running.add(job_id)

    def not_started(self, job_id):
        """Only for a confirmed pre-exec failure."""
        with self._lock:
            self._running.remove(job_id)

    def ended(self, job_id, pid):
        # Each process was started in its own session. This check covers members
        # of that group only. Detached/remote writers need an external barrier.
        try:
            os.killpg(pid, 0)
        except ProcessLookupError:
            with self._lock:
                self._running.remove(job_id)
            return
        except (AttributeError, OSError):
            pass
        raise RuntimeError("calculator process group may still be writing")

    def run(self, job, timeout=None):
        with self._lock:
            if self._sealed:
                raise RuntimeError("calculator invocation closed")
        try:
            # Give the scheduler time to terminate the group and confirm exit.
            if timeout is None and job.timeout_sec is not None:
                timeout = job.timeout_sec + self.scheduler.config.terminate_grace_sec + 5.0
            return self.scheduler.run(replace(job, invocation=self), timeout=timeout)
        except BaseException:
            self.close()
            raise

    def close(self):
        with self._lock:
            self._sealed = True
            return not self._running
