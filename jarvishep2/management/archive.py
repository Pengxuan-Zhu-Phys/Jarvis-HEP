"""Single archive supervisor for a TaskFactory run."""

from __future__ import annotations

import threading
import time

from jarvishep2.archiver import ArchiverProcess
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.management.general import BOARD

_log = get_jarvis_logger("factory", module="Factory.ArchiveManager")


class ArchiveManager:
    """One observer, one pressure loop, no per-result RPCs to the controller."""

    def __init__(self, factory):
        self.factory = factory
        self.stopping = threading.Event()
        self._wake = threading.Event()
        self._lock = threading.Lock()
        self.thread = None
        self.stopped = False
        self.generation = 0
        self.inspections = 0
        self.restarts = 0
        self.error = None
        self.progress = time.monotonic()

    token = ""
    sealed = False
    records = 0
    initial_results = 0

    check_next_index = 0
    _check_rows = 0

    def _observe_check_row(self, record):
        # Older checks can have sparse indices or only a UUID.
        self._check_rows += 1
        try:
            index = int(record.get("sample_index"))
        except (TypeError, ValueError, OverflowError):
            index = -1
        self.check_next_index = max(self.check_next_index, self._check_rows, index + 1)

    def configure(self, config, path, *, resume=False, check=False):
        from pathlib import Path
        from jarvishep2.management.delivery import bind
        from jarvishep2.management.archive_index import create

        manager = self.factory.manager
        q = self.factory.redis
        if self.stopping.is_set():
            raise RuntimeError("archive stopping")
        if not self.token:
            self.database = str(Path(path).resolve())
            self.index = create(self.database, resume=resume,
                                observe=self._observe_check_row if check else None)
            meta = q.sample_pack_pressure()
            self.first_bucket = (
                int(meta.get("current", 1))
                if config.get("store_samples") and meta.get("enabled") == "1"
                else None
            )
        elif str(Path(path).resolve()) != self.database:
            raise RuntimeError("archive path changed")
        self.token = bind(q, manager, self.token)
        config["_archive_index"] = self.index
        config["_managed_archive"] = (manager.owner, manager.epoch, self.token)
        from jarvishep2.io.bucket_journal import configure
        self.journal = configure(q, config, path)

    def seal(self):
        from jarvishep2.management.seal import verify

        if not self.stopped or self.error or self.writer.is_alive():
            raise RuntimeError("archive not stopped cleanly")
        self.records = verify(self)
        self.sealed = True
        return self.records

    def attach(self, core):
        """Track a started writer even if Worker readiness is interrupted."""
        if self.thread or self.stopping.is_set() or core.archiver is None:
            raise RuntimeError("invalid archive handoff")
        self.core = core
        self.manager = self.factory.manager
        self.epoch = self.manager.epoch
        self.writer = core.archiver
        self.gate = self.factory._archive_admission

    def start(self, core):
        self.attach(core)
        self.progress = time.monotonic()
        if self.gate is not None:
            self.gate.observer = self.pressure
            self.gate.start()
        self.thread = threading.Thread(
            target=self._loop, name="Jarvis-ArchiveManager", daemon=True
        )
        self.thread.start()

    def pressure(self, active, revision):
        if not self.stopping.is_set():
            self.manager.restrict("archive", active, revision=revision)

    def notify(self):
        # Coalesce lease-loop notifications. Never join a writer on that thread.
        self._wake.set()

    def _closing(self):
        return (
            self.stopping.is_set()
            or getattr(self.core, "_shutdown_in_progress", False)
            or self.core._interrupt_requested
        )

    def _loop(self):
        try:
            while not self._closing():
                self.inspect(self.epoch, self.writer)
                self.progress = time.monotonic()
                self._wake.wait(0.5)
                self._wake.clear()
        except Exception as exc:
            self.error = exc
            self.manager.fail(exc)
            self.core._interrupt_requested = True

    def check(self):
        if self.error:
            raise RuntimeError("archive supervision failed") from self.error
        if (
            self.thread
            and not self._closing()
            and (
                not self.thread.is_alive()
                or time.monotonic() - self.progress >= self.manager.ttl_ms / 1000
            )
        ):
            raise RuntimeError("archive supervision stalled")

    def inspect(self, epoch, writer):
        with self._lock:
            if epoch != self.epoch or writer is not self.writer or self._closing():
                return
            self.inspections += 1
            if self.core.archiver is not writer:
                raise RuntimeError("unowned archive replacement")
            if self.gate is not None and (
                not self.gate._thread.is_alive()
                or time.monotonic() - self.gate.progress > self.manager.ttl_ms / 1000
            ):
                raise RuntimeError("archive admission lost progress")
            if writer.is_alive():
                return
            # A dead thread can still own an open writer and pack threads.
            self.manager.restrict(
                "archive-writer", True, revision=2 * self.generation + 1
            )
            _log.warning("Archive writer exited -> generation=%d pid=%s exitcode=%s",
                         self.generation, getattr(writer, "pid", None), getattr(writer, "exitcode", None))
            if not isinstance(writer, ArchiverProcess) or not writer.db_path:
                raise RuntimeError("archive writer cannot be safely replaced")
            writer.join(timeout=2)
            if self._closing():
                return
            q = self.factory.redis
            if (
                writer.exitcode is None
                or self.restarts >= 3
                or q.get_control_lock_owner() != self.manager.owner
                or q._ctrl().hget(BOARD, "epoch") not in (epoch, epoch.encode())
            ):
                raise RuntimeError("archive restart requires reconciliation")
            if self.token and not self.first_bucket:
                from jarvishep2.management.delivery import keys, recover_joined
                if q.r.llen(keys(epoch)[0]):
                    recover_joined(self)
            if not self.can_restart():
                raise RuntimeError("archive restart requires reconciliation")
            if self._closing():
                return
            self.core.init_archiver(writer.db_path)
            successor = self.core.archiver
            if successor is writer or not successor.is_alive():
                raise RuntimeError("archive restart failed")
            self.writer = successor
            self.generation += 1
            self.restarts += 1
            self.manager.restrict("archive-writer", False, revision=2 * self.generation)
            _log.info("Archive writer replaced -> generation=%d pid=%s restarts=%d",
                      self.generation, getattr(successor, "pid", None), self.restarts)

    def can_restart(self):
        from jarvishep2.management.delivery import keys
        from jarvishep2.management.archive_index import reconcile
        from jarvishep2.queue.redis_queue import _redis_text

        if not self.token or self.first_bucket:
            return False
        q = self.factory.redis
        pending, committed = keys(self.epoch)

        def ready():
            epoch, writer, publishing = q.r.hmget(BOARD, "epoch", "writer", "publishing")
            return (not publishing and not q.r.llen(pending)
                    and _redis_text(epoch) == self.epoch and _redis_text(writer) == self.token
                    and q.get_control_lock_owner() == self.factory.manager.owner)

        if not ready():
            return False
        reconcile(self, committed)
        return ready()

    def stop(self):
        self.stopping.set()
        self.notify()
        if self.thread:
            self.thread.join(timeout=5)
            if self.thread.is_alive():
                raise RuntimeError("archive supervisor did not stop")
        if self.factory._archive_admission is not None:
            gate = self.factory._archive_admission
            gate.stop()
            gate.join()
            if gate._thread.is_alive():
                raise RuntimeError("archive admission did not stop")
        self.stopped = True
        if self.error:
            raise RuntimeError(
                "archive shutdown requires reconciliation"
            ) from self.error
