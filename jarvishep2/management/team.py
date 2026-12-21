"""Single-run candidate for isolated validation. No production configuration switch."""

from __future__ import annotations

import time
import threading
from concurrent.futures import Future

from jarvishep2.management.calculators import CalculatorManager
from jarvishep2.management.general import BOARD, GeneralManager
from jarvishep2.management.lifetime import DirectoryGuard
from jarvishep2.management.recovery import Recovery
from jarvishep2.management.tasks import TaskManager
from jarvishep2.management.workers import WorkerManager
from jarvishep2.runtime.factory import TaskFactory


class CandidateFactory(TaskFactory):
    manager = None
    ready = False
    drained = False
    closed = False
    inspections = 0

    _reservation = None

    def reserve_calculators(self, config):
        # Before any install metadata changes. Resume must see no live board.
        q = self.redis
        owner = config["control_lock_owner"]
        if (
            self._reservation
            or q.get_control_lock_owner() != owner
            or q._ctrl().exists(BOARD)
        ):
            raise RuntimeError("Calculator reservation unavailable")
        manager = GeneralManager(q._ctrl(), owner, deferred=True)
        cm = CalculatorManager(q, manager, config)
        guard = DirectoryGuard(cm)
        guard.acquire()
        self._reservation = manager, cm, guard

    def start_workers(self, n, **config):
        if n <= 0 or self.workers or self.manager is not None:
            raise RuntimeError("expected one nonempty managed run")
        q = self.redis
        if not self._reservation:
            self.reserve_calculators(config)
        manager, cm, guard = self._reservation
        prepared = CalculatorManager(q, manager, config)
        if prepared.pools != cm.pools or manager.owner != config["control_lock_owner"]:
            raise RuntimeError("Calculator reservation changed during installation")
        guard.verify()
        manager.initialize()
        self.manager, self.calculators, self.guard = self._reservation
        cm.modules = prepared.modules
        self.calculators.register()
        self._management_pools = self.calculators.pools
        self._workers_total = n
        self._run_started_at = time.time()
        self.staff = WorkerManager(self, self.manager, n, config)
        self.tasks = TaskManager(q, config, self._watchdog.max_sample_retries)
        self.recovery = Recovery(self.staff, self.tasks, self.calculators)
        q._general_manager = self.manager
        for wid in range(n):
            if self.staff.hire(wid) is None:
                raise RuntimeError(f"Worker {wid} could not register")
        self._peak_workers_alive = len(self.workers)
        return list(self.workers)

    def start_watchdog(self, *, enabled=True, **policy):
        # Copy the existing policy without starting the legacy recovery loop.
        super().start_watchdog(enabled=False, **policy)
        self.observe = enabled
        wd = self._watchdog
        wd.stale_sec = max(1.0, float(policy.get("stale_sec", wd.stale_sec)))
        wd.poll_interval_sec = max(
            0.1, float(policy.get("poll_interval_sec", wd.poll_interval_sec))
        )
        wd.inflight_idle_grace_sec = max(
            0.0,
            float(policy.get("inflight_idle_grace_sec", wd.inflight_idle_grace_sec)),
        )
        self.tasks.retries = max(0, int(policy.get("max_sample_retries", 3)))

    def wait_for_worker_startup(self, *, timeout=120.0):
        self._wait_for_worker_startup(list(self.workers), timeout)
        self.manager.tick()
        self.manager.command(self.manager.state.version, "running")
        if not all(self.staff.activate(w) for w in self.workers):
            raise RuntimeError("incomplete startup")
        self.ready = True
        self.manager.start(
            self._step, interval=min(1.0, self._watchdog.poll_interval_sec)
        )

    def raise_if_startup_failed(self):
        super().raise_if_startup_failed()
        self.check_management()

    def check_management(self):
        if self.ready:
            self.manager.check_progress()

    def _recover_worker(self, worker):
        return self.recovery.complete(worker)

    def _step(self):
        m = self.manager
        if self.observe:
            self._watchdog.inspect_workers(report=m.report, healthy=self.staff.healthy)
        by_id = {w.management_instance: w for w in self.workers}
        for worker in list(by_id.values()):
            if not worker.is_alive():
                m.report(worker, reason="process_exit")
            elif not self.staff.is_active(worker):
                with self._startup_lock:
                    self.staff.activate(worker)
        for report in m.reports():
            worker = by_id.get(report.instance)
            if worker is not None and report.reason == "process_exit":
                result = self._recover_worker(worker)
                if result is None:
                    continue
                if not result:
                    # A suspended attempt can block the sampler indefinitely.
                    # There is no dependency-aware sampler scheduler yet.
                    m.restrict("unverified-writer", True, revision=1)
                    raise RuntimeError(
                        f"Worker {worker.worker_id} requires writer verification"
                    )
            elif worker is not None:
                self._logger.warning(
                    "Worker %s observation: %s", report.worker_id, report.reason
                )
            m.acknowledge(report)
        if (
            m.state.phase == "draining"
            and not self.workers
            and self.redis.get_queue_lengths()["task_queue_length"]
        ):
            raise RuntimeError("no live Worker for pending drain")
        self.staff.replenish()
        self.inspections += 1

    def _join_inspections(self, wait):
        """Four-manager isolation runs synchronously on the management thread."""

    def quiesce_workers(self, *, wait=True):
        if self.drained:
            return True
        self._scan_mode = "stopping"
        m = self.manager
        if m is None:
            return super().quiesce_workers(wait=wait)
        self.ready = False
        try:
            m.stop()
            if m.state.phase not in {"stopping", "stopped"}:
                m.command(m.state.version, "stopping")
        finally:
            self.request_worker_shutdown()
        self._join_inspections(wait)
        if self._archive_admission is not None:
            self._archive_admission.join()
        deadline = time.monotonic() + (15 if wait else 0)
        for worker in list(self.workers):
            worker.join(timeout=max(0.0, deadline - time.monotonic()))
            if worker.is_alive() or self.redis.inflight_tasks(str(worker.worker_id)):
                continue
            self.recovery.complete(worker)
        if self.workers or self.redis.get_queue_lengths()["task_queue_length"]:
            raise RuntimeError("managed run has unresolved workers or tasks")
        self.drained = True
        return True

    def finish_management(self, *, clean):
        if self.closed or self.manager is None:
            return
        self.quiesce_workers()
        if not clean or self.redis.get_queue_lengths()["archive_queue_length"]:
            raise RuntimeError("managed run requires archive reconciliation")
        m = self.manager
        m.command(m.state.version, "stopped")
        self.guard.finish()
        del self.redis._general_manager
        self.closed = True


class FiveManagerFactory(CandidateFactory):
    """Explicit five-manager assembly. Never selected from a user card."""

    def __init__(self, redis_config=None):
        super().__init__(redis_config)
        from jarvishep2.management.archive import ArchiveManager

        self.archive_manager = ArchiveManager(self)
        self._inspections = {}

    def _recover_worker(self, worker):
        # Only the controller can revoke, retire, requeue and replace. Directory
        # inspection may block independently, at most once per occupied Worker.
        ident = worker.management_identity
        if ident not in self._inspections:
            if worker.is_alive() or not self.staff.revoke(ident):
                return False
            result = Future()

            def inspect():
                try:
                    result.set_result(self.recovery.inspect_revoked(ident))
                except BaseException as exc:
                    result.set_exception(exc)

            thread = threading.Thread(
                target=inspect, name=f"Jarvis-Isolate-{ident.worker_id}", daemon=True
            )
            thread.start()
            self._inspections[ident] = time.monotonic(), result
            return None
        started, result = self._inspections[ident]
        if not result.done():
            if time.monotonic() - started >= self.manager.ttl_ms / 1000:
                raise RuntimeError(f"Worker {ident.worker_id} isolation stalled")
            return None
        del self._inspections[ident]
        held = result.result()
        return held == set() and self.recovery.finish_empty(worker)

    def _join_inspections(self, wait):
        deadline = time.monotonic() + (5 if wait else 0)
        for _, future in self._inspections.values():
            future.result(timeout=max(0, deadline - time.monotonic()))
        self._inspections.clear()

    def _step(self):
        self.archive_manager.check()
        super()._step()

    def check_management(self):
        super().check_management()
        self.archive_manager.check()

    def finish_management(self, *, clean):
        if clean and not self.archive_manager.sealed:
            raise RuntimeError("missing archive seal")
        if not self.archive_manager.stopped:
            raise RuntimeError("archive supervision still active")
        super().finish_management(clean=clean and not self.archive_manager.error)
        if self.closed and self.archive_manager.sealed and hasattr(self.archive_manager, "index"):
            from pathlib import Path
            Path(self.archive_manager.index).unlink(missing_ok=True)
