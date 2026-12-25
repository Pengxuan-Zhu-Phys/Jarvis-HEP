"""Single manager team shared by CLI, Python scans and module checks."""

from __future__ import annotations

import time
import threading
from concurrent.futures import Future
from uuid import uuid4

from jarvishep2.management.calculators import CalculatorManager
from jarvishep2.management.general import BOARD, GeneralManager
from jarvishep2.management.lifetime import DirectoryGuard
from jarvishep2.management.recovery import Recovery, UnknownWriter
from jarvishep2.management.tasks import TaskManager
from jarvishep2.management.workers import WorkerManager
from jarvishep2.management.archive import ArchiveManager


class WorkerStopTimeout(TimeoutError):
    """A user stop left live Workers after the shared grace period."""


class ManagerTeam:
    """Lifecycle methods of TaskFactory. There is exactly one recovery authority."""

    observe = True
    _own_lease = None
    manager = None
    ready = False
    drained = False
    closed = False
    inspections = 0

    _reservation = None

    def _init_management(self):
        self.archive_manager = ArchiveManager(self)
        self._inspections = {}
        self._parked = {}
        self._unknown_writers = set()
        self._unverifiable_packs = {}
        self._published_mode = None

    def reserve_calculators(self, config):
        # Before any install metadata changes. Resume must see no live board.
        q = self.redis
        owner = config.get("control_lock_owner")
        if not owner:
            # Direct Python clients can start a pool without Jarvis2Core.
            owner = "TaskFactory:" + uuid4().hex
            if not q.claim_control_lock(owner):
                raise RuntimeError("Redis is already controlled by another run")
            self._own_lease = config["control_lock_owner"] = owner
        try:
            resume = config.get("_checkpoint_scan_id") and config.get("_calculator_fence")
            if (self._reservation or q.get_control_lock_owner() != owner
                    or (not resume and q._ctrl().exists(BOARD))):
                raise RuntimeError("Calculator reservation unavailable")
            manager = GeneralManager(q._ctrl(), owner, deferred=True,
                                     scan_id=config.get("_checkpoint_scan_id"))
            cm = CalculatorManager(q, manager, config)
            guard = DirectoryGuard(cm, config.get("_calculator_fence"), resume=bool(resume))
            guard.acquire()
            self._reservation = manager, cm, guard
        except BaseException:
            if self._own_lease == owner and not self._reservation:
                self._release_reservation_lease()
                config.pop("control_lock_owner", None)
            raise

    def _release_reservation_lease(self):
        if self._own_lease:
            self.redis.release_control_lock(self._own_lease)
            self._own_lease = None

    def cancel_reservation(self):
        if self.manager is not None or not self._reservation:
            return
        manager, _, guard = self._reservation
        if self.workers or self.redis.get_control_lock_owner() != manager.owner:
            raise RuntimeError("Calculator reservation ownership uncertain")
        guard.cancel_reservation()
        self._reservation = None
        self._release_reservation_lease()

    def start_workers(self, n, **config):
        if n <= 0:
            return []
        if self.redis is None:
            raise RuntimeError("TaskFactory.init_redis() must be called before start_workers()")
        if self.workers or self.manager is not None:
            raise RuntimeError("start_workers refused: workers already running")
        q = self.redis
        if not self._reservation:
            self.reserve_calculators(config)
        manager, cm, guard = self._reservation
        try:
            prepared = CalculatorManager(q, manager, config)
            if prepared.pools != cm.pools or manager.owner != config["control_lock_owner"]:
                raise RuntimeError("Calculator reservation changed during installation")
            guard.verify()
            if guard.fence:
                config["_calculator_fence"] = str(guard.fence.root)
            manager.initialize()
        except BaseException:
            # An uncertain initialization may already have published BOARD.
            # The guard refuses rollback in that case.
            self.cancel_reservation()
            raise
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
        try:
            for wid in range(n):
                if self.staff.hire(wid) is None:
                    raise RuntimeError(f"Worker {wid} could not register")
            self._peak_workers_alive = len(self.workers)
            if self._own_lease:
                self.wait_for_worker_startup()
        except BaseException:
            try:
                self.quiesce_workers(interrupted=True)
            except Exception:
                self._logger.exception("Could not retire a partially started Worker pool")
                self.stop_all_workers(graceful=False)
            raise
        return list(self.workers)

    def wait_for_worker_startup(self, *, timeout=120.0):
        if self.ready:
            return
        self._wait_for_worker_startup(list(self.workers), timeout)
        self.manager.tick()
        self.manager.command(self.manager.state.version, "running")
        if not all(self.staff.activate(w) for w in self.workers):
            raise RuntimeError("incomplete startup")
        self.ready = True
        self.manager.start(
            self._step, interval=min(1.0, self._watchdog.poll_interval_sec)
        )

    def check_management(self):
        if self.ready:
            self.manager.check_progress()
            self.archive_manager.check()

    def _step(self):
        m = self.manager
        if self._own_lease and not self.redis.refresh_control_lock(self._own_lease):
            raise RuntimeError("TaskFactory lost its control lease")
        self.archive_manager.check()
        policy = getattr(m, "checkpoint_policy", None)
        if policy is not None:
            policy.tick("user" in m.state.reasons)
        if self._scan_mode == "stopping":
            # Quiescence now owns retirement. Keep permits for active calls.
            return
        self._recover_parked()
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
                now = time.monotonic()
                reason, due = getattr(worker, "_last_observation", (None, 0))
                if reason != report.reason or now >= due:
                    self._logger.warning(
                        "Worker %s instance=%s pid=%s observation=%s",
                        report.worker_id, report.instance, worker.pid, report.reason,
                    )
                    worker._last_observation = (report.reason, now + 300)
            m.acknowledge(report)
        if (
            m.state.phase == "draining"
            and not self.workers
            and self.redis.get_queue_lengths()["task_queue_length"]
        ):
            raise RuntimeError("no live Worker for pending drain")
        self.staff.replenish()
        self._publish_manager_state()
        self.inspections += 1

    def _publish_manager_state(self):
        if self._set_scan_mode is None:
            return
        state = self.manager.state
        mode = "stopping" if self._scan_mode == "stopping" else state.mode
        status = (mode, state.reasons, len(self.workers), self._respawn_count)
        if self._published_mode == status or mode == "draining":
            return
        try:
            self._set_scan_mode(
                mode, pause_reason=",".join(sorted(state.reasons)),
                workers_alive=len(self._alive_workers()), workers_respawned=self._respawn_count,
            )
            self._published_mode = status
        except Exception as exc:
            self._logger.warning("Could not publish manager status: %s", exc)

    def quiesce_workers(self, *, wait=True, interrupted=False, timeout=15.0):
        if self.drained:
            return True
        self._scan_mode = "stopping"
        m = self.manager
        if m is None:
            self.cancel_reservation()
            self.stop_all_workers(graceful=wait)
            return not self.workers
        self.ready = False
        deadline = time.monotonic() + (timeout if wait else 0)
        try:
            if interrupted and wait and m.state.phase in {"running", "degraded"}:
                m.restrict("interrupt", True, revision=1)
                self.request_worker_shutdown()
                for worker in list(self.workers):
                    worker.join(timeout=max(0.0, deadline - time.monotonic()))
            m.stop()
            self._publish_manager_state()
            if m.state.phase not in {"stopping", "stopped"}:
                m.command(m.state.version, "stopping")
        finally:
            self.request_worker_shutdown()
        self._join_inspections(wait)
        if self._archive_admission is not None:
            self._archive_admission.join()
        for worker in list(self.workers):
            worker.join(timeout=max(0.0, deadline - time.monotonic()))
            if worker.is_alive() or self.redis.inflight_tasks(str(worker.worker_id)):
                continue
            self.recovery.retire_empty(worker)
        self._recover_parked()
        if interrupted and any(w.is_alive() for w in self.workers):
            raise WorkerStopTimeout(f"Workers did not finish within {timeout:g}s")
        if self._parked or self.workers or (
            not interrupted and self.redis.get_queue_lengths()["task_queue_length"]
        ):
            raise RuntimeError("managed run has unresolved workers or tasks")
        self.drained = True
        return True

    def finish_management(self, *, clean, check_archiver_stopped=False):
        if self.closed or self.manager is None:
            return
        archive = self.archive_manager
        if archive.token:
            if not archive.stopped:
                raise RuntimeError("archive supervision still active")
            if clean and not archive.sealed:
                raise RuntimeError("missing archive seal")
        self.quiesce_workers()
        failed = bool(archive.error or not clean or self.redis.get_queue_lengths()["archive_queue_length"])
        if failed and not (check_archiver_stopped and archive.stopped and self.drained
                           and self.guard.fence and not self.guard.resume):
            raise RuntimeError("managed run requires archive reconciliation")
        m = self.manager
        if m.state.phase != "stopped":
            m.command(m.state.version, "stopped")
        self.guard.finish(failed_check=failed)
        del self.redis._general_manager
        self.closed = True
        if failed:
            raise RuntimeError("managed run requires archive reconciliation (check evidence retained)")
        if archive.sealed and hasattr(archive, "index"):
            from pathlib import Path
            Path(archive.index).unlink(missing_ok=True)

    def _recover_worker(self, worker):
        # Only the controller can revoke, retire, requeue and replace. Directory
        # inspection may block independently, at most once per occupied Worker.
        ident = worker.management_identity
        if ident not in self._inspections:
            if worker.is_alive() or not self.staff.revoke(ident):
                return False
            detected = time.monotonic()
            result = Future()

            def inspect():
                try:
                    held = self.recovery.inspect_revoked(ident)
                    groups = self.recovery.plan_orphans(worker, held, detected)
                    result.set_result((held, groups))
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
        held, worker._orphan_groups = result.result()
        parked = self.staff.park(worker)
        self._parked[ident] = (worker, parked, held)
        self._logger.warning(
            "Worker %s exited (pid=%s exitcode=%s instance=%s), isolated Calculator packs %s",
            ident.worker_id, getattr(worker, "pid", None), getattr(worker, "exitcode", None), ident.instance,
            sorted((s.pool, s.pack) for s in held),
        )
        return True

    def _recover_parked(self):
        for ident, (worker, parked, held) in list(self._parked.items()):
            if ident in self._unknown_writers:
                continue
            try:
                finished = self.recovery.finish_parked(worker, parked, held)
            except UnknownWriter as exc:
                # Keep its tasks and packs isolated. Other workers can still drain.
                self._unknown_writers.add(ident)
                self._logger.error("Worker %s writer unknown (%s), keeping packs %s quarantined "
                                   "until verified restart", ident.instance, exc, held)
                # Only permanently unknown writers count. Busy packs and known
                # live groups remain waitable for as long as their jobs take.
                for claim in held:
                    self._unverifiable_packs.setdefault(claim.pool, set()).add(claim.pack)
                # A spare PackID cannot complete a task stranded under a
                # revoked identity. Retrying it while a writer may still run
                # would break exclusivity. Fail admission instead of hanging.
                pending = self.redis.inflight_tasks(str(parked.worker_id))
                if pending:
                    packs = sorted((claim.pool, claim.pack) for claim in held)
                    raise RuntimeError(
                        f"Worker {ident.worker_id} instance={ident.instance} has an unknown "
                        f"writer with {len(pending)} unresolved task(s), "
                        f"first UUID={pending[0].get('uuid')}, PackID={packs}. "
                        "Preserve writer evidence and resume after verified restart."
                    ) from None
                for name, blocked in self._unverifiable_packs.items():
                    if blocked.issuperset(self.calculators.pools[name].paths):
                        # GeneralManager.fail revokes admission. Keep quarantined
                        # claims, files, and the last committed snapshot intact.
                        raise RuntimeError(
                            f"Calculator {name} has no recoverable PackID: unknown writers "
                            f"on {sorted(blocked)}. Preserve writer evidence and resume "
                            "after verified restart."
                        ) from None
                continue
            if finished:
                if self.guard.fence:
                    # finish_parked already proved all writers stopped. Avoid
                    # retaining dead PID records through a long scan and PID reuse.
                    worker._writer_pids.retire()
                del self._parked[ident]
                self._logger.info("Retired Worker %s instance %s after writer exit",
                                  ident.worker_id, ident.instance)

    def _join_inspections(self, wait):
        deadline = time.monotonic() + (5 if wait else 0)
        for _, future in self._inspections.values():
            future.result(timeout=max(0, deadline - time.monotonic()))
        self._inspections.clear()
