"""Calculator call boundary with ownership tied to the Worker and attempt."""

from __future__ import annotations

from contextlib import nullcontext
from threading import Lock
import time

from redis.exceptions import ConnectionError, TimeoutError as RedisTimeout

from jarvishep2.calculators.calculator import CalculatorPointError
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.management.claims import Claims
from jarvishep2.management.jobs import Invocation


class ManagedCalculator:
    def __init__(self, worker, pool, slot=None):
        self.slot = slot
        self.worker = worker
        self.claims = Claims(worker._redis.r, pool, worker.management_identity)
        self._lock = Lock()
        self._seq = 0
        self.active_claim = None

    def run(self, module, step, sample, mode, *, batch=None):
        with self._lock:
            worker = self.worker
            if getattr(worker, "_management_unresolved", False):
                raise RuntimeError("unresolved Calculator attempt")
            self._seq += 1

            def waiting():
                with worker._hb_lock():
                    worker._calculator_waits.setdefault(step, time.monotonic())

            params = dict(
                mode=mode,
                timeout=None,
                uuid=sample.uuid,
                # Graceful stop closes intake, not the current Sample. A sibling
                # fault still aborts waiting. Redis checks ownership and the
                # management permit on every claim, including during drain.
                stopped=lambda: getattr(worker, "_management_unresolved", False),
                on_wait=waiting,
                affinity_wait_sec=float(
                    worker.worker_config.get("shared_mode_affinity_wait_sec", 3.0)
                ),
            )
            jobs = Invocation(worker._scheduler, slot=self.slot, timer=getattr(worker, "_evaluation_timer", None))
            try:
                try:
                    claim = self.claims.acquire(self._seq, **params)
                except (ConnectionError, RedisTimeout):
                    # Same sequence: retrieve the previous claim, never launch twice.
                    claim = self.claims.acquire(self._seq, **params)
            except Exception:
                worker._management_unresolved = True
                raise
            finally:
                if step in worker._calculator_waits:
                    with worker._hb_lock():
                        worker._calculator_waits.pop(step, None)
            self.active_claim = claim
            reusable = False
            try:
                module.attach_scheduler(jobs)
                module.acquire_pack_id(claim.pack)
                if claim.rebuild:
                    # Rebuild lazily under this claim, using the actual Mode and
                    # normal installation pipeline. Never delete a source tree.
                    module.invalidate_shadow()
                module.prepare_runtime(sample.info)
                if claim.rebuild:
                    get_jarvis_logger("worker", worker_id=worker.worker_id).info(
                        "Calculator %s PackID=%s ready after recovery -> sample_uuid=%s",
                        claim.pool, claim.pack, sample.uuid,
                    )
                try:
                    if batch is not None:
                        from jarvishep2.calculators.file_execution import execute_files

                        results = execute_files(module, [member.info for member in batch])
                        reusable = True
                        return claim.pack, results
                    updated = module.execute(sample.info, runtime_prepared=True, selection_checked=True)
                except CalculatorPointError:
                    # The Worker must still archive this point as Failed.
                    reusable = True
                    raise
                reusable = True
                with worker._observables_lock or nullcontext():
                    worker._merge_calculator_observables(
                        sample, step, claim.pack, updated
                    )
            finally:
                stopped = jobs.close()
                # Failure can also leave a partially installed tree or an
                # outstanding FileOperation. Never advertise a warm copy then.
                reason = (
                    ""
                    if reusable and stopped
                    else (
                        "directory check required" if stopped else "writer unconfirmed"
                    )
                )
                try:
                    module.attach_scheduler(worker._scheduler)
                    try:
                        result = self.claims.finish(claim, ready=mode, reason=reason)
                    except (ConnectionError, RedisTimeout):
                        result = self.claims.finish(claim, ready=mode, reason=reason)
                    self.active_claim = None
                    if result not in {"released", "done"}:
                        raise RuntimeError(
                            f"pack {claim.pool}/{claim.pack}: {result} {reason}"
                        )
                except Exception:
                    worker._management_unresolved = True
                    raise
