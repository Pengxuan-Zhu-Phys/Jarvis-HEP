"""Worker lifecycle for an isolated Factory. Called by the management thread."""

from __future__ import annotations

from dataclasses import dataclass
import time
from uuid import uuid4

from jarvishep2.logging import get_jarvis_logger
from jarvishep2.management.general import BOARD, PERMIT, GeneralManager
from jarvishep2.queue.redis_queue import CONTROL_LOCK, INFLIGHT
from jarvishep2.runtime.worker import Worker

_log = get_jarvis_logger("factory", module="Factory.WorkerManager")

_REGISTER = """
if redis.call('GET',KEYS[1])~=ARGV[1] or redis.call('HGET',KEYS[2],'epoch')~=ARGV[2] then
  return redis.error_reply('worker controller changed')
end
local field='worker/'..ARGV[3]
local current=redis.call('HGET',KEYS[2],field) or ''
if current==ARGV[5] then return 1 end
if current~=ARGV[4] then return 0 end
if ARGV[4]=='' or (string.sub(ARGV[4],1,9)=='starting/' and ARGV[5]==string.sub(ARGV[4],10)) then
  local mode=redis.call('HGET',KEYS[2],'mode')
  if mode~='initializing' then
    if redis.call('GET',KEYS[4])~=ARGV[2] then return 0 end
    if mode~='running' and mode~='degraded' and not (mode=='paused' and ARGV[4]~='') then return 0 end
  end
end
if (ARGV[4]=='' or ARGV[5]=='') and redis.call('LLEN',KEYS[3])~=0 then return 0 end
if ARGV[5]=='' then redis.call('HDEL',KEYS[2],field)
else redis.call('HSET',KEYS[2],field,ARGV[5]) end
return 1
"""


@dataclass(frozen=True)
class Identity:
    epoch: str
    worker_id: int | str
    instance: str


# Move a revoked attempt out of the numeric slot so a replacement can start
# while the previous instance's process groups are still exiting.
_PARK = """
local owner,epoch,wid,instance,parked=unpack(ARGV)
local old='worker/'..wid
local new='worker/'..parked
if redis.call('GET',KEYS[1])~=owner or redis.call('HGET',KEYS[2],'epoch')~=epoch
   or redis.call('HGET',KEYS[2],old)~='revoked/'..instance
   or redis.call('HEXISTS',KEYS[2],new)==1 or redis.call('EXISTS',KEYS[4])==1
   then return 0 end
if redis.call('EXISTS',KEYS[3])==1 then redis.call('RENAME',KEYS[3],KEYS[4]) end
redis.call('HSET',KEYS[2],new,'revoked/'..instance)
redis.call('HDEL',KEYS[2],old)
return 1
"""


class WorkerManager:
    def __init__(self, factory, manager: GeneralManager, target: int, config: dict):
        self.factory = factory
        self.manager = manager
        self.target = target
        self.config = dict(config)
        self._active: dict[int, Identity] = {}
        self._register = factory.redis._ctrl().register_script(_REGISTER)
        self._cooldowns: dict[int, float] = {}
        self._limited = False
        self._low_since = None
        self._revision = 0

    def _transition(self, identity, previous, new):
        wid = str(identity.worker_id)
        return bool(
            self._register(
                keys=[CONTROL_LOCK, BOARD, INFLIGHT.format(worker=wid), PERMIT],
                args=[self.manager.owner, identity.epoch, wid, previous, new],
            )
        )

    def hire(self, wid: int):
        if wid not in range(self.target) or any(
            w.worker_id == wid for w in self.factory.workers
        ):
            raise ValueError("worker slot out of range or already occupied")
        if self.factory._scan_mode in {"stopping", "draining"} or self.manager.error:
            return None
        if time.monotonic() < self._cooldowns.get(wid, 0):
            return None
        identity = Identity(self.manager.epoch, wid, uuid4().hex)
        worker = Worker(wid, self.factory.redis.connection_config(), self.config)
        worker.management_instance = identity.instance
        worker.management_identity = identity
        worker.management_pools = getattr(self.factory, "_management_pools", {})
        if not self._transition(identity, "", "starting/" + identity.instance):
            return None
        try:
            self.factory._launch_worker(worker)
        except BaseException:
            if worker.pid is not None:
                # Spawn partially succeeded. Retain registration and process
                # reference so shutdown can join it under the original identity.
                self.factory.workers.append(worker)
            else:
                self._transition(identity, "starting/" + identity.instance, "")
            raise
        self.factory.workers.append(worker)
        return worker

    def is_active(self, worker):
        return self._active.get(worker.worker_id) == worker.management_identity

    def activate(self, worker):
        identity = worker.management_identity
        status = worker.startup_status() or {}
        # Initial startup requires every activation. A failed replacement
        # stays registered until process_exit drives normal retirement.
        if status.get("error") or not status.get("ready") or not worker.is_alive():
            return False
        if not self._transition(
            identity, "starting/" + identity.instance, identity.instance
        ):
            return False
        try:
            worker.confirm_activation()
        except (BrokenPipeError, ConnectionResetError):
            return False  # Exited between reporting ready and receiving activation.
        self._active[identity.worker_id] = identity
        return True

    def revoke(self, identity: Identity):
        for previous in (identity.instance, "starting/" + identity.instance):
            if self._transition(identity, previous, "revoked/" + identity.instance):
                if self._active.get(identity.worker_id) == identity:
                    del self._active[identity.worker_id]
                return True
        return False

    def retire(self, worker):
        """Call after task and resource recovery. Never join or signal a reused PID."""
        identity = worker.management_identity
        if worker.is_alive() or worker not in self.factory.workers:
            return False
        if not self._transition(identity, "revoked/" + identity.instance, ""):
            return False
        return self._retired(worker)

    def park(self, worker):
        ident = worker.management_identity
        parked = Identity(ident.epoch, "retired-" + ident.instance, ident.instance)
        if worker.is_alive() or worker not in self.factory.workers:
            raise RuntimeError("cannot park a live or unknown Worker")
        if not self.factory.redis._ctrl().eval(
            _PARK, 4, CONTROL_LOCK, BOARD, INFLIGHT.format(worker=ident.worker_id),
            INFLIGHT.format(worker=parked.worker_id), self.manager.owner, ident.epoch,
            ident.worker_id, ident.instance, parked.worker_id,
        ):
            raise RuntimeError("could not isolate revoked Worker attempt")
        self._retired(worker)
        return parked

    def forget_parked(self, parked):
        return self._transition(parked, "revoked/" + parked.instance, "")

    def _retired(self, worker):
        worker.close_startup_report()
        self.factory.workers.remove(worker)
        wid = worker.worker_id
        if self.manager.state.phase in {"stopping", "stopped"}:
            return True
        self.factory._death_times.append(time.monotonic())
        # A capped exponential backoff need not grow an unbounded exponent.
        self.factory._consecutive_failures[wid] = min(
            63, self.factory._consecutive_failures.get(wid, 0) + 1
        )
        self._cooldowns[wid] = time.monotonic() + self.factory._respawn_delay(wid)
        return True

    def healthy(self, worker):
        if self.is_active(worker):
            self.factory._watchdog._reset_cooldown_if_healthy(worker)

    def _update_limit(self):
        """Reuse the YAML death window without running the legacy recovery loop."""
        f = self.factory
        now = time.monotonic()
        count = f._death_count_in_window(now)
        _, low, high = f._fuse_thresholds()
        if not self._limited and count >= max(1, high):
            self._limited = True
            self._revision += 1
            self.manager.restrict("worker-crashes", True, revision=self._revision)
            _log.warning("Worker replacement paused -> exits=%d threshold=%d", count, high)
        if not self._limited:
            return
        if count >= max(1, low):
            self._low_since = None
            return
        if self._low_since is None:
            self._low_since = now
        if now - self._low_since >= f._pause_grace_sec:
            self._revision += 1
            self.manager.restrict("worker-crashes", False, revision=self._revision)
            _log.info("Worker crash restriction lifted -> exits=%d", count)
            self._limited = False
            self._low_since = None

    def replenish(self):
        if self.manager.state.phase not in {
            "running",
            "degraded",
        } or self.factory._scan_mode in {"draining", "stopping"}:
            return
        if self.factory._death_times or self._limited:
            self._update_limit()
        if self.manager.state.mode not in {"running", "degraded"}:
            return
        present = {w.worker_id for w in self.factory.workers}
        for wid in range(self.target):
            if wid in present:
                continue
            worker = self.hire(wid)
            if worker is not None:
                self.factory._respawn_count += 1
                _log.info("Replacement Worker %s launched -> pid=%s instance=%s",
                          wid, getattr(worker, "pid", None), getattr(worker, "management_instance", None))
