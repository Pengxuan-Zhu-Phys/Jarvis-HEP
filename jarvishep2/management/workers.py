"""Worker lifecycle for an isolated Factory. Called by the management thread."""

from __future__ import annotations

from dataclasses import dataclass
import time
from uuid import uuid4

from jarvishep2.management.general import BOARD, GeneralManager
from jarvishep2.queue.redis_queue import CONTROL_LOCK, INFLIGHT
from jarvishep2.runtime.worker import Worker

_REGISTER = """
if redis.call('GET',KEYS[1])~=ARGV[1] or redis.call('HGET',KEYS[2],'epoch')~=ARGV[2] then
  return redis.error_reply('worker controller changed')
end
local field='worker/'..ARGV[3]
local current=redis.call('HGET',KEYS[2],field) or ''
if current==ARGV[5] then return 1 end
if current~=ARGV[4] then return 0 end
if ARGV[4]=='' then
  local mode=redis.call('HGET',KEYS[2],'mode')
  if mode~='initializing' and mode~='running' and mode~='degraded' then return 0 end
end
if (ARGV[4]=='' or ARGV[5]=='') and redis.call('LLEN',KEYS[3])~=0 then return 0 end
if ARGV[5]=='' then redis.call('HDEL',KEYS[2],field)
else redis.call('HSET',KEYS[2],field,ARGV[5]) end
return 1
"""


@dataclass(frozen=True)
class Identity:
    epoch: str
    worker_id: int
    instance: str


class WorkerManager:
    def __init__(self, factory, manager: GeneralManager, target: int, config: dict):
        self.factory = factory
        self.manager = manager
        self.target = target
        self.config = dict(config)
        self._active: dict[int, Identity] = {}
        self._register = factory.redis._ctrl().register_script(_REGISTER)
        self._cooldowns: dict[int, float] = {}

    def _transition(self, identity, previous, new):
        wid = str(identity.worker_id)
        return bool(
            self._register(
                keys=[CONTROL_LOCK, BOARD, INFLIGHT.format(worker=wid)],
                args=[self.manager.owner, identity.epoch, wid, previous, new],
            )
        )

    def hire(self, wid: int):
        if wid not in range(self.target) or any(
            w.worker_id == wid for w in self.factory.workers
        ):
            raise ValueError("worker slot out of range or already occupied")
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
            self._transition(identity, "starting/" + identity.instance, "")
            raise
        self.factory.workers.append(worker)
        return worker

    def is_active(self, worker):
        return self._active.get(worker.worker_id) == worker.management_identity

    def activate(self, worker):
        identity = worker.management_identity
        status = worker.startup_status() or {}
        if status.get("error") or not worker.is_alive():
            raise RuntimeError(status.get("error") or "worker exited during startup")
        if not status.get("ready"):
            return False
        if not self._transition(
            identity, "starting/" + identity.instance, identity.instance
        ):
            return False
        worker.confirm_activation()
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
        worker.close_startup_report()
        self.factory.workers.remove(worker)
        wid = identity.worker_id
        self.factory._consecutive_failures[wid] = (
            self.factory._consecutive_failures.get(wid, 0) + 1
        )
        self._cooldowns[wid] = time.monotonic() + self.factory._respawn_delay(wid)
        return True

    def replenish(self):
        if self.manager.state.mode not in {"running", "degraded"}:
            return
        present = {w.worker_id for w in self.factory.workers}
        for wid in range(self.target):
            if wid not in present and self.hire(wid) is not None:
                self.factory._respawn_count += 1
