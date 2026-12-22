"""Recovery is ordered by the controller and guarded by the original instance."""

from __future__ import annotations

from dataclasses import dataclass
import os

from jarvishep2.management.general import BOARD
from jarvishep2.management.claims import _WAIT
from jarvishep2.management.workers import Identity
from jarvishep2.queue.redis_queue import CONTROL_LOCK

# Quarantine and release compare both sides of the original allocation.
# Keep enough evidence for a restart even if all Worker heartbeats disappeared.
_RECOVER = _WAIT + """
local board,key=KEYS[2],KEYS[3]
local owner,epoch,wid,instance,pack,seq,action=unpack(ARGV)
if redis.call('GET',KEYS[1])~=owner or redis.call('HGET',board,'epoch')~=epoch
   or redis.call('HGET',board,'worker/'..ARGV[8])~='revoked/'..instance then return 0 end
local field='request/'..instance
local request=redis.call('HGET',key,field)
if action=='forget' then
  if not request then return 1 end
  local req=cjson.decode(request)
  local status=req.state
  if status~='waiting' and status~='done' then return 0 end
  local n=tonumber(redis.call('HGET',key,'nreq'))
  if not n or n<1 then return 0 end
  if req.wait_uid then wait_change(req.wait_uid,-1) end
  redis.call('HDEL',key,field)
  redis.call('HINCRBY',key,'nreq',-1)
  return 1
end
local raw=redis.call('HGET',key,'slot/'..pack)
if not raw or not request then return 0 end
local slot=cjson.decode(raw)
local req=cjson.decode(request)
if slot.instance~=instance or slot.wid~=wid or slot.seq~=tonumber(seq)
    or req.seq~=slot.seq or req.pack~=pack or req.state~=slot.state then return 0 end
if action=='isolate' then
  if slot.state=='quarantined' then return 1 end
  if slot.state~='held' then return 0 end
  slot.state='quarantined'
  slot.reason='worker exit'
  req.state=slot.state
  local dirty=redis.call('HGET',key,'dirty')
  redis.call('HSET',key,'slot/'..pack,cjson.encode(slot),field,cjson.encode(req),'dirty',1)
  if slot.mode~='' then redis.call('HINCRBY',key..':busy',slot.mode,-1) end
  if dirty=='0' then redis.call('HSET',key,'dirty',0) end
  return 1
end
if action~='restore' or slot.state~='quarantined' then return 0 end
local dirty=redis.call('HGET',key,'dirty')
redis.call('LLEN',key..':free:')
req.state='done'
redis.call('HSET',key,'slot/'..pack,cjson.encode({state='free',mode='',rebuild=true}),
           field,cjson.encode(req),'dirty',1)
redis.call('RPUSH',key..':free:',pack)
if dirty=='0' then redis.call('HSET',key,'dirty',0) end
return 1
"""


@dataclass(frozen=True)
class Occupant:
    identity: Identity
    pool: str
    pack: str
    seq: int


class UnknownWriter(RuntimeError):
    """The worker died before recording whether exec succeeded."""


class Recovery:
    def __init__(self, workers, tasks, calculators):
        self.workers = workers
        self.tasks = tasks
        self.calculators = calculators
        self.script = calculators.client.register_script(_RECOVER)

    def _change(self, identity, name, action, pack="", seq=0, *, parked=None):
        cm = self.calculators
        return bool(
            self.script(
                keys=[CONTROL_LOCK, BOARD, cm.pools[name].key],
                args=[
                    cm.manager.owner,
                    identity.epoch,
                    identity.worker_id,
                    identity.instance,
                    pack,
                    seq,
                    action,
                    (parked or identity).worker_id,
                ],
            )
        )

    def isolate(self, worker):
        """Returns None for unconfirmed exit or stale report, otherwise a set of claims."""
        identity = worker.management_identity
        if worker not in self.workers.factory.workers or worker.is_alive():
            return None
        if not self.workers.revoke(identity):
            return None
        return self.inspect_revoked(identity)

    def inspect_revoked(self, identity):
        held = set()
        for name in self.calculators.pools:
            for pack, row in self.calculators.snapshot(name).items():
                if row.get("instance") != identity.instance:
                    continue
                if not self._change(identity, name, "isolate", pack, row["seq"]):
                    raise RuntimeError("recovery ownership changed")
                held.add(Occupant(identity, name, pack, row["seq"]))
        return held

    @staticmethod
    def writers_stopped(worker):
        """Observe only after exit. Never signal a PID or release on a timeout."""
        if worker.is_alive() or worker._writer_pids is None:
            return False
        return writer_pids_stopped(worker._writer_pids)

    def finish_parked(self, worker, parked, held):
        if not self.writers_stopped(worker):
            return False
        ident = worker.management_identity
        for slot in held:
            if not self._change(ident, slot.pool, "restore", slot.pack, slot.seq, parked=parked):
                raise RuntimeError("Calculator recovery ownership changed")
        for pool in self.calculators.pools:
            if not self._change(ident, pool, "forget", parked=parked):
                raise RuntimeError("Calculator recovery incomplete")
        if not self.tasks.recover(parked, writers_stopped=True) or not self.workers.forget_parked(parked):
            raise RuntimeError("revoked task recovery failed")
        return True

    def complete(self, worker, *, verified=frozenset()):
        """verified contains only claims with independent writer and directory clearance.

        The shutdown path supplies no clearance. A dead parent alone does not
        establish that descendants, FileOperation or remote writers are done.
        """
        held = self.isolate(worker)
        if held is None or not held.issubset(verified):
            return False
        identity = worker.management_identity
        for claim in held:
            if not self._change(identity, claim.pool, "restore", claim.pack, claim.seq):
                return False
        return self.finish_empty(worker)

    def finish_empty(self, worker):
        identity = worker.management_identity
        for name in self.calculators.pools:
            if not self._change(identity, name, "forget"):
                return False
        if not self.tasks.recover(identity, writers_stopped=True):
            return False
        return self.workers.retire(worker)


def writer_pids_stopped(pids):
    """Only inspect after the Worker has exited or been fenced out."""
    for index, pid in enumerate(pids):
        if not pid:
            continue
        if pid < 0:
            raise UnknownWriter("Worker exited during Calculator spawn, writer unknown")
        try:
            # FileOperation is a dedicated process. Calculator jobs own
            # sessions whose descendants may outlive the session leader.
            (os.killpg if index else os.kill)(pid, 0)
        except ProcessLookupError:
            continue
        return False
    return True
