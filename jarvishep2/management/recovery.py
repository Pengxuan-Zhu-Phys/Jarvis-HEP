"""Recovery is ordered by the controller and guarded by the original instance."""

from __future__ import annotations

from dataclasses import dataclass
import os
import signal
import time

from jarvishep2.management.general import BOARD, PERMIT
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
if slot.state~='quarantined' then return 0 end
if action=='signal' then
  if redis.call('GET',KEYS[4])~=epoch then return 0 end
  return 1
end
if action~='restore' then return 0 end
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
    """The original writer's identity cannot be verified."""


@dataclass
class OrphanGroup:
    """Created only for a dead Worker. Each physical pool has one command slot."""

    pgid: int
    birth: float
    deadline: float
    slot: int
    sent: int = 0
    witnesses: tuple = ()

    def verify(self):
        # The shell can exit on TERM while a child ignores it. Only use a
        # surviving member we actually saw in the original session.
        import psutil

        for pid, birth in ((self.pgid, self.birth), *self.witnesses):
            try:
                process = psutil.Process(pid)
                if (birth > 0 and process.create_time() == birth
                        and os.getpgid(pid) == os.getsid(pid) == self.pgid):
                    return process
            except (psutil.NoSuchProcess, psutil.AccessDenied, ProcessLookupError):
                continue
        raise UnknownWriter(f"unverified Calculator group {self.pgid}")

    def advance(self, authorize, logger, claim):
        """Never sleep in the management loop. Only absence proves exit."""
        import psutil

        if self.pgid <= 1 or self.pgid == os.getpgrp():
            raise UnknownWriter("invalid Calculator group")
        try:
            os.killpg(self.pgid, 0)
        except ProcessLookupError:
            return True
        except PermissionError:
            # macOS can report EPERM while the signalled group is exiting.
            if time.monotonic() < self.deadline:
                return False
            raise UnknownWriter(f"cannot inspect Calculator group {self.pgid}") from None
        if time.monotonic() < self.deadline:
            return False
        if self.sent == signal.SIGKILL:
            raise UnknownWriter(f"Calculator group {self.pgid} still present after SIGKILL")
        sig = signal.SIGKILL if self.sent else signal.SIGTERM
        try:
            if not self.sent:
                leader = self.verify()
                try:
                    self.witnesses = tuple(
                        (p.pid, p.create_time()) for p in leader.children(recursive=True)
                        if os.getpgid(p.pid) == os.getsid(p.pid) == self.pgid
                    )
                except (psutil.NoSuchProcess, psutil.AccessDenied, ProcessLookupError):
                    pass
            if not authorize():
                raise RuntimeError("Calculator recovery ownership changed before signal")
            self.verify()
            os.killpg(self.pgid, sig)
        except (UnknownWriter, ProcessLookupError):
            # Natural completion can race with either identity check.
            try:
                os.killpg(self.pgid, 0)
            except ProcessLookupError:
                return True
            raise
        self.sent = sig
        self.deadline = time.monotonic() + 5.0
        logger.warning("Worker %s exited, sent %s to Calculator %s/%s group %d",
                       claim.identity.instance, sig.name, claim.pool, claim.pack, self.pgid)
        return False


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
                keys=[CONTROL_LOCK, BOARD, cm.pools[name].key, PERMIT],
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

    def plan_orphans(self, worker, held, detected):
        """Run on the isolation thread, including any install-stamp I/O."""
        slots = worker._writer_pids
        if not hasattr(slots, "births"):
            return {}
        groups = {}
        by_pool = {claim.pool: claim for claim in held}
        for index, name in enumerate(worker.management_pools, 1):
            claim = by_pool.get(name)
            if claim is not None and slots[index] > 0:
                wait = self.calculators.recovery_timeout(name, claim.pack)
                groups[claim] = OrphanGroup(slots[index], slots.births[index], detected + wait, index)
        return groups

    @staticmethod
    def writers_stopped(worker):
        """Observe only after exit. Never signal a PID or release on a timeout."""
        if worker.is_alive() or worker._writer_pids is None:
            return False
        return writer_pids_stopped(worker._writer_pids)

    def finish_parked(self, worker, parked, held):
        if worker.is_alive():
            return False
        ident = worker.management_identity
        groups = getattr(worker, "_orphan_groups", None)
        if groups:
            for claim, group in list(groups.items()):
                def authorize(claim=claim):
                    return self._change(ident, claim.pool, "signal", claim.pack,
                                        claim.seq, parked=parked)

                if group.advance(authorize, self.workers.factory._logger, claim):
                    # This Worker is dead and the group is gone. Do not probe a
                    # recycled PGID while slower siblings are still draining.
                    worker._writer_pids[group.slot] = 0
                    worker._writer_pids.births[group.slot] = 0
                    del groups[claim]
        if groups:
            # Never release a sibling while FileOperation or an untracked
            # writer might still touch it. Exclude only known active groups.
            active = {group.slot for group in groups.values()}
            others = [0 if i in active else pid
                      for i, pid in enumerate(worker._writer_pids)]
            if not writer_pids_stopped(others):
                return False
        elif not self.writers_stopped(worker):
            return False
        for slot in held.difference(groups or ()):
            if not self._change(ident, slot.pool, "restore", slot.pack, slot.seq, parked=parked):
                raise RuntimeError("Calculator recovery ownership changed")
            held.remove(slot)
        if groups:
            return False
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
