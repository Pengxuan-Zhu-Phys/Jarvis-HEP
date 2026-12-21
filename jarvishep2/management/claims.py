"""One authoritative Redis record per slot. Lists are rebuildable hints."""

from __future__ import annotations

from dataclasses import dataclass
import time
import random

from jarvishep2.management.general import BOARD, PERMIT
from jarvishep2.management.calculators import Pool
from jarvishep2.management.workers import Identity
from jarvishep2.queue.redis_queue import CONTROL_LOCK, _redis_text

# Track only contention. Parallel Workflow branches share the union of their
# wait intervals. Redis supplies the clock for both endpoints and timeout reads.
_WAIT = """
local function wait_change(uid, delta)
    if not uid or uid=='' then return end
    local field='calc_wait/'..uid
    local raw=redis.call('HGET',KEYS[2],field)
    local waits=raw and cjson.decode(raw) or {n=0, spans={}}
    local stamp=redis.call('TIME')
    local now=tonumber(stamp[1])+tonumber(stamp[2])/1000000
    if waits.n==0 and delta==1 then table.insert(waits.spans,{now}) end
    waits.n=waits.n+delta
    if waits.n==0 then table.insert(waits.spans[#waits.spans],now) end
    redis.call('HSET',KEYS[2],field,cjson.encode(waits))
end
"""

# A single HSET commits the request watermark, slot, and index dirty flag.
# A lost response is retried with exactly the same generation and sequence.
_CHANGE = _WAIT + """
local key=KEYS[4]
local epoch,wid,instance,op,seq,mode,pack,ready=unpack(ARGV)
seq=tonumber(seq)
local auth=redis.call('HMGET',KEYS[2],'epoch','worker/'..wid,'owner','mode')
if auth[1]~=epoch or auth[2]~=instance or auth[3]~=redis.call('GET',KEYS[1])
    then return {'stale'} end
local n=tonumber(ARGV[9])
local nr=tonumber(redis.call('HGET',key,'nreq'))
if not nr or redis.call('HLEN',key)~=n+3+nr or redis.call('HEXISTS',key,'header')==0
    then return {'damaged'} end
local field='request/'..instance
local saved=redis.call('HGET',key,field)
local req
if saved then
  req=cjson.decode(saved)
  if seq<req.seq then return {'stale'} end
  if seq==req.seq then
    if req.mode~=mode then return {'stale'} end
    if req.state=='done' then return {'done'} end
    if req.state=='quarantined' then return {'quarantined'} end
  elseif req.state~='done' then return {'unresolved'}
  else req=nil end
else nr=nr+1 end
if not req then
  if op~='claim' and op~='cancel' then return {'stale'} end
  req={seq=seq,mode=mode,state='waiting'}
end
local function record()
  redis.call('HSET',key,field,cjson.encode(req),'nreq',nr)
end
local function commit(id,slot)
  redis.call('HSET',key,field,cjson.encode(req),'nreq',nr,
             'slot/'..id,cjson.encode(slot),'dirty',1)
end
local function read(id)
  local raw=redis.call('HGET',key,'slot/'..id)
  if raw then return cjson.decode(raw) end
end
local function free(m) return key..':free:'..m end
local dirty=redis.call('HGET',key,'dirty')
if req.state=='held' then
  local slot=read(req.pack)
  if not slot or slot.state~='held' or slot.instance~=instance or slot.seq~=seq
    or slot.mode~=mode then return {'damaged'} end
  if op=='claim' or op=='cancel' then return {'held',req.pack,slot.previous,slot.rebuild and 1 or 0} end
  if pack~=req.pack then return {'stale'} end
  if op=='isolate' then
    req.state='quarantined'
    slot.state='quarantined'
    slot.reason=ready
    commit(pack,slot)
    if mode~='' then redis.call('HINCRBY',key..':busy',mode,-1) end
    if dirty=='0' then redis.call('HSET',key,'dirty',0) end
    return {'quarantined'}
  end
  if op~='release' then return {'stale'} end
  if ready~='' and ready~=mode and ready~=slot.previous then return {'stale'} end
  redis.call('LLEN',free(ready))
  req.state='done'
  commit(pack,{state='free',mode=ready})
  redis.call('RPUSH',free(ready),pack)
  if mode~='' then redis.call('HINCRBY',key..':busy',mode,-1) end
  if redis.call('LLEN',key..':wake')<n then redis.call('RPUSH',key..':wake','1') end
  if dirty=='0' then redis.call('HSET',key,'dirty',0) end
  return {'released',mode=='' and redis.call('EXISTS',key..':contended') or 0}
end
local function leave_wait()
  if req.wait_uid then wait_change(req.wait_uid,-1) req.wait_uid=nil end
end
if op=='cancel' then leave_wait() req.state='done' record() return {'done'} end
if op~='claim' then return {'stale'} end
if dirty~='0' then return {'repair'} end
if redis.call('GET',KEYS[3])~=epoch or
    (auth[4]~='running' and auth[4]~='degraded' and auth[4]~='paused' and auth[4]~='draining')
    then return {'denied'} end
local prior=mode
local id=redis.call('LINDEX',free(prior),0)
if not id and mode~='' then
  prior=''
  id=redis.call('LINDEX',free(prior),0)
  if not id and (ARGV[10]=='1' or tonumber(redis.call('HGET',key..':busy',mode) or '0')<=0) then
    local best=0
    for i=12,#ARGV do
      local size=redis.call('LLEN',free(ARGV[i]))
      if size>best then prior=ARGV[i] best=size end
    end
    id=redis.call('LINDEX',free(prior),0)
  end
end
local list=free(prior)
if not id then
  if not saved or cjson.decode(saved).seq~=seq then
    req.wait_uid=ARGV[11]
    wait_change(req.wait_uid,1)
    record()
  end
  if mode=='' then redis.call('SET',key..':contended','1','PX',250) end
  return {'waiting'}
end
local slot=read(id)
if not slot or slot.state~='free' or slot.mode~=prior then return {'repair'} end
leave_wait()
req.pack=id
req.state='held'
commit(id,{state='held',instance=instance,wid=wid,seq=seq,mode=mode,previous=slot.mode,rebuild=slot.rebuild})
redis.call('LPOP',list)
if mode~='' then redis.call('HINCRBY',key..':busy',mode,1) end
redis.call('HSET',key,'dirty',0)
return {'held',id,slot.mode,slot.rebuild and 1 or 0}
"""


@dataclass(frozen=True)
class Claim:
    identity: Identity
    pool: str
    seq: int
    pack: str
    mode: str
    previous: str
    rebuild: bool = False


class Claims:
    def __init__(self, client, pool: Pool, identity: Identity):
        if pool.epoch != identity.epoch:
            raise ValueError("wrong pool generation")
        self.pool = pool
        self.identity = identity
        self.client = client
        self._script = client.register_script(_CHANGE)
        self._queue_until = 0.0
        self.keys = (CONTROL_LOCK, BOARD, PERMIT, pool.key)

    def change(self, op, seq, mode="", pack="", ready="", *, borrow=True, uuid=""):
        ident = self.identity
        if seq < 1 or seq >= 2**53 or mode not in (self.pool.modes or ("",)):
            raise ValueError("invalid sequence or mode")
        result = self._script(
            keys=self.keys,
            args=(
                ident.epoch,
                ident.worker_id,
                ident.instance,
                op,
                seq,
                mode,
                pack,
                ready,
                len(self.pool.paths),
                int(borrow),
                uuid,
                *self.pool.modes,
            ),
        )
        state = _redis_text(result[0])
        if state == "released" and int(result[1]):
            self._queue_until = time.monotonic() + 0.2
        if state == "held":
            pack = _redis_text(result[1])
            if pack not in self.pool.paths:
                raise RuntimeError("unknown PackID")
            return Claim(ident, self.pool.name, seq, pack, mode, _redis_text(result[2]), bool(int(result[3])))
        return state

    def finish(self, claim: Claim, *, ready="", reason=""):
        if claim.identity != self.identity or claim.pool != self.pool.name:
            return "stale"
        return self.change(
            "isolate" if reason else "release",
            claim.seq,
            claim.mode,
            claim.pack,
            reason or ready,
        )

    def acquire(self, seq, *, mode="", timeout=30, affinity_wait_sec=3.0,
                uuid="", on_wait=None, stopped=None):
        deadline = float("inf") if timeout is None else time.monotonic() + timeout
        warm_until = min(deadline, time.monotonic() + affinity_wait_sec)
        # Give workers already blocked in Redis their turn on a hot pool.
        # No PackID lives on the notification list. A lost hint only costs a recheck.
        if not mode and self._queue_until > time.monotonic() and (timeout is None or timeout > 0):
            self.client.blpop(self.pool.key + ":wake", timeout=min(0.1, timeout or 0.1))
        while True:
            if stopped and stopped():
                raise InterruptedError("Worker stopping during Calculator acquisition")
            got = self.change("claim", seq, mode, borrow=time.monotonic() >= warm_until, uuid=uuid)
            if isinstance(got, Claim):
                return got
            if got != "waiting":
                raise RuntimeError(f"Calculator {self.pool.name} claim: {got}")
            if on_wait:
                on_wait()
                on_wait = None
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                cancelled = self.change("cancel", seq, mode)
                if isinstance(cancelled, Claim):
                    # This synchronous call has not handed the claim to any writer.
                    self.finish(cancelled, ready=cancelled.previous)
                raise TimeoutError(
                    f"timed out acquiring calculator slot for {self.pool.name}"
                )
            # Only consume a hint. A delayed/dropped notification loses no slot.
            delay = min(remaining, random.uniform(0.1, 0.2))
            warm_left = warm_until - time.monotonic()
            if mode and warm_left > 0:
                delay = min(delay, warm_left)
            self.client.blpop(self.pool.key + ":wake", timeout=max(0.001, delay))
