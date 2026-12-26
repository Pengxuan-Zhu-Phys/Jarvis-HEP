"""Managed queue: check ownership inside the existing Redis transaction."""

from __future__ import annotations

import time
from queue import Full

from redis.exceptions import NoScriptError

from jarvishep2.logging import get_jarvis_logger
from jarvishep2.management.general import BOARD, PERMIT
from jarvishep2.management.workers import Identity
from jarvishep2.queue._redis_dispatch import (
    _CLOCK,
    _CLAIM,
    _MANAGED_CLAIM,
    _REQUEUE,
    _COUNT_CLAIM,
    DISPATCH_KEYS,
)
from jarvishep2.queue._redis_proc_board import _ATOMIC_OCCUPANCY_LUA
from jarvishep2.queue._redis_sample_buckets import _UPDATE_BUCKET
from jarvishep2.queue._redis_task_broker import _COMMIT_INFLIGHT
from jarvishep2.queue.redis_queue import (
    BUCKET_META,
    BUCKET_READY_QUEUE,
    BUCKET_STATE,
    CONTROL_LOCK,
    RedisQueue,
    _redis_text,
    TASK_QUEUE,
    SAMPLE_STATS,
    INFLIGHT_UUIDS,
)

_log = get_jarvis_logger("factory", module="Factory.TaskManager")

# Only retry/occupancy need the exact argument list (variable-length ARGV).
# The fixed-length claim/commit scripts never inspect the authorization suffix.
_GUARD = """
local expected, worker, epoch = ARGV[#ARGV],ARGV[#ARGV-1],ARGV[#ARGV-2]
local board,lock=KEYS[#KEYS],KEYS[#KEYS-1]
"""
_CLAIM_GUARD = (
    _GUARD
    + """
local fields=redis.call('HMGET',board,'owner','epoch','worker/'..worker,'mode')
local leases=redis.call('MGET',lock,KEYS[#KEYS-2])
if not fields[1] or fields[1]~=leases[1] or fields[2]~=epoch then return {'stopped'} end
if fields[3]=='starting/'..expected then return {'paused'} end
local mode=fields[4]
if fields[3]~=expected or mode=='stopped' or mode=='stopping' then return {'stopped'} end
if leases[2]~=epoch or
   (mode~='running' and mode~='degraded' and mode~='draining') then
   return {'paused'}
end
"""
)
_PUBLISH_GUARD = (
    _GUARD
    + """
local fields=redis.call('HMGET',board,'owner','epoch','worker/'..worker)
if not fields[1] or fields[1]~=redis.call('GET',lock)
  or fields[2]~=epoch or fields[3]~=expected then return 0 end
"""
)
_TRIM_AUTH = "for i=1,3 do table.remove(ARGV) end\n"
_CLAIM_KEYS = (PERMIT.encode(), CONTROL_LOCK.encode(), BOARD.encode())
_PUBLISH_KEYS = _CLAIM_KEYS[1:]

# A hot queue can transfer and count in one script. Empty queues still
# use blocking move plus guarded occupancy. Never move malformed payloads.
_FAST_CLAIM = (
    _COUNT_CLAIM
    + """
local payload=redis.call('LINDEX',KEYS[2],0)
if not payload then
    payload=redis.call('LINDEX',KEYS[1],0)
    if not payload then return {'empty'} end
    local obj=cjson.decode(payload)
    if type(obj.uuid)~='string' then return {'fallback'} end
    redis.call('LMOVE',KEYS[1],KEYS[2],'LEFT','LEFT')
    count_claim(KEYS[3],KEYS[4],obj.uuid,KEYS[2])
else
    return {'unregistered',payload}
end
return {'ok',payload}
"""
)

# Extend an existing authorized claim without waiting for a full batch. The
# caller has decoded the candidate wire bytes (JSON or msgpack). Never take a
# different point if a competing Worker won the race for the queue head.
_EXTEND = _CLOCK + _COUNT_CLAIM + """
if redis.call('LINDEX',KEYS[6],-1) ~= ARGV[2] then return {'stopped'} end
local function owned()
    return {'ok', unpack(redis.call('LRANGE',KEYS[6],0,-2))}
end
if redis.call('LLEN',KEYS[6]) > 1 then return owned() end
local admission = ARGV[1] ~= ''
if admission and (state[1] ~= ARGV[1] or state[6] == '1' or closed) then return {'paused'} end
for i=4,3+tonumber(ARGV[3])*2,2 do
    local payload,uuid=ARGV[i],ARGV[i+1]
    if redis.call('LINDEX',KEYS[5],0) ~= payload then break end
    if admission then
        local digest = redis.sha1hex(payload)
        if redis.call('HGET',KEYS[4],digest) ~= uuid then break end
        local row = redis.call('HGET',KEYS[3],uuid)
        if row then
            local credit = cjson.decode(row)
            redis.call('HSET',KEYS[3],uuid,cjson.encode({credit[1]+math.max(0,clock-credit[2])}))
        end
        redis.call('HDEL',KEYS[4],digest)
    end
    redis.call('LMOVE',KEYS[5],KEYS[6],'LEFT','LEFT')
    count_claim(KEYS[7],KEYS[8],uuid,KEYS[6])
end
return owned()
"""


class ManagedQueue(RedisQueue):
    """One role and one Worker generation per client. No Python fallback."""

    def __init__(self, config, identity: Identity, *, client=None, recovery=False):
        super().__init__(config, client=client)
        self.identity = identity
        self.recovery = recovery
        self.expected = ("revoked/" if recovery else "") + identity.instance
        self._scripts = {}
        self._wid = str(identity.worker_id)
        self._key = super()._inflight_key(self._wid)
        self._auth = (
            identity.epoch.encode(),
            self._wid.encode(),
            self.expected.encode(),
        )
        self._attempt = None
        self._held_wire = None
        self._dispatch_wait_reason = ""

    def shared_mode_busy_counts(self, name, modes):
        values = self.r.hmget(self.managed_pools[name].key + ":busy", modes)
        return {mode: int(v or 0) for mode, v in zip(modes, values)}

    def shared_mode_free_counts(self, name, modes):
        with self.r.pipeline(transaction=False) as pipe:
            for mode in modes:
                pipe.llen(self.managed_pools[name].free(mode))
            return dict(zip(modes, pipe.execute()))

    def _inflight_key(self, worker_id):
        if str(worker_id) != str(self.identity.worker_id):
            raise ValueError("wrong worker")
        return self._key

    def _run_occupancy(self, inflight_key, moved=None):
        task = super()._run_occupancy(inflight_key, moved)
        if task is not None and self._dispatch_wait_reason == "claimed":
            self._attempt = (task, task["uuid"], task.get("_retry_count"), moved)
        return task

    def _update_bucket(self, operation, *args):
        if operation != "allocate":
            return super()._update_bucket(operation, *args)
        if self.recovery or self._attempt is None:
            raise RuntimeError("bucket assignment requires a live attempt")
        _, uuid, _, raw = self._attempt
        result = self._guarded(
            _UPDATE_BUCKET, 3,
            (BUCKET_META, BUCKET_READY_QUEUE, self._key,
             "bind", BUCKET_STATE.format(id=""), uuid, raw),
            claim=False,
        )
        if result == 0:
            raise RuntimeError("bucket owner revoked")
        return result

    def _commit_task_wire(self, task):
        # Worker executes a copy. Compare the original *bytes* inside Redis,
        # even if an external sender used different JSON spacing/key ordering.
        saved = self._attempt
        if saved is not None and task is saved[0]:
            if task.get("uuid") != saved[1] or task.get("_retry_count") != saved[2]:
                raise ValueError("changed attempt identity")
            return saved[3]
        return super()._commit_task_wire(task)

    def _guarded(self, source, numkeys, values, *, claim):
        if claim and self.recovery:
            raise RuntimeError("recovery client cannot claim")
        client = self._ctrl()
        extra = _CLAIM_KEYS if claim else _PUBLISH_KEYS
        script = self._scripts.get(source)
        if script is None:
            guard = _CLAIM_GUARD if claim else _PUBLISH_GUARD
            if source in (_ATOMIC_OCCUPANCY_LUA, _REQUEUE):
                guard += _TRIM_AUTH
            script = client.register_script(
                guard + (_MANAGED_CLAIM if source == _CLAIM else source)
            )
            self._scripts[source] = script
        try:
            result = client.evalsha(
                script.sha,
                numkeys + len(extra),
                *values[:numkeys],
                *extra,
                *values[numkeys:],
                *self._auth,
            )
        except NoScriptError:
            result = script(
                keys=(*values[:numkeys], *extra),
                args=(*values[numkeys:], *self._auth),
                client=client,
            )
        if claim:
            self._dispatch_wait_reason = _redis_text(result[0])
        return result

    def _eval_ctrl(self, script, numkeys, *values):
        if script == _REQUEUE and not self.recovery:
            raise RuntimeError("only the recovery client can retry")
        if script not in (_ATOMIC_OCCUPANCY_LUA, _COMMIT_INFLIGHT, _REQUEUE):
            raise RuntimeError("unsupported managed task mutation")
        try:
            return self._guarded(
                script, numkeys, values, claim=script == _ATOMIC_OCCUPANCY_LUA
            )
        except Exception as exc:
            # The legacy adapter falls back on unknown-command errors. Never
            # allow an unguarded Python operation for a managed client.
            raise RuntimeError("managed transaction unavailable") from exc

    def _archive_full(self):
        # Only Workers can wait. Recovery retries on the next manager tick.
        if self.recovery:
            raise Full("archive budget exhausted")
        if _redis_text(self._ctrl().get(PERMIT)) != self.identity.epoch:
            raise InterruptedError("management stopped while waiting for archive space")

    def _dispatch_eval(self, source, numkeys, *values):
        if source == _CLAIM:
            return self._guarded(source, numkeys, values, claim=True)
        return super()._dispatch_eval(source, numkeys, *values)

    def pull_task_to_inflight(self, worker_id, timeout=5):
        key = self._inflight_key(worker_id)
        if self.recovery:
            raise RuntimeError("recovery client cannot claim")
        if self._dispatch_epoch is not None or (
            self._codec == "json" and self._held_wire is None
        ):
            if self._dispatch_epoch is not None:
                result = self._guarded(
                    _CLAIM,
                    8,
                    (
                        *DISPATCH_KEYS,
                        TASK_QUEUE,
                        key,
                        SAMPLE_STATS,
                        INFLIGHT_UUIDS,
                        self._dispatch_epoch,
                    ),
                    claim=True,
                )
            else:
                result = self._guarded(
                    _FAST_CLAIM,
                    4,
                    (TASK_QUEUE, key, SAMPLE_STATS, INFLIGHT_UUIDS),
                    claim=True,
                )
            if self._dispatch_wait_reason == "ok":
                task = self._decode_task_payload(result[1])
                self._attempt = (
                    task,
                    task["uuid"],
                    task.get("_retry_count"),
                    result[1],
                )
                return task
            if self._dispatch_wait_reason == "unregistered":
                return self._run_occupancy(key, result[1])
            if self._dispatch_epoch is not None or self._dispatch_wait_reason not in {
                "empty",
                "fallback",
            }:
                return None
        # BLMOVE can complete just after a pause. Leave that task tracked and
        # uncounted until its original occupancy script can authorize it.
        if self._held_wire is None:
            self._held_wire = self._blmove_to_inflight(key, timeout)
        if self._held_wire is None:
            return self.occupy_inflight_task(worker_id)
        task = self._run_occupancy(key, self._held_wire)
        if self._dispatch_wait_reason != "paused":
            self._held_wire = None
        return task

    def occupy_inflight_task(self, worker_id):
        key = self._inflight_key(worker_id)
        raw = self._ctrl().lindex(key, 0)
        return self._run_occupancy(key, raw) if raw is not None else None

    def bind_attempt(self, attempt):
        """Select the original claim for bucket operations and terminal publication."""
        self._attempt = attempt
        return attempt[0]

    def batch_attempts(self, first, limit):
        """Retain the original wire and retry identity for each individual ACK."""
        if not self._attempt or first is not self._attempt[0] or not 2 <= limit <= 64:
            raise ValueError("invalid Calculator batch claim")
        attempts = [self._attempt]
        candidates = []
        for raw in self._ctrl().lrange(TASK_QUEUE, 0, limit - 2):
            task = self._decode_task_payload(raw)
            if task.get("execution_plan") != first.get("execution_plan"):
                break
            candidates.extend((raw, task["uuid"]))
        if candidates:
            reply = self._guarded(_EXTEND, 8, (
                *DISPATCH_KEYS, TASK_QUEUE, self._key, SAMPLE_STATS, INFLIGHT_UUIDS,
                self._dispatch_epoch or "", self._attempt[3], len(candidates) // 2, *candidates,
            ), claim=True)
            if self._dispatch_wait_reason == "stopped":
                raise RuntimeError("Worker lost its Calculator batch claim")
            for raw in reversed(reply[1:]):
                task = self._decode_task_payload(raw)
                attempts.append((task, task["uuid"], task.get("_retry_count"), raw))
        return attempts


class TaskManager:
    def __init__(self, queue, config, retries):
        self.queue = queue
        self.config = config
        self.retries = retries

    def recover(self, identity, *, writers_stopped):
        """Only a revoked instance with verified writer exit can be retried."""
        if not writers_stopped:
            return False
        recovery = ManagedQueue(
            self.queue.config, identity, client=self.queue._ctrl(), recovery=True
        )
        recovery._dispatch_epoch = self.queue._dispatch_epoch
        return self._retry_attempts(recovery, str(identity.worker_id)) is not False

    def _retry_attempts(self, recovery, wid):
        """Retry exact queue attempts. None means no attempt needed requeueing."""
        from jarvishep2.runtime.worker import submit_terminal_result

        retry = []
        for raw, task in recovery.inflight_attempts(wid):
            if int(task.get("_retry_count", 0)) < self.retries:
                retry.append((raw, task))
            else:
                failed = dict(
                    uuid=task["uuid"],
                    status="Failed",
                    observables={},
                    error="worker_failure_retries_exhausted",
                )
                if "sample_index" in task:
                    failed["sample_index"] = task["sample_index"]
                if isinstance(recovery, ManagedQueue):
                    bucket = recovery._ctrl().hget(BUCKET_META, "pending/" + task["uuid"])
                    if bucket:
                        failed["bucket_id"] = int(bucket)
                    recovery._attempt = (task, task["uuid"], task.get("_retry_count"), raw)
                submit_terminal_result(
                    recovery, self.config, failed, task=task, worker_id=wid
                )
                _log.warning(
                    "Sample retries exhausted -> uuid=%s retries=%d owner=%s status=Failed",
                    task["uuid"], self.retries, wid,
                )
        if not retry:
            return None
        result = recovery.retry_inflight_tasks(wid, retry)
        if result:
            for _, task in retry:
                _log.warning(
                    "Sample requeued -> uuid=%s retry=%d/%d previous_owner=%s",
                    task["uuid"], int(task.get("_retry_count") or 0) + 1, self.retries, wid,
                )
        return result


def sampler_boundary(sampler, manager):
    """Called on the sampler thread. Pausing keeps pending feedback in Redis."""
    mode = manager.state.mode
    if mode in {"running", "degraded"}:
        # The sampler can remain inside run_distributed for hours between
        # Factory checks. This reads local state only, never Redis.
        manager.check_progress()
        return mode
    while mode in {"paused", "initializing"}:
        manager.check_progress()
        if sampler._interrupt_check and sampler._interrupt_check():
            raise KeyboardInterrupt
        time.sleep(0.02)
        mode = manager.state.mode
    if mode in {"stopping", "stopped"}:
        raise KeyboardInterrupt
    sampler._management_draining = mode == "draining"
    return mode
