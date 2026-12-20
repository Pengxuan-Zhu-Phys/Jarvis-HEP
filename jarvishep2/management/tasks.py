"""Managed queue: check ownership inside the existing Redis transaction."""

from __future__ import annotations

import time
from redis.exceptions import NoScriptError

from jarvishep2.management.general import BOARD, PERMIT
from jarvishep2.management.workers import Identity
from jarvishep2.queue._redis_dispatch import (
    _CLAIM,
    _REQUEUE,
    _COUNT_CLAIM,
    DISPATCH_KEYS,
)
from jarvishep2.queue._redis_proc_board import _ATOMIC_OCCUPANCY_LUA
from jarvishep2.queue._redis_task_broker import _COMMIT_INFLIGHT
from jarvishep2.queue.redis_queue import (
    CONTROL_LOCK,
    RedisQueue,
    _redis_text,
    TASK_QUEUE,
    SAMPLE_STATS,
    INFLIGHT_UUIDS,
)

# Pop only the extra arguments. The wrapped scripts compare the original wire
# payload, including its retry number, and continue to own stats + ACK.
_GUARD = """
local expected=table.remove(ARGV)
local worker=table.remove(ARGV)
local epoch=table.remove(ARGV)
local permit=table.remove(KEYS)
local board=table.remove(KEYS)
local lock=table.remove(KEYS)
local fields=redis.call('HMGET',board,'owner','epoch','worker/'..worker,'mode')
local valid=fields[1] and fields[1]==redis.call('GET',lock)
  and fields[2]==epoch and fields[3]==expected
"""
_CLAIM_GUARD = (
    _GUARD
    + """
if not valid and fields[2]==epoch and fields[3]=='starting/'..expected then return {'paused'} end
if not valid then return {'stopped'} end
local mode=fields[4]
if mode=='stopped' or mode=='stopping' then return {'stopped'} end
if redis.call('GET',permit)~=epoch or
   (mode~='running' and mode~='degraded' and mode~='draining') then
   return {'paused'}
end
"""
)
_PUBLISH_GUARD = _GUARD + "if not valid then return 0 end\n"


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
    count_claim(KEYS[3],KEYS[4],obj.uuid)
else
    return {'unregistered',payload}
end
return {'ok',payload}
"""
)


class ManagedQueue(RedisQueue):
    """One role and one Worker generation per client. No Python fallback."""

    def __init__(self, config, identity: Identity, *, client=None, recovery=False):
        super().__init__(config, client=client)
        self.identity = identity
        self.recovery = recovery
        self.expected = ("revoked/" if recovery else "") + identity.instance
        self._scripts = {}
        self._wid = str(identity.worker_id)
        self._auth = (identity.epoch, self._wid, self.expected)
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
        return super()._inflight_key(worker_id)

    def _guarded(self, source, numkeys, values, *, claim):
        if claim and self.recovery:
            raise RuntimeError("recovery client cannot claim")
        client = self._ctrl()
        script = self._scripts.get(source)
        if script is None:
            script = client.register_script(
                (_CLAIM_GUARD if claim else _PUBLISH_GUARD) + source
            )
            self._scripts[source] = script
        try:
            result = client.evalsha(
                script.sha,
                numkeys + 3,
                *values[:numkeys],
                CONTROL_LOCK,
                BOARD,
                PERMIT,
                *values[numkeys:],
                *self._auth,
            )
        except NoScriptError:
            result = script(
                keys=(*values[:numkeys], CONTROL_LOCK, BOARD, PERMIT),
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
                return self._decode_task_payload(result[1])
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


class TaskManager:
    def __init__(self, queue, config, retries):
        self.queue = queue
        self.config = config
        self.retries = retries

    def recover(self, identity, *, writers_stopped):
        """Only a revoked instance with verified writer exit can be retried."""
        if not writers_stopped:
            return False
        from jarvishep2.runtime.worker import submit_terminal_result

        recovery = ManagedQueue(
            self.queue.config, identity, client=self.queue._ctrl(), recovery=True
        )
        recovery._dispatch_epoch = self.queue._dispatch_epoch
        wid = str(identity.worker_id)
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
                submit_terminal_result(
                    recovery, self.config, failed, task=task, worker_id=wid
                )
        return not retry or recovery.retry_inflight_tasks(wid, retry)


def sampler_boundary(sampler, manager):
    """Called on the sampler thread. Pausing keeps pending feedback in Redis."""
    if manager.state.mode in {"running", "degraded"}:
        # The sampler can remain inside run_distributed for hours between
        # Factory checks. This reads local state only, never Redis.
        manager.check_progress()
        return
    started = time.monotonic()
    while manager.state.mode in {"paused", "initializing"}:
        manager.check_progress()
        if sampler._interrupt_check and sampler._interrupt_check():
            raise KeyboardInterrupt
        time.sleep(0.02)
    wait = getattr(sampler, "_feedback_wait", None)
    if wait is not None:
        wait.started += time.monotonic() - started
    if manager.state.mode in {"stopping", "stopped"}:
        raise KeyboardInterrupt
    sampler._management_draining = manager.state.mode == "draining"
