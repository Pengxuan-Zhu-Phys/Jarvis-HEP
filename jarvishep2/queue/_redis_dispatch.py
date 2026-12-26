"""Atomic Worker admission and per-task archive queue delay accounting."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

DISPATCH_GATE = "hep:dispatch:gate"
DISPATCH_WAKE = "hep:dispatch:wake"
DISPATCH_WAIT = "hep:dispatch:wait"
DISPATCH_IDS = "hep:dispatch:ids"
DISPATCH_KEYS = (DISPATCH_GATE, DISPATCH_WAKE, DISPATCH_WAIT, DISPATCH_IDS)

# Redis is the shared clock for queue events. Absolute timestamps stay on Redis.
# Limit credit to the lease even if the controller never comes back to open it.
_CLOCK = """
local gate = KEYS[1]
local state = redis.call('HMGET', gate, 'owner', 'slots', 'start_us', 'until_us',
                         'credit_us', 'stopped')
local stamp = redis.call('TIME')
local now = tonumber(stamp[1]) * 1000000 + tonumber(stamp[2])
local start = tonumber(state[3]) or 0
local deadline = tonumber(state[4]) or 0
local closed = start > 0 and now < deadline
local clock = tonumber(state[5]) or 0
if start > 0 then
    clock = clock + math.max(0, math.min(now, deadline) - start)
end
local function integer(n)
    return string.format('%.0f', n)
end
"""

_WAKE = """
local function wake(list, count)
    local limit = tonumber(state[2]) or 0
    local needed = math.min(count, limit - redis.call('LLEN', list))
    for _ = 1, needed do redis.call('RPUSH', list, '1') end
end
"""

_GATE = _CLOCK + _WAKE + """
if state[1] ~= ARGV[1] or state[6] == '1' then return 0 end
local action = ARGV[2]
if action == 'close' then
    if not closed then
        redis.call('HSET', gate, 'start_us', integer(now), 'credit_us', integer(clock))
        redis.call('HINCRBY', gate, 'revision', 1)
        redis.call('DEL', KEYS[2])
    end
    redis.call('HSET', gate, 'until_us', integer(now + tonumber(ARGV[3])))
else
    redis.call('HSET', gate, 'start_us', 0, 'until_us', 0, 'credit_us', integer(clock))
    if action == 'stop' then redis.call('HSET', gate, 'stopped', 1) end
    redis.call('HINCRBY', gate, 'revision', 1)
    wake(KEYS[2], tonumber(state[2]))
end
return tonumber(redis.call('HGET', gate, 'revision'))
"""

_CLEAR = """
if redis.call('HGET', KEYS[1], 'owner') ~= ARGV[1] then return 0 end
return redis.call('DEL', unpack(KEYS))
"""

# Shared by normal enqueue and retry. Keep the normal per-point Lua unchanged.
_TRACK_WAIT = """\
    local row = redis.call('HGET', KEYS[3], uuid)
    local credit = row and cjson.decode(row)[1] or 0
    redis.call('HSET', KEYS[3], uuid, cjson.encode({credit, clock}))
    redis.call('HSET', KEYS[4], redis.sha1hex(payload), uuid)\
"""

_ENQUEUE = _CLOCK + _WAKE + """
if state[1] ~= ARGV[2] or state[6] == '1' then
    return redis.error_reply('archive admission is stopped or belongs to another run')
end
local count = (#ARGV - 2) / 2
for i = 3, #ARGV, 2 do
    local uuid, payload = ARGV[i], ARGV[i + 1]
""" + _TRACK_WAIT + """
    redis.call(ARGV[1], KEYS[5], payload)
end
redis.call('INCRBY', KEYS[6], count)
if not closed and state[6] ~= '1' then wake(KEYS[2], count) end
return count
"""

# Retry only the exact snapshot left after exhausted attempts were committed.
# ARGV = epoch (empty without admission), then (original bytes, uuid, retry bytes).
# LPUSH takes newest-to-oldest arguments so the oldest attempt runs first.
_REQUEUE = _CLOCK + _WAKE + """
local function track_wait(uuid, payload)
""" + _TRACK_WAIT + """
end
local admission = ARGV[1] ~= ''
if admission and (state[1] ~= ARGV[1] or state[6] == '1') then
    return redis.error_reply('archive admission is stopped or belongs to another run')
end
local current = redis.call('LRANGE', KEYS[7], 0, -1)
if #current ~= (#ARGV - 1) / 3 then return 0 end
local retries = {}
for i, raw in ipairs(current) do
    if raw ~= ARGV[3*i - 1] then return 0 end
    retries[i] = ARGV[3*i + 1]
end

-- Redis does not roll back script errors. Validate destinations before
-- releasing ownership, and publish all replacement payloads in one LPUSH.
redis.call('LLEN', KEYS[5])
redis.call('SCARD', KEYS[8])
redis.call('HGET', KEYS[9], 'running')
if admission then
    redis.call('LLEN', KEYS[2])
    for i, payload in ipairs(retries) do track_wait(ARGV[3*i], payload) end
end
redis.call('INCRBY', KEYS[6], #retries)
redis.call('LPUSH', KEYS[5], unpack(retries))
redis.call('DEL', KEYS[7])
redis.call('SREM', KEYS[9]..':busy', KEYS[7])
local released = 0
for i = 1, #retries do
    released = released + redis.call('SREM', KEYS[8], ARGV[3*i])
end
if released > 0 then redis.call('HINCRBY', KEYS[9], 'running', -released) end
if admission and not closed then wake(KEYS[2], #retries) end
return #retries
"""

# Registration and release use the exact wire UUID (including whitespace).
# Check the set before changing running, including on a replayed claim.
_COUNT_CLAIM = """
local function count_claim(stats, members, uuid, inflight)
    if redis.call('SISMEMBER', members, uuid) == 0 then
        redis.call('HINCRBY', stats, 'running', 1)
        redis.call('SADD', members, uuid)
        if redis.call('SADD', stats..':busy', inflight) == 1 then
            local busy = redis.call('SCARD', stats..':busy')
            if busy > tonumber(redis.call('HGET', stats..':timing', 'peak') or 0) then
                redis.call('HSET', stats..':timing', 'peak', busy)
            end
        end
    end
end
"""

_TRANSFER = """
if state[1] ~= ARGV[1] or state[6] == '1' then return {'stopped'} end
local existing = redis.call('LINDEX', KEYS[6], 0)
if existing then return {'ok', existing, 0} end
if closed then return {'paused'} end
local payload = redis.call('LMOVE', KEYS[5], KEYS[6], 'LEFT', 'LEFT')
if not payload then return {'empty'} end
local digest = redis.sha1hex(payload)
local uuid = redis.call('HGET', KEYS[4], digest)
if not uuid then return {'unregistered', payload} end
count_claim(KEYS[7], KEYS[8], uuid, KEYS[6])
redis.call('HDEL', KEYS[4], digest)
"""

_SETTLE_WAIT = """
local row = redis.call('HGET', KEYS[3], uuid)
if row then
    local credit = cjson.decode(row)
    redis.call('HSET', KEYS[3], uuid,
               cjson.encode({credit[1] + math.max(0, clock - credit[2])}))
end
return {'ok', payload}
"""

_CLAIM = _CLOCK + _COUNT_CLAIM + _TRANSFER + _SETTLE_WAIT

# Managed clients also validate a second lease and worker generation. Until
# the first gate closure, every enqueued credit is [0,0]. Removing that row
# settles it at zero (including for a future retry) without decoding JSON.
# Once the gate has ever changed, retain the exact Redis clock arithmetic.
_MANAGED_CLAIM = """
local state = redis.call('HMGET', KEYS[1], 'owner', 'revision', 'start_us', 'until_us',
                         'credit_us', 'stopped')
local fresh = state[2]=='0' and not state[3] and not state[5]
local clock = tonumber(state[5]) or 0
local closed = false
local start = tonumber(state[3]) or 0
if start > 0 then
    local stamp = redis.call('TIME')
    local now = tonumber(stamp[1])*1000000 + tonumber(stamp[2])
    local deadline = tonumber(state[4]) or 0
    closed = now < deadline
    clock = clock + math.max(0, math.min(now, deadline) - start)
end
""" + _COUNT_CLAIM + _TRANSFER + """
if fresh then
    redis.call('HDEL', KEYS[3], uuid)
    return {'ok', payload}
end
""" + _SETTLE_WAIT

_CREDITS = _CLOCK + """
if state[1] ~= ARGV[1] then return {} end
local result = {}
for i = 2, #ARGV do
    local uuid = ARGV[i]
    local row = redis.call('HGET', KEYS[2], uuid)
    local credit = 0
    if row then
        local v = cjson.decode(row)
        credit = v[1]
        if v[2] then credit = credit + math.max(0, clock - v[2]) end
    end
    result[i - 1] = integer(credit)
end
return result
"""


class _Dispatch:
    """Private RedisQueue mixin. A run opts in before spawning its Workers."""

    _dispatch_epoch: str | None = None
    _dispatch_has_paused = False
    _dispatch_wait_reason = ""
    _dispatch_revision = 0

    def _dispatch_eval(self, source: str, numkeys: int, *args: Any) -> Any:
        self._require_client()
        client = self._ctrl()
        scripts = self.__dict__.setdefault("_dispatch_scripts", {})
        script = scripts.get(source)
        if script is None:
            script = scripts[source] = client.register_script(source)
        return script(keys=args[:numkeys], args=args[numkeys:], client=client)

    def init_archive_admission(self, epoch: str, slots: int) -> None:
        with self._ctrl().pipeline(transaction=True) as pipe:
            pipe.delete(*DISPATCH_KEYS)
            pipe.hset(DISPATCH_GATE, mapping={"owner": epoch, "slots": slots, "revision": 0})
            pipe.execute()
        self._dispatch_epoch = epoch
        self._dispatch_has_paused = False
        self._dispatch_revision = 0

    def set_archive_admission(self, action: str, *, lease_sec: float = 5.0) -> bool:
        if self._dispatch_epoch is None:
            return False
        if action == "close":
            # Set before the Redis transition so a concurrently starting wait
            # either snapshots the clock or starts before the first pause.
            self._dispatch_has_paused = True
        revision = self._dispatch_eval(
            _GATE, 2, DISPATCH_GATE, DISPATCH_WAKE, self._dispatch_epoch,
            action, int(lease_sec * 1000000),
        )
        if revision:
            self._dispatch_revision = int(revision)
        return bool(revision)

    def clear_archive_admission(self) -> None:
        if self._dispatch_epoch is not None:
            self._dispatch_eval(_CLEAR, len(DISPATCH_KEYS), *DISPATCH_KEYS, self._dispatch_epoch)
            self._dispatch_epoch = None
            self._dispatch_has_paused = False

    def _enqueue_with_admission(
        self, direction: str, tasks: Sequence[Mapping[str, Any]], encoded: Sequence[str | bytes]
    ) -> int:
        from jarvishep2.queue.redis_queue import OP_COUNT, TASK_QUEUE

        args = [direction, self._dispatch_epoch]
        for task, payload in zip(tasks, encoded):
            args.extend((str(task["uuid"]), payload))
        return int(self._dispatch_eval(
            _ENQUEUE, 6, *DISPATCH_KEYS, TASK_QUEUE, OP_COUNT.format(kind="task"), *args
        ))

    def _claim_with_admission(self, inflight_key: str) -> dict[str, Any] | None:
        from jarvishep2.queue.redis_queue import INFLIGHT_UUIDS, SAMPLE_STATS, TASK_QUEUE, _redis_text

        result = self._dispatch_eval(
            _CLAIM, 8, *DISPATCH_KEYS, TASK_QUEUE, inflight_key, SAMPLE_STATS, INFLIGHT_UUIDS,
            self._dispatch_epoch,
        )
        self._dispatch_wait_reason = _redis_text(result[0])
        if self._dispatch_wait_reason == "unregistered":
            # Tasks queued before admission started have no digest mapping.
            return self._run_occupancy(inflight_key, result[1])
        return self._task_from_inflight_result(result)

    def _wait_for_admission(self) -> None:
        self._blpop(DISPATCH_WAKE, timeout=1)

    def dispatch_wait_credits(self, uuids: Sequence[str]) -> dict[str, float]:
        if not uuids or not self._dispatch_has_paused:
            return {}
        values = self._dispatch_eval(
            _CREDITS, 2, DISPATCH_GATE, DISPATCH_WAIT, self._dispatch_epoch, *uuids
        )
        return {uuid: int(value) / 1000000 for uuid, value in zip(uuids, values)}

    def _drop_dispatch_wait(self, uuids: Sequence[str]) -> None:
        if self._dispatch_epoch is not None and uuids:
            # A feedback record has already been popped. Keep delivering it
            # even if optional accounting cannot be collected at this instant.
            from jarvishep2.queue.redis_queue import _is_redis_timeout, _warn_control_timeout

            try:
                self._ctrl().hdel(DISPATCH_WAIT, *uuids)
            except Exception as exc:
                if _is_redis_timeout(exc):
                    _warn_control_timeout("drop_dispatch_wait", exc)
                else:
                    from jarvishep2.logging import get_jarvis_logger

                    get_jarvis_logger("redis").warning("dispatch cleanup failed -> %s", exc)
