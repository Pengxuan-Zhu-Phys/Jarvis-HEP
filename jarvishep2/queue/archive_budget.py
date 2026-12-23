"""Bound encoded result payloads from publication through durable batch ACK."""

import time

BUDGET = "hep:archive:budget"
MAX_ROWS = 8192
MAX_BYTES = 64 * 1024 * 1024

# Called in the existing claim/commit transaction, before any destructive change.
# -1 is a retry without publishing feedback or consuming the claimed task.
RESERVE = """
local function reserve(key, payload)
    local b = redis.call('HMGET',key,'limit','capacity','rows','bytes','paused')
    if not b[1] then return 1 end
    local rows, size = tonumber(b[3]), tonumber(b[4])
    if #payload > tonumber(b[2]) then return -2 end
    if b[5]=='1' or rows >= tonumber(b[1]) or size+#payload > tonumber(b[2]) then
        redis.call('HSET',key,'paused',1)
        return -1
    end
    redis.call('HSET',key,'rows',rows+1,'bytes',size+#payload)
    return 1
end
"""

RELEASE = """
local function release(key, n, bytes)
    local b = redis.call('HMGET',key,'limit','capacity','rows','bytes')
    if not b[1] then return end
    local rows, size = tonumber(b[3])-n, tonumber(b[4])-bytes
    if rows < 0 or size < 0 then error('archive accounting mismatch') end
    redis.call('HSET',key,'rows',rows,'bytes',size)
    if rows <= tonumber(b[1])/2 and size <= tonumber(b[2])/2 then
        redis.call('HDEL',key,'paused')
    end
end
"""


def wire_size(raw):
    return len(raw.encode("utf8") if isinstance(raw, str) else raw)


def publish(attempt, *, timeout=60, on_full=None):
    """Back off only when full. Every retry repeats the ownership checks."""
    result = attempt()
    if result == -1:
        deadline = time.monotonic() + timeout
        delay = 0.005
        while result == -1:
            if on_full is not None:
                on_full()
            elif time.monotonic() >= deadline:
                raise TimeoutError("archive budget exhausted, result not published")
            time.sleep(delay)
            delay = min(0.25, delay * 2)
            result = attempt()
    if result == -2:
        raise ValueError("single result exceeds archive byte budget")
    return bool(result)


def watched_publish(client, payload, callback):
    """WATCH equivalent for legacy Redis adapters without scripting."""
    from redis.exceptions import WatchError

    def attempt():
        try:
            with client.pipeline() as pipe:
                pipe.watch(BUDGET)
                limit, cap, rows, size, paused = pipe.hmget(
                    BUDGET, "limit", "capacity", "rows", "bytes", "paused")
                if limit is not None:
                    if wire_size(payload) > int(cap):
                        return -2
                    if paused or int(rows) >= int(limit) or int(size) + wire_size(payload) > int(cap):
                        return -1
                if not callback(pipe):
                    return 0
                if limit is not None:
                    pipe.hincrby(BUDGET, "rows", 1)
                    pipe.hincrby(BUDGET, "bytes", wire_size(payload))
                pipe.execute()
                return 1
        except WatchError:
            return -1

    return publish(attempt)


def release_batch(client, owner, count, size):
    from redis.exceptions import WatchError
    from jarvishep2.queue._redis_proc_board import _lua_unavailable
    from jarvishep2.queue.redis_queue import _redis_text

    try:
        client.eval(RELEASE + """
if redis.call('HGET',KEYS[1],'owner')~=ARGV[1] then
    return redis.error_reply('stale archive budget')
end
release(KEYS[1],tonumber(ARGV[2]),tonumber(ARGV[3]))
return 1
""", 1, BUDGET, owner, count, size)
        return
    except Exception as exc:
        if not _lua_unavailable(exc):
            raise
    while True:
        try:
            with client.pipeline() as pipe:
                pipe.watch(BUDGET)
                observed, rows, used = pipe.hmget(BUDGET, "owner", "rows", "bytes")
                if _redis_text(observed) != owner or int(rows) < count or int(used) < size:
                    raise RuntimeError("archive accounting mismatch")
                pipe.multi()
                pipe.hincrby(BUDGET, "rows", -count)
                pipe.hincrby(BUDGET, "bytes", -size)
                pipe.execute()
                return
        except WatchError:
            continue
