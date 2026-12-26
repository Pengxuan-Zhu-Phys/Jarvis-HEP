#!/usr/bin/env python3
"""Task / archive / feedback Redis lists (D25.4)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

from jarvishep2.queue import archive_budget as budget
from jarvishep2.queue._redis_sample_buckets import _ENQUEUE_BUCKET
from jarvishep2.queue.redis_queue import (
    ARCHIVE_MARKER_FIELD,
    BUCKET_META,
    BUCKET_READY_QUEUE,
    BUCKET_STATE,
    ARCHIVE_QUEUE,
    ARCHIVED_UUIDS,
    CHAIN_FEEDBACK_QUEUE_PATTERN,
    CodecError,
    FEEDBACK_QUEUE,
    OP_COUNT,
    RESULTS,
    INFLIGHT_UUIDS,
    SAMPLE_STATS,
    TASK_QUEUE,
    TaskValidationError,
    _normalize_feedback_queue_name,
    _redis_text,
    _validate_result_payload,
    _validate_task_payload,
    decode_payload,
    encode_payload,
)


# Compare the raw task, including its retry number, for both wire codecs.
# A lost reply after execution leaves no task for Watchdog to resubmit.
_COMMIT_INFLIGHT = budget.RESERVE + """
local meta, ready = KEYS[8], KEYS[9]
""" + _ENQUEUE_BUCKET + """
if not redis.call('LPOS', KEYS[1], ARGV[1]) then return 0 end
-- Redis scripts do not roll back earlier writes on a wrong-type error.
redis.call('LLEN', KEYS[2])
redis.call('SCARD', KEYS[3]..':busy')
if ARGV[8] ~= '' then redis.call('HLEN', KEYS[3]..':timing') end
if ARGV[5] ~= '' then redis.call('LLEN', KEYS[6]) end
local field = 'pending/' .. ARGV[2]
local bucket = redis.call('HGET', meta, field)
local state
if bucket then
    state = ARGV[7] .. bucket
    if bucket ~= ARGV[6] or tonumber(redis.call('HGET', state, 'active') or '0') <= 0
        then return redis.error_reply('invalid bucket assignment') end
end
local counted = redis.call('SISMEMBER', KEYS[4], ARGV[2])
local admission = reserve(KEYS[7], ARGV[4])
if admission ~= 1 then return admission end
redis.call('HINCRBY', KEYS[3], ARGV[3], 1)
if counted == 1 then
    redis.call('HINCRBY', KEYS[3], 'running', -1)
    redis.call('SREM', KEYS[4], ARGV[2])
end
redis.call('INCR', KEYS[5])
redis.call('RPUSH', KEYS[2], ARGV[4])
if ARGV[5] ~= '' then redis.call('RPUSH', KEYS[6], ARGV[5]) end
if bucket then
    redis.call('HINCRBY', state, 'active', -1)
    redis.call('HINCRBY', state, 'completed', 1)
    redis.call('HDEL', meta, field)
    enqueue(bucket, state)
end
redis.call('LREM', KEYS[1], 1, ARGV[1])
if redis.call('LLEN', KEYS[1]) == 0 then
    redis.call('SREM', KEYS[3]..':busy', KEYS[1])
end
-- Commit the timers once, under the same ownership and backpressure checks.
if ARGV[8] ~= '' then
    local timing = KEYS[3]..':timing'
    redis.call('HINCRBY', timing, 'count', 1)
    redis.call('HINCRBY', timing, 'eval_us', ARGV[8])
    redis.call('HINCRBY', timing, 'commands_us', ARGV[9])
    redis.call('HINCRBY', timing, 'covered_us', ARGV[10])
    if ARGV[3] == 'completed' then
        redis.call('HINCRBY', timing, 'ok_us', ARGV[8])
        redis.call('HINCRBY', timing, 'bin/'..ARGV[11], 1)
    end
end
-- Managed publication appends CONTROL_LOCK and BOARD after the queue keys.
if #KEYS==11 then redis.call('HDEL',KEYS[11],'calc_wait/'..ARGV[2]) end
return 1
"""


class _TaskBroker:
    """Private RedisQueue mixin (D25.4)."""

    _archive_full = None

    def push_task(self, task: Mapping[str, Any]) -> None:
        self._require_client()
        _validate_task_payload(task)
        encoded = encode_payload(dict(task), codec=self._codec)
        if self._dispatch_epoch is not None:
            self._enqueue_with_admission("RPUSH", [task], [encoded])
            return
        pipe = self.r.pipeline(transaction=True)
        pipe.rpush(TASK_QUEUE, encoded)
        pipe.incr(OP_COUNT.format(kind="task"))
        pipe.execute()

    def lpush_task(self, task: Mapping[str, Any]) -> None:
        """LPUSH onto hep:task_queue so the payload is the FIFO head."""
        self.lpush_tasks([task])

    def lpush_tasks(self, tasks: Sequence[Mapping[str, Any]]) -> int:
        """LPUSH a reclaim batch in one MULTI so BLMOVE cannot interleave.

        ``tasks`` must already be newest-to-oldest (LRANGE order). Each LPUSH
        is queued then one INCRBY, then EXEC.
        """
        self._require_client()
        encoded: list[str | bytes] = []
        for task in tasks:
            _validate_task_payload(task)
            encoded.append(encode_payload(dict(task), codec=self._codec))
        if not encoded:
            return 0
        if self._dispatch_epoch is not None:
            return self._enqueue_with_admission("LPUSH", tasks, encoded)
        pipe = self.r.pipeline(transaction=True)
        for payload in encoded:
            pipe.lpush(TASK_QUEUE, payload)
        pipe.incrby(OP_COUNT.format(kind="task"), len(encoded))
        pipe.execute()
        return len(encoded)

    def pull_task(self, timeout: int = 5) -> dict[str, Any] | None:
        self._require_client()
        raw = self._blpop(TASK_QUEUE, timeout=timeout)
        if raw is None:
            return None
        _, payload = raw
        decoded = decode_payload(payload, codec=self._codec)
        if not isinstance(decoded, dict):
            raise CodecError("task payload must decode to a dict")
        # Sample left the queue and is now in-flight on a Worker. Only the
        # stats hash moves here: the D1.1 contract is a single sample
        # op_count increment per sample, in submit_result. Backpressure
        # reads fetch_sample_stats() directly, so it needs no op bump.
        self.r.hincrby(SAMPLE_STATS, "running", 1)
        return decoded

    def drain_task_queue(self) -> int:
        """Discard all queued tasks (resume path — WP-D6.2)."""
        self._require_client()
        drained = 0
        while int(self.r.llen(TASK_QUEUE)) > 0:
            # Bypass pull_task so we do not bump SAMPLE_STATS.running for discarded work.
            raw = self._blpop(TASK_QUEUE, timeout=1)
            if raw is None:
                break
            drained += 1
        return drained

    def init_archive_budget(self, owner, *, rows=budget.MAX_ROWS, capacity=budget.MAX_BYTES):
        """Call before Worker startup, never when replacing the writer."""
        from jarvishep2.queue.redis_queue import CONTROL_LOCK
        if rows < 1 or capacity < 1:
            raise ValueError("invalid archive budget")
        with self._ctrl().pipeline() as p:
            p.watch(CONTROL_LOCK, ARCHIVE_QUEUE, budget.BUDGET)
            if (_redis_text(p.get(CONTROL_LOCK)) != owner or p.llen(ARCHIVE_QUEUE)
                    or p.exists(budget.BUDGET)):
                raise RuntimeError("unsafe archive budget reset")
            p.multi()
            p.hset(budget.BUDGET, mapping=dict(owner=owner, limit=rows, capacity=capacity,
                                               rows=0, bytes=0))
            p.execute()

    def archive_memory_snapshot(self, scan_name: str, epoch: str = "") -> dict[str, int]:
        """On-demand Redis diagnostics. Never enumerate UUIDs or scan a queue."""
        targets = {
            "queue": (ARCHIVE_QUEUE, "llen"),
            "public": (ARCHIVED_UUIDS.format(scan=scan_name), "scard"),
        }
        if epoch:
            from jarvishep2.management.delivery import keys
            pending, committed = keys(epoch)
            targets.update(pending=(pending, "llen"), committed=(committed, "scard"))
        pipe = self.r.pipeline(transaction=False)
        for key, op in targets.values():
            getattr(pipe, op)(key)
            pipe.memory_usage(key)
        pipe.hmget(budget.BUDGET, "rows", "bytes", "paused")
        values = iter(pipe.execute())
        result = {name + suffix: int(next(values) or 0)
                  for name in targets for suffix in ("_count", "_bytes")}
        for name, value in zip(("reserved_count", "reserved_bytes", "paused"), next(values)):
            result[name] = int(value or 0)
        return result

    def add_archived_uuids(self, scan_name: str, uuids: Sequence[str]) -> int:
        """Publish UUIDs only after their HDF5 batch is durable."""
        self._require_client()
        values = [str(item).strip() for item in uuids if str(item).strip()]
        if not values:
            return 0
        key = ARCHIVED_UUIDS.format(scan=str(scan_name or "scan").strip() or "scan")
        return int(self.r.sadd(key, *values))

    def remove_archived_uuids(self, scan_name: str, uuids: Sequence[str]) -> int:
        """Drop receipts the waiting process has confirmed (SREM)."""
        self._require_client()
        values = [str(item).strip() for item in uuids if str(item).strip()]
        if not values:
            return 0
        key = ARCHIVED_UUIDS.format(scan=str(scan_name or "scan").strip() or "scan")
        return int(self.r.srem(key, *values))

    def push_archive_marker(self, token: str) -> None:
        """Queue a barrier behind every result already in the archive queue.

        The Archiver flushes its batch and posts ``token`` as a receipt.
        SAMPLE_STATS does not change.
        """
        self._require_client()
        token = str(token or "").strip()
        if not token:
            raise ValueError("archive marker token must not be empty")
        encoded = encode_payload({ARCHIVE_MARKER_FIELD: token}, codec=self._codec)
        self.r.rpush(ARCHIVE_QUEUE, encoded)

    def get_archived_uuids(self, scan_name: str) -> set[str]:
        """Read the process-visible durable-archive acknowledgement cache.

        ``SMEMBERS`` of this set is O(scan size). Hot paths must use
        :meth:`missing_archived_uuids` (SISMEMBER per UUID) instead.
        """
        self._require_client()
        key = ARCHIVED_UUIDS.format(scan=str(scan_name or "scan").strip() or "scan")
        return {_redis_text(item) for item in (self.r.smembers(key) or set())}

    def missing_archived_uuids(self, scan_name: str, uuids: Sequence[str]) -> list[str]:
        """Return members of *uuids* not yet in the archive set (SISMEMBER).

        One pipeline of ``SISMEMBER`` calls — never ``SMEMBERS``. Cost is
        O(len(uuids)), which the caller must keep to the in-flight window.
        """
        self._require_client()
        values = [str(item).strip() for item in uuids if str(item).strip()]
        if not values:
            return []
        key = ARCHIVED_UUIDS.format(scan=str(scan_name or "scan").strip() or "scan")
        pipe = self.r.pipeline(transaction=False)
        for item in values:
            pipe.sismember(key, item)
        flags = pipe.execute()
        return [item for item, flag in zip(values, flags) if not flag]

    def clear_archived_uuids(self, scan_name: str) -> int:
        """Clear stale receipts before a run starts."""
        self._require_client()
        key = ARCHIVED_UUIDS.format(scan=str(scan_name or "scan").strip() or "scan")
        return int(self.r.delete(key))

    def push_many_tasks(self, tasks: list[Mapping[str, Any]]) -> None:
        if not tasks:
            return
        self._require_client()
        for task in tasks:
            _validate_task_payload(task)
        encoded = [encode_payload(dict(task), codec=self._codec) for task in tasks]
        if self._dispatch_epoch is not None:
            self._enqueue_with_admission("RPUSH", tasks, encoded)
            return
        pipe = self.r.pipeline(transaction=True)
        for item in encoded:
            pipe.rpush(TASK_QUEUE, item)
        pipe.incrby(OP_COUNT.format(kind="task"), len(tasks))
        pipe.execute()

    def submit_result(self, info: Mapping[str, Any]) -> None:
        self._require_client()
        _validate_result_payload(info)
        encoded = encode_payload(dict(info), codec=self._codec)
        status = str(info.get("status", "Completed"))
        uuid = str(info.get("uuid") or "")
        def submit(pipe):
            pipe.multi()
            pipe.rpush(ARCHIVE_QUEUE, encoded)
            pipe.hincrby(SAMPLE_STATS, "failed" if status == "Failed" else "completed", 1)
            pipe.hincrby(SAMPLE_STATS, "running", -1)
            if uuid:
                pipe.srem(INFLIGHT_UUIDS, uuid)
            pipe.incr(OP_COUNT.format(kind="sample"))
            return True

        budget.watched_publish(self.r, encoded, submit)

    def inflight_attempts(self, worker_id: str) -> list[tuple[str | bytes, dict[str, Any]]]:
        """Keep original wire bytes for compare-and-requeue, including retry numbers."""
        return [
            (raw, self._decode_task_payload(raw))
            for raw in self._ctrl().lrange(self._inflight_key(worker_id), 0, -1)
        ]

    def inflight_tasks(self, worker_id: str) -> list[dict[str, Any]]:
        return [task for _, task in self.inflight_attempts(worker_id)]

    def retry_inflight_tasks(
        self, worker_id: str, attempts: Sequence[tuple[str | bytes, dict[str, Any]]],
    ) -> bool:
        """Replace a dead Worker's retryable claims without a destructive drain."""
        from jarvishep2.queue._redis_dispatch import DISPATCH_KEYS, _REQUEUE
        from jarvishep2.queue._redis_proc_board import _lua_unavailable

        if not attempts:
            return False
        inflight = self._inflight_key(worker_id)
        op_count = OP_COUNT.format(kind="task")
        args = [self._dispatch_epoch or ""]
        for raw, task in attempts:
            retry = {**task, "_retry_count": int(task.get("_retry_count") or 0) + 1}
            _validate_task_payload(retry)
            args.extend((raw, str(task["uuid"]), encode_payload(retry, codec=self._codec)))
        try:
            return bool(self._eval_ctrl(
                _REQUEUE, 9, *DISPATCH_KEYS, TASK_QUEUE, op_count, inflight,
                INFLIGHT_UUIDS, SAMPLE_STATS, *args,
            ))
        except Exception as exc:
            if self._dispatch_epoch is not None or not _lua_unavailable(exc):
                raise

        # Test-only fakeredis without Lua. WATCH cancels a stale snapshot.
        with self._ctrl().pipeline(transaction=True) as pipe:
            pipe.watch(inflight)
            if pipe.lrange(inflight, 0, -1) != args[1::3]:
                return False
            pipe.llen(TASK_QUEUE)
            counted = {uuid for uuid in args[2::3] if pipe.sismember(INFLIGHT_UUIDS, uuid)}
            pipe.multi()
            pipe.lpush(TASK_QUEUE, *args[3::3])
            pipe.incrby(op_count, len(attempts))
            pipe.delete(inflight)
            if counted:
                pipe.srem(INFLIGHT_UUIDS, *counted)
                pipe.hincrby(SAMPLE_STATS, "running", -len(counted))
            pipe.execute()
            return True

    def _commit_task_wire(self, task):
        return encode_payload(dict(task), codec=self._codec)

    def commit_inflight_result(
        self, worker_id: str, task: Mapping[str, Any], info: Mapping[str, Any],
        feedback: Mapping[str, Any] | None, *, queue: str | None = None, timing=None,
    ) -> bool:
        """Publish a claimed attempt's result, feedback, counts and ACK together."""
        from jarvishep2.monitoring.timing import timing_args
        from jarvishep2.queue._redis_proc_board import _lua_unavailable

        self._require_client()
        _validate_result_payload(info)
        uuid = str(info["uuid"])
        if task["uuid"] != uuid or (feedback is not None and feedback.get("uuid") != uuid):
            raise TaskValidationError("inflight result/feedback UUID mismatch")
        raw = self._commit_task_wire(task)
        result = encode_payload(dict(info), codec=self._codec)
        reply = self._encode_feedback(feedback) if feedback is not None else ""
        counter = "failed" if info.get("status") == "Failed" else "completed"
        inflight = self._inflight_key(worker_id)
        destination = _normalize_feedback_queue_name(queue)
        op_count = OP_COUNT.format(kind="sample")
        try:
            return budget.publish(lambda: self._eval_ctrl(
                _COMMIT_INFLIGHT, 9, inflight, ARCHIVE_QUEUE, SAMPLE_STATS,
                INFLIGHT_UUIDS, op_count, destination, budget.BUDGET, BUCKET_META, BUCKET_READY_QUEUE,
                raw, uuid, counter, result, reply, str(info.get("bucket_id") or ""),
                BUCKET_STATE.format(id=""), *timing_args(timing),
            ), on_full=self._archive_full)
        except Exception as exc:
            if not _lua_unavailable(exc):
                raise

        # fakeredis without Lua. WATCH also detects a concurrent reclaim.
        def commit(pipe):
            pipe.watch(inflight)
            if raw not in pipe.lrange(inflight, 0, -1):
                return False
            counted = pipe.sismember(INFLIGHT_UUIDS, uuid)
            pipe.llen(ARCHIVE_QUEUE)
            if reply:
                pipe.llen(destination)
            pipe.multi()
            pipe.rpush(ARCHIVE_QUEUE, result)
            if reply:
                pipe.rpush(destination, reply)
            pipe.hincrby(SAMPLE_STATS, counter, 1)
            if counted:
                pipe.hincrby(SAMPLE_STATS, "running", -1)
                pipe.srem(INFLIGHT_UUIDS, uuid)
            pipe.incr(op_count)
            pipe.lrem(inflight, 1, raw)
            return True

        return budget.watched_publish(self._ctrl(), result, commit)

    def publish_feedback(
        self,
        info: Mapping[str, Any],
        *,
        queue: str | None = None,
    ) -> None:
        """Push a flat sampler barrier record (D13.8).

        Expected shape::

            {"uuid": str, "logL": float|str, ...optional flat fields}

        Nested ``observables`` / sample ``status`` are not part of the contract;
        if a legacy caller still passes them they are dropped (not re-nested).
        Finite samplers send ``{uuid, sample_index, terminal_status}`` instead
        of a likelihood projection; those identity/terminal fields are retained.

        ``queue`` selects the Redis list (default ``hep:feedback``). Independent
        MCMC chains may use ``hep:feedback:chain:{id}`` while still sharing the
        single task queue.
        """
        self._require_client()
        self.r.rpush(_normalize_feedback_queue_name(queue), self._encode_feedback(info))

    def _encode_feedback(self, info: Mapping[str, Any]) -> str | bytes:
        from jarvishep2.feedback_return import (
            LIKELIHOOD_FEEDBACK_VERSION,
            WIRE_LOGL_KEY,
            encode_feedback_float,
            extract_logl_total,
            normalize_feedback_record,
        )

        raw = dict(info or {})
        # Accept already-flat records or legacy nested bags from older tests.
        if "observables" in raw or (
            WIRE_LOGL_KEY not in raw and "LogL" in dict(raw.get("observables") or {})
        ):
            payload = normalize_feedback_record(raw)
        else:
            payload = {
                key: value
                for key, value in raw.items()
                if key not in {"status", "observables"}
            }
            payload["uuid"] = str(raw.get("uuid") or payload.get("uuid") or "")
            if WIRE_LOGL_KEY not in payload and "LogL" in raw:
                payload[WIRE_LOGL_KEY] = raw["LogL"]
            if WIRE_LOGL_KEY not in payload:
                nested = raw.get("observables")
                if isinstance(nested, Mapping):
                    logl = extract_logl_total(nested)
                    if logl is not None:
                        payload[WIRE_LOGL_KEY] = logl
        if not payload.get("uuid"):
            raise TaskValidationError("feedback payload requires uuid")
        # Encode non-finite floats for JSON codecs.
        if WIRE_LOGL_KEY in payload and not payload.get(LIKELIHOOD_FEEDBACK_VERSION):
            try:
                payload[WIRE_LOGL_KEY] = encode_feedback_float(
                    float(payload[WIRE_LOGL_KEY])
                )
            except (TypeError, ValueError):
                from jarvishep2.feedback_return import decode_feedback_float

                payload[WIRE_LOGL_KEY] = encode_feedback_float(
                    decode_feedback_float(payload[WIRE_LOGL_KEY])
                )
        return encode_payload(payload, codec=self._codec)

    def pull_feedback(
        self,
        timeout: int = 1,
        *,
        queues: Sequence[str] | None = None,
        block: bool = True,
    ) -> dict[str, Any] | None:
        """Pop from the first ready feedback list, optionally without waiting.

        When ``queues`` is omitted, pops from the default ``hep:feedback``.
        When several keys are given, Redis returns the first non-empty list
        (MCMC async control uses this to wait on any ready chain shard).
        """
        self._require_client()
        keys = [
            _normalize_feedback_queue_name(key)
            for key in (list(queues) if queues is not None else [FEEDBACK_QUEUE])
        ]
        # Preserve order, drop duplicates (BLPOP rejects empty key lists).
        seen: set[str] = set()
        unique_keys: list[str] = []
        for key in keys:
            if key not in seen:
                seen.add(key)
                unique_keys.append(key)
        if not unique_keys:
            unique_keys = [FEEDBACK_QUEUE]
        if block:
            if len(unique_keys) == 1:
                raw = self._blpop(unique_keys[0], timeout=timeout)
            else:
                raw = self._blpop_many(unique_keys, timeout=float(timeout))
            if raw is None:
                return None
            _, payload = raw
        else:
            # BLPOP with a zero timeout would wait forever.
            for key in unique_keys:
                payload = self.r.lpop(key)
                if payload is not None:
                    break
            else:
                return None
        decoded = decode_payload(payload, codec=self._codec)
        if not isinstance(decoded, dict):
            raise CodecError("feedback payload must decode to a dict")
        from jarvishep2.feedback_return import normalize_feedback_record

        record = normalize_feedback_record(decoded)
        if self._dispatch_epoch is not None:
            self._drop_dispatch_wait([str(record["uuid"])])
        return record

    def poll_feedback_batch(self, limit: int) -> list[dict[str, Any]]:
        """Receive a bounded feedback batch in one nonblocking round trip."""
        self._require_client()
        payloads = self.r.lpop(FEEDBACK_QUEUE, count=max(1, int(limit))) or []
        from jarvishep2.feedback_return import normalize_feedback_record

        records = []
        for payload in payloads:
            decoded = decode_payload(payload, codec=self._codec)
            if not isinstance(decoded, dict):
                raise CodecError("feedback payload must decode to a dict")
            records.append(normalize_feedback_record(decoded))
        if self._dispatch_epoch is not None:
            self._drop_dispatch_wait([str(record["uuid"]) for record in records])
        return records

    def list_feedback_queue_keys(self) -> list[str]:
        """Default feedback list plus any live per-chain shards."""
        self._require_client()
        keys: list[str] = [FEEDBACK_QUEUE]
        try:
            for key in self.r.scan_iter(match=CHAIN_FEEDBACK_QUEUE_PATTERN):
                text = key.decode() if isinstance(key, (bytes, bytearray)) else str(key)
                if text and text not in keys:
                    keys.append(text)
        except Exception:
            pass
        return keys

    def drain_feedback_queue(self) -> int:
        """Discard all queued feedback records (resume path).

        Drains the default list and any ``hep:feedback:chain:*`` shards so a
        crash-era independent-chain run cannot leak stale feedback after resume.
        """
        self._require_client()
        drained = 0
        for key in self.list_feedback_queue_keys():
            while int(self.r.llen(key) or 0) > 0:
                item = self.pull_feedback(timeout=1, queues=[key])
                if item is None:
                    break
                drained += 1
        return drained

    def pull_result(self, timeout: int = 1, *, block: bool = True, charge=None) -> dict[str, Any] | None:
        self._require_client()
        if block:
            raw = self._blpop(ARCHIVE_QUEUE, timeout=timeout)
            payload = None if raw is None else raw[1]
        else:
            payload = self.r.lpop(ARCHIVE_QUEUE)
        if payload is None:
            return None
        decoded = decode_payload(payload, codec=self._codec)
        if not isinstance(decoded, dict):
            raise CodecError("result payload must decode to a dict")
        if charge is not None and not decoded.get(ARCHIVE_MARKER_FIELD):
            charge(budget.wire_size(payload))
        return decoded

    def store_result_hash(self, uuid: str, info: Mapping[str, Any]) -> None:
        """Optional per-uuid result hash for debug/sync handoff."""
        self._require_client()
        _validate_result_payload(info)
        key = RESULTS.format(uuid=uuid)
        encoded = encode_payload(dict(info), codec=self._codec)
        self.r.hset(key, mapping={"payload": encoded})
