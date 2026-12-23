"""Exclude measured admission and Calculator contention from feedback timeouts."""

from __future__ import annotations

import time
import json
from math import inf
from collections.abc import Collection


def _calculator_credits(redis, pending, started, pauses):
    # Never access Redis on the normal feedback path. Clip recorded intervals
    # to this wait window so a previous generation cannot extend its deadline.
    from jarvishep2.management.general import BOARD
    from jarvishep2.queue.redis_queue import RedisQueue

    if not isinstance(redis, RedisQueue):
        return {}
    ids = tuple(pending)
    pipe = redis._ctrl().pipeline(transaction=True)
    pipe.time()
    pipe.hmget(BOARD, ["calc_wait/" + uid for uid in ids])
    (seconds, micros), records = pipe.execute()
    # Use the Redis clock offset to intersect Calculator waits with local
    # pauses. A wait before a pause still counts, an overlapping part does not.
    now = time.monotonic()
    offset = seconds + micros / 1e6 - now
    credits = {}
    for uid, raw in zip(ids, records):
        if raw:
            credit = 0.0
            for span in json.loads(raw)["spans"]:
                start = max(started, span[0] - offset)
                end = span[1] - offset if len(span) > 1 else now
                credit += max(0, end - start)
                credit -= sum(max(0, min(end, b) - max(start, a)) for a, b in pauses)
            credits[uid] = credit
    return credits


class DispatchWait:
    """A host-side wait window shared by completion, feedback and nested waits."""

    def __init__(self, redis, timeout: float, pending: Collection[str]):
        from jarvishep2.management.general import GeneralManager

        self.redis = redis
        self.timeout = timeout
        manager = getattr(redis, "__dict__", {}).get("_general_manager")
        self.manager = manager if isinstance(manager, GeneralManager) else None
        self.restart(pending)

    def _credits(self, pending: Collection[str]) -> dict[str, float]:
        if getattr(self.redis, "_dispatch_has_paused", False) is True:
            return self.redis.dispatch_wait_credits(tuple(pending))
        return {}

    def restart(self, pending: Collection[str]) -> None:
        if self.timeout == inf:
            return  # No deadline to extend, no pause history or Redis credits needed.
        self._pause = self.manager.pause if self.manager else None
        self.started = time.monotonic()
        self._baseline = self._credits(pending)

    def timeout_error(self, logger, pending, message):
        """Report only after the last nonblocking read found no reply."""
        now = time.monotonic()
        paused = sum(b - a for a, b in self._pause.intervals(self.started, now)) if self._pause else 0
        logger.error("%s -> limit=%.3fs elapsed=%.3fs paused=%.3fs pending=%d first_uuid=%s",
                     message, self.timeout, now - self.started, paused, len(pending), next(iter(pending), None))
        return TimeoutError(message)

    def remaining(self, pending: Collection[str]) -> float:
        if self.timeout == inf:
            return inf
        now = time.monotonic()
        remaining = self.timeout - (now - self.started)
        if remaining > 0 or not pending:
            return remaining
        pauses = tuple(self._pause.intervals(self.started, now)) if self._pause else ()
        paused = sum(b - a for a, b in pauses)
        remaining += paused
        if remaining > 0:
            return remaining
        credits = self._credits(pending)
        # A running task's credit is frozen at claim. A queued peer therefore
        # cannot extend the running task's feedback budget.
        waits = _calculator_credits(self.redis, pending, self.started, pauses)
        # Archive admission also pauses the manager. Count that time once.
        extra = min(waits.get(uuid, 0.0) +
                    max(0.0, credits.get(uuid, 0.0) - self._baseline.get(uuid, 0.0) - paused)
                    for uuid in pending)
        return remaining + extra
