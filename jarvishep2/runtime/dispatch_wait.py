"""Exclude measured admission and Calculator contention from feedback timeouts."""

from __future__ import annotations

import time
import json
from collections.abc import Collection


def _calculator_credits(redis, pending, elapsed):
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
    now = seconds + micros / 1e6
    credits = {}
    for uid, raw in zip(ids, records):
        if raw:
            credits[uid] = sum(
                max(0, (span[1] if len(span) > 1 else now) - max(span[0], now - elapsed))
                for span in json.loads(raw)["spans"]
            )
    return credits


class DispatchWait:
    """A host-side wait window shared by completion, feedback and nested waits."""

    def __init__(self, redis, timeout: float, pending: Collection[str]):
        self.redis = redis
        self.timeout = timeout
        self.restart(pending)

    def _credits(self, pending: Collection[str]) -> dict[str, float]:
        if getattr(self.redis, "_dispatch_has_paused", False) is True:
            return self.redis.dispatch_wait_credits(tuple(pending))
        return {}

    def restart(self, pending: Collection[str]) -> None:
        self.started = time.monotonic()
        self._baseline = self._credits(pending)

    def remaining(self, pending: Collection[str]) -> float:
        remaining = self.timeout - (time.monotonic() - self.started)
        if remaining > 0 or not pending:
            return remaining
        credits = self._credits(pending)
        # A running task's credit is frozen at claim. A queued peer therefore
        # cannot extend the running task's feedback budget.
        waits = _calculator_credits(self.redis, pending, self.timeout - remaining)
        extra = min(waits.get(uuid, 0.0) +
                    max(0.0, credits.get(uuid, 0.0) - self._baseline.get(uuid, 0.0))
                    for uuid in pending)
        return remaining + extra
