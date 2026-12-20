"""Pair the real B07/B09 queue paths without process startup or physics."""

from __future__ import annotations

import argparse
import json
import time
from scripts.benchmark_manager import private_redis
from scripts.benchmark_manager_control import measure
from jarvishep2.management.general import BOARD, GeneralManager
from jarvishep2.management.tasks import ManagedQueue
from jarvishep2.management.workers import Identity
from jarvishep2.queue.redis_queue import RedisQueue, ARCHIVE_QUEUE


def run(client, candidate, admission, count=1024, *, timings=False):
    client.flushdb()
    q = RedisQueue(client=client)
    if not q.claim_control_lock("test"):
        raise RuntimeError("lock")
    m = GeneralManager(client, "test", ttl_ms=60000)
    m.command(0, "running")
    m.tick()
    identity = Identity(m.epoch, 0, "worker")
    client.hset(BOARD, "worker/0", identity.instance)
    worker = ManagedQueue({}, identity, client=client) if candidate else q
    if admission:
        q.init_archive_admission("bench", 1)
        worker._dispatch_epoch = "bench"
    q.lpush_tasks(
        [dict(uuid=str(i), u_coords=[0.1]) for i in reversed(range(count + 1))]
    )

    claim_ns = commit_ns = 0

    def cycle(i):
        nonlocal claim_ns, commit_ns
        if timings:
            start = time.perf_counter_ns()
        task = worker.pull_task_to_inflight("0", timeout=1)
        if timings:
            middle = time.perf_counter_ns()
        uid = str(i + 1)
        if not task or task["uuid"] != uid:
            raise RuntimeError(task)
        if not worker.commit_inflight_result(
            "0",
            task,
            dict(uuid=uid, status="Completed", observables={}),
            dict(uuid=uid),
        ):
            raise RuntimeError(uid)
        if timings and i >= 0:
            claim_ns += middle - start
            commit_ns += time.perf_counter_ns() - middle

    cycle(-1)
    result = measure(client, cycle, count)
    if timings:
        result.update(
            claim_us=claim_ns / count / 1000, commit_us=commit_ns / count / 1000
        )
    if client.llen(ARCHIVE_QUEUE) != count + 1 or q.inflight_tasks("0"):
        raise RuntimeError("incomplete handoff")
    return dict(
        admission=admission,
        candidate=candidate,
        rate=count * 1000 / result["ms"],
        **result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--timings", action="store_true")
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--count", type=int, default=1024)
    args = parser.parse_args()
    with private_redis() as (client, _):
        for rep in range(1, args.rounds + 1):
            for admission in (False, True):
                for candidate in (True, False) if rep % 2 else (False, True):
                    print(
                        json.dumps(
                            dict(
                                rep=rep,
                                **run(
                                    client,
                                    candidate,
                                    admission,
                                    args.count,
                                    timings=args.timings,
                                ),
                            )
                        ),
                        flush=True,
                    )
