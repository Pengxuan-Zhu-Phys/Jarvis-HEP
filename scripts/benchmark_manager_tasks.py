"""Pair the real B07/B09 queue paths without process startup or physics."""

from __future__ import annotations

import json
from scripts.benchmark_manager import private_redis
from scripts.benchmark_manager_control import measure
from jarvishep2.management.general import BOARD, GeneralManager
from jarvishep2.management.tasks import ManagedQueue
from jarvishep2.management.workers import Identity
from jarvishep2.queue.redis_queue import RedisQueue, ARCHIVE_QUEUE


def run(client, candidate, admission, count=1024):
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

    def cycle(i):
        task = worker.pull_task_to_inflight("0", timeout=1)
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

    cycle(-1)
    result = measure(client, cycle, count)
    if client.llen(ARCHIVE_QUEUE) != count + 1 or q.inflight_tasks("0"):
        raise RuntimeError("incomplete handoff")
    return dict(
        admission=admission,
        candidate=candidate,
        rate=count * 1000 / result["ms"],
        **result,
    )


if __name__ == "__main__":
    with private_redis() as (client, _):
        for rep in range(1, 8):
            for admission in (False, True):
                for candidate in (True, False) if rep % 2 else (False, True):
                    print(
                        json.dumps(dict(rep=rep, **run(client, candidate, admission))),
                        flush=True,
                    )
