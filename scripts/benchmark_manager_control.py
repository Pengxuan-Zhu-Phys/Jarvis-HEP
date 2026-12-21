"""B08/B09 isolated control costs. Redis INFO counts include Lua subcommands."""

from __future__ import annotations

import argparse
import json
import time
from types import SimpleNamespace

from jarvishep2.runtime.archive_backpressure import ArchiveWatermarks
from jarvishep2.runtime.factory import TaskFactory
from jarvishep2.queue.redis_queue import RedisQueue
from scripts.benchmark_manager import private_redis, percentile


def measure(client, fn, count):
    initial = client.info()
    times = []
    for i in range(count):
        t = time.perf_counter()
        fn(i)
        times.append(1000 * (time.perf_counter() - t))
    final = client.info()
    return dict(
        n=count,
        ms=sum(times),
        p99_ms=percentile(times, 0.99),
        commands=final["total_commands_processed"]
        - initial["total_commands_processed"]
        - 1,
        # INFO itself sends its own report. This byte delta includes that fixed overhead.
        bytes_out=final["total_net_output_bytes"] - initial["total_net_output_bytes"],
    )


def inspect(client, n, monitor, candidate=False):
    queue = RedisQueue(client=client)
    factory = TaskFactory()
    factory.redis = queue
    factory.workers = [
        SimpleNamespace(
            worker_id=i,
            name=str(i),
            is_alive=lambda: True,
            pid=1000000 + i,
            _spawned_at=time.time(),
        )
        for i in range(n)
    ]
    for i in range(n):
        queue.push_task(dict(uuid=str(i), u_coords=[0.2, 0.7]))
        task = queue.pull_task_to_inflight(str(i))
        queue.heartbeat(
            str(i),
            status="busy",
            current_sample=str(i),
            pid=1000000 + i,
            ts=time.time(),
        )
        if task["uuid"] != str(i):
            raise AssertionError(task)

    if candidate:
        from jarvishep2.management.general import GeneralManager

        if not queue.claim_control_lock("bench"):
            raise RuntimeError("control lock unavailable")
        manager = GeneralManager(client, "bench")
        manager.command(0, "running")

    def tick(i):
        if candidate:
            factory._watchdog.inspect_workers(report=manager.report)
            manager.tick()
        else:
            factory._watchdog.inspect_workers(report=lambda *_a, **_k: None)
        if monitor:
            factory._monitor.collect_latest_status()

    tick(-1)
    report = measure(client, tick, 100)
    return dict(case="B08", candidate=candidate, workers=n, monitor=monitor, **report)


def dispatch(client, enabled):
    queue = RedisQueue(client=client)
    if enabled:
        queue.init_archive_admission("bench", 1)
    queue.lpush_tasks([dict(uuid=str(i), u_coords=[0.1]) for i in reversed(range(512))])
    # Drive the production high/low watermark policy with a synthetic stalled writer.
    policy = ArchiveWatermarks(10.0, 3.0)
    pauses = []
    for idx, outstanding in enumerate((1, 16, 16, 16, 1, 1, 1)):
        state = policy.observe(
            idx * 2.5,
            dict(
                pack_owner="bench",
                ready_buckets=str(outstanding),
                pack_progress=str(idx),
            ),
        )
        pauses.append(state)
        if enabled:
            if not queue.set_archive_admission("close" if state else "open"):
                raise RuntimeError("gate update failed")
            if state and queue.pull_task_to_inflight("0", timeout=1) is not None:
                raise RuntimeError("paused admission returned a task")
    if not any(pauses) or pauses[-1]:
        raise RuntimeError(pauses)

    def cycle(i):
        task = queue.pull_task_to_inflight("0", timeout=1)
        if (
            not task
            or task["uuid"] != str(i)
            or not queue.ack_inflight_task("0", str(i))
        ):
            raise RuntimeError(task)

    return dict(case="B09", admission=enabled, **measure(client, cycle, 512))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--paired", action="store_true")
    args = parser.parse_args()
    with private_redis() as (client, _):
        for rep in range(args.rounds + 1):
            for runner, values in (
                (inspect, [(n, mon) for n in (1, 8, 32) for mon in (False, True)]),
                (dispatch, [(False,), (True,)]),
            ):
                for scenario in values:
                    variants = [()]
                    if args.paired:
                        if runner != inspect:
                            continue
                        variants = (
                            [(True,), (False,)] if rep % 2 else [(False,), (True,)]
                        )
                    for variant in variants:
                        client.flushdb()  # private temporary Redis process, no network listener
                        result = runner(client, *scenario, *variant)
                        if rep:
                            print(json.dumps(dict(rep=rep, **result)), flush=True)
