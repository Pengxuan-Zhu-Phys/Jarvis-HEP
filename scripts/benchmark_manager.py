"""Isolated Manager Team benchmarks. Run from the checkout with python -m scripts.benchmark_manager."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import json
import math
from pathlib import Path
import subprocess
import tempfile
import threading
import time

import redis

from jarvishep2.queue.redis_queue import (
    RedisQueue,
    calc_busy_packs_key,
    calc_free_list_key,
    calc_shared_free_list_key,
)


@contextmanager
def private_redis():
    """Never benchmark against a user database."""
    with tempfile.TemporaryDirectory(dir="/tmp") as root:
        socket = str(Path(root) / "redis.sock")
        process = subprocess.Popen(
            [
                "redis-server",
                "--port",
                "0",
                "--unixsocket",
                socket,
                "--save",
                "",
                "--appendonly",
                "no",
            ],
            cwd=root,
            stdout=subprocess.DEVNULL,
        )
        client = redis.Redis(unix_socket_path=socket, decode_responses=True)
        try:
            for _ in range(250):
                if process.poll() is not None:
                    raise RuntimeError("redis-server exited at startup")
                if Path(socket).exists() and client.ping():
                    break
                time.sleep(0.01)
            else:
                raise TimeoutError("redis-server startup")
            yield client, Path(root)
        finally:
            client.close()
            process.terminate()
            process.wait(timeout=5)


def percentile(values, p):
    return sorted(values)[math.ceil(len(values) * p) - 1]


POOL_CASES = [
    ("B01", 1, 1, 512),
    ("B01", 8, 8, 1024),
    ("B02", 8, 1, 256),
    ("B02", 16, 4, 512),
    ("B03", 3, 3, 384),
    ("B03", 3, 2, 384),
    ("B04", 4, 4, 32),
]


def pool_run(client, root, case, workers, slots, count, monitor, candidate=False):
    """Measure only the Redis pool and a checked file handoff. Threads simulate callers."""
    shared = case == "B03"
    modes = ["a", "b", "c"]
    name = "Bench"
    queue = RedisQueue({"codec": "json"}, client=client)
    queue.set_monitor_want(ch_calc=monitor, ch_sample=False, ttl_sec=300)
    if candidate:
        from jarvishep2.management.calculators import CalculatorManager
        from jarvishep2.management.general import GeneralManager, BOARD
        from jarvishep2.management.claims import Claims
        from jarvishep2.management.workers import Identity

        if not queue.claim_control_lock("bench"):
            raise RuntimeError("lock")
        gm = GeneralManager(client, "bench", ttl_ms=60000)
        module = dict(name=name, path=str(root / "@PackID"), make_parallel=slots)
        modules = [module]
        if shared:
            modules = [
                dict(
                    module,
                    name=name + "." + m,
                    _shared_mode_pack=True,
                    _mode_parent=name,
                    _mode_name=m,
                )
                for m in modes
            ]
        cm = CalculatorManager(queue, gm, dict(calculator_modules=modules))
        cm.register()
        if shared:
            for idx, m in enumerate(modes[:slots]):
                pool = cm.pools[name]
                pack = f"{idx + 1:03}"
                client.hset(
                    pool.key, "slot/" + pack, json.dumps(dict(state="free", mode=m))
                )
            cm.rebuild(name)
        gm.command(0, "running")
        gm.tick()
        callers = []
        for wid in range(workers):
            ident = Identity(gm.epoch, wid, str(wid))
            client.hset(BOARD, "worker/" + str(wid), ident.instance)
            callers.append(Claims(client, cm.pools[name], ident))
    elif shared:
        queue.register_shared_calc_pool(
            name,
            slots,
            modes=modes,
            pack_modes={f"{i + 1:03}": m for i, m in enumerate(modes[:slots])},
        )
    else:
        queue.register_calc_pool(name, slots)
    start = threading.Barrier(workers)

    def work(wid):
        mode = modes[wid % len(modes)]
        waits = []
        switched = 0
        start.wait(timeout=10)
        for idx in range(wid, count, workers):
            begin = time.perf_counter_ns()
            if candidate:
                claim = callers[wid].acquire(
                    idx + 1, mode=mode if shared else "", timeout=5, affinity_wait_sec=0
                )
                switched += int(shared and claim.previous != mode)
                pack = claim.pack
            elif shared:
                claimed = queue.acquire_shared_calc(
                    name,
                    mode,
                    modes=modes,
                    timeout=5,
                    worker_id=str(wid),
                    affinity_wait_sec=0,
                )
                if claimed is None:
                    raise TimeoutError(mode)
                pack, current = claimed
                switched += int(current != mode)
            else:
                pack = queue.acquire_calc(name, timeout=5, worker_id=str(wid))
                if not pack:
                    raise TimeoutError(wid)
            waits.append((time.perf_counter_ns() - begin) / 1e6)
            if not candidate:
                queue.publish_held_calc_packs(str(wid), {name: pack})
            path = root / f"out-{pack}"
            path.write_text(str(idx))
            if case == "B04":
                subprocess.run(["/bin/sleep", "0.05"], check=True)
            if path.read_text() != str(idx):
                raise RuntimeError(f"output mismatch for {pack}/{idx}")
            if candidate:
                if callers[wid].finish(claim, ready=claim.mode) != "released":
                    raise RuntimeError(claim)
                continue
            if shared:
                queue.release_shared_calc(name, pack, mode)
            else:
                queue.release_calc(name, pack)
            queue.publish_held_calc_packs(str(wid), {})
        return waits, switched

    stats = client.info()
    begin = time.perf_counter()
    stop = threading.Event()

    def observe():
        reads = 0
        while not stop.is_set():
            status = cm.monitor()
            if sum(status.values()) != slots:
                raise RuntimeError(status)
            reads += 1
            stop.wait(0.1)
        return reads

    with ThreadPoolExecutor(workers + 1) as executor:
        observer = executor.submit(observe) if candidate and monitor else None
        try:
            results = list(executor.map(work, range(workers)))
        finally:
            stop.set()
        reads = observer.result() if observer else 0
    elapsed = time.perf_counter() - begin
    after = client.info()
    waits = [v for values, _ in results for v in values]
    keys = (
        [calc_shared_free_list_key(name, m) for m in modes]
        if shared
        else [calc_free_list_key(name)]
    )
    if candidate:
        keys = [cm.pools[name].free(mode) for mode in ["", *cm.pools[name].modes]]
        if any(row["state"] != "free" for row in cm.snapshot(name).values()):
            raise RuntimeError("leaked claim")
    packs = [v for key in keys for v in client.lrange(key, 0, -1)]
    if sorted(packs) != [f"{i + 1:03}" for i in range(slots)] or client.hlen(
        calc_busy_packs_key(name)
    ):
        raise RuntimeError(f"pool corrupted: {packs}")
    return dict(
        case=case,
        workers=workers,
        slots=slots,
        monitor=monitor,
        observations=reads,
        n=len(waits),
        elapsed=elapsed,
        rate=count / elapsed,
        p95_ms=percentile(waits, 0.95),
        p99_ms=percentile(waits, 0.99),
        max_ms=max(waits),
        switches=sum(n for _, n in results),
        redis_commands=after["total_commands_processed"]
        - stats["total_commands_processed"]
        - 1,
        redis_cpu=sum(after[k] - stats[k] for k in ("used_cpu_sys", "used_cpu_user")),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument(
        "--observe",
        action="store_true",
        help="pair candidate with and without a 10 Hz observer",
    )
    parser.add_argument("--paired", action="store_true")
    parser.add_argument("--cases", nargs="+", default=[])
    args = parser.parse_args()
    if args.observe:
        args.paired = True
    with private_redis() as (client, root):
        for rep in range(args.rounds + 1):
            for scenario in POOL_CASES:
                if args.cases and scenario[0] not in args.cases:
                    continue
                for monitor in (False,) if args.paired else (False, True):
                    for candidate in (
                        ((False, True) if rep % 2 else (True, False))
                        if args.paired
                        else (False,)
                    ):
                        client.flushdb()
                        if args.observe:
                            result = pool_run(client, root, *scenario, candidate, True)
                            result["observed"] = result.pop("monitor")
                            result["case"] = "B05-" + scenario[0]
                        else:
                            result = pool_run(
                                client, root, *scenario, monitor, candidate
                            )
                        if rep:
                            print(
                                json.dumps(
                                    dict(rep=rep, candidate=candidate, **result)
                                ),
                                flush=True,
                            )


if __name__ == "__main__":
    main()
