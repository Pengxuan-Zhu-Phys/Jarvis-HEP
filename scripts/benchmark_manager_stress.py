"""B06/B10 resource-layer stress, using a private Redis and real file handoffs.

No user directories, no factory scheduling. A quarantined pool never receives
clearance. Each paired run uses the same independent healthy pool workload.
"""

from concurrent.futures import ThreadPoolExecutor
import argparse
import json
from pathlib import Path
import random
from statistics import median
import time
import threading
from types import SimpleNamespace
from jarvishep2.management.team import FiveManagerFactory
from jarvishep2.management.workers import WorkerManager
from jarvishep2.management.recovery import Recovery

from jarvishep2.management.calculators import CalculatorManager
from jarvishep2.management.claims import Claims
from jarvishep2.management.general import BOARD, PERMIT, GeneralManager
from jarvishep2.management.workers import Identity
from jarvishep2.queue.redis_queue import RedisQueue
from scripts.benchmark_manager import private_redis, percentile


def measure(client, root, blocked, count, workers, shared):
    client.flushdb()
    q = RedisQueue(client=client)
    if not q.claim_control_lock("test", ttl_sec=60):
        raise RuntimeError("missing lease")
    manager = GeneralManager(client, "test")
    modules = [dict(name="Fault", path=str(root / "fault"))]
    modes = ["a", "b"] if shared else [""]
    for mode in modes:
        spec = dict(name="Healthy", path=str(root / "slot-@PackID"), make_parallel=2)
        if shared:
            spec.update(
                name="Healthy." + mode,
                _mode_parent="Healthy",
                _mode_name=mode,
                _shared_mode_pack=True,
            )
        modules.append(spec)
    cm = CalculatorManager(q, manager, dict(calculator_modules=modules))
    cm.register()
    manager.command(0, "running")
    manager.tick()
    pool = cm.pools["Healthy"]
    for directory in pool.paths.values():
        Path(directory).mkdir(exist_ok=True)
    identities = [Identity(manager.epoch, i, str(i)) for i in range(workers + 1)]
    client.hset(
        BOARD, mapping={f"worker/{i.worker_id}": i.instance for i in identities}
    )
    if blocked:
        bad = Claims(client, cm.pools["Fault"], identities[-1])
        claim = bad.acquire(1)
        if bad.finish(claim, reason="independent clearance pending") != "quarantined":
            raise RuntimeError("failed to isolate")
    checks = []
    margin = []
    release = threading.Event()
    started = threading.Event()
    factory = FiveManagerFactory()
    factory.redis, factory.manager = q, manager
    factory.staff = WorkerManager(factory, manager, workers + 1, {})
    factory.recovery = Recovery(factory.staff, None, cm)
    dead = SimpleNamespace(management_identity=identities[-1], is_alive=lambda: False)
    survey = factory.recovery.inspect_revoked

    def slow(identity):
        held = survey(identity)
        started.set()
        if not release.wait(10):
            raise TimeoutError("blocked clearance")
        return held

    factory.recovery.inspect_revoked = slow

    def inspect():
        manager.check_progress()
        if blocked and factory._recover_worker(dead) is not None:
            raise RuntimeError("premature recovery")
        margin.append(client.pttl(PERMIT))
        if cm.summary("Fault")["quarantined"] != int(blocked):
            raise RuntimeError("unexpected clearance")
        if len(checks) % 2:
            cm.summary("Healthy")
        checks.append(time.monotonic())

    def exercise(identity):
        calls = Claims(client, pool, identity)
        wid = identity.worker_id
        rng = random.Random(1234 + wid)
        waits = []
        cancellations = replays = 0
        for seq in range(1, count + 1):
            mode = rng.choice(modes)
            if rng.randrange(20) == 0:
                if (
                    calls.change("cancel", seq, mode) != "done"
                    or calls.change("claim", seq, mode) != "done"
                ):
                    raise RuntimeError("late claim")
                cancellations += 1
                continue
            start = time.monotonic()
            current = calls.acquire(seq, mode=mode, affinity_wait_sec=0, timeout=5)
            waits.append(1000 * (time.monotonic() - start))
            if rng.randrange(10) == 0:
                if current != calls.change("claim", seq, mode):
                    raise RuntimeError("lost claim response")
                replays += 1
            directory = Path(pool.paths[current.pack])
            marker = directory / "busy"
            token = f"{wid}/{seq}/{mode}"
            with marker.open("x") as stream:
                stream.write(token)
            out = directory / "result"
            out.write_text(token)
            if out.read_text() != token or marker.read_text() != token:
                raise RuntimeError("overlapping writer")
            marker.unlink()
            if calls.finish(current, ready=mode) != "released":
                raise RuntimeError("release")
            if rng.randrange(10) == 0:
                if calls.finish(current, ready=mode) != "done":
                    raise RuntimeError("lost release response")
                replays += 1
        return waits, cancellations, replays

    manager.start(inspect, interval=0.02)
    if blocked and not started.wait(2):
        manager.check_progress()
        raise RuntimeError("inspection did not start")
    start = time.monotonic()
    try:
        with ThreadPoolExecutor(workers) as executor:
            results = list(executor.map(exercise, identities[:-1]))
        elapsed = time.monotonic() - start
        manager.check_progress()
    finally:
        manager.stop()
        release.set()
        if blocked:
            _, result = factory._inspections[identities[-1]]
            if len(result.result(timeout=2)) != 1:
                raise RuntimeError("missing quarantine")
    if manager.error or min(margin) <= 0 or factory._respawn_count:
        raise RuntimeError("management failure") from manager.error
    waits = [t for times, _, _ in results for t in times]
    ids = [
        pack
        for mode in ("", *pool.modes)
        for pack in client.lrange(pool.free(mode), 0, -1)
    ]
    if sorted(ids) != sorted(pool.paths) or cm.summary("Healthy")["free"] != 2:
        raise RuntimeError("missing slot")
    fields = client.hlen(pool.key)
    hints = client.llen(pool.key + ":wake")
    if fields > len(pool.paths) + 3 + workers or hints > len(pool.paths) or not checks:
        raise RuntimeError("unbounded records or stalled inspector")
    return dict(
        case="B10-shared" if shared else "B10",
        workers=workers,
        candidate=blocked,
        n=len(waits),
        rate=len(waits) / elapsed,
        elapsed=elapsed,
        p95_ms=percentile(waits, 0.95),
        p50_ms=median(waits),
        max_ms=max(waits),
        cancellations=sum(x[1] for x in results),
        replays=sum(x[2] for x in results),
        inspections=len(checks),
        min_permit_ms=min(margin),
        replacements=factory._respawn_count,
        fields=fields,
        hints=hints,
        bytes=client.memory_usage(pool.key),
        free=sorted(ids),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--count", type=int, default=256)
    args = parser.parse_args()
    with private_redis() as (client, root):
        for rep in range(args.rounds + 1):
            for shared in (False, True):
                for blocked in (False, True) if rep % 2 else (True, False):
                    result = measure(client, root, blocked, args.count, 4, shared)
                    if rep:
                        print(json.dumps(dict(rep=rep, **result)), flush=True)
