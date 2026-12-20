"""Alternate the original and managed single-slot Worker call with deterministic file I/O."""

import json
from types import SimpleNamespace
from jarvishep2.management.calculators import CalculatorManager
from jarvishep2.management.execution import ManagedCalculator
from jarvishep2.management.general import GeneralManager, BOARD
from jarvishep2.management.workers import Identity
from jarvishep2.runtime.worker import Worker
from jarvishep2.queue.redis_queue import RedisQueue
from jarvishep2.sample import Sample
from scripts.benchmark_manager import private_redis
from scripts.benchmark_manager_control import measure


def run(client, root, candidate):
    client.flushdb()
    q = RedisQueue(client=client)
    worker = Worker(0, {}, {})
    worker._redis = q
    path = root / "value"

    def execute(info, **kwargs):
        path.write_text(worker._current_sample_uuid)
        if path.read_text() != worker._current_sample_uuid:
            raise RuntimeError("wrong output")
        return {"result": 1}

    module = SimpleNamespace(
        config={},
        should_run=lambda _: True,
        prepare_runtime=lambda _: None,
        attach_scheduler=lambda _: None,
        acquire_pack_id=lambda _: None,
        execute=execute,
    )
    worker._calculators = {"X": module}
    if candidate:
        if not q.claim_control_lock("test"):
            raise RuntimeError("lock")
        m = GeneralManager(client, "test")
        cm = CalculatorManager(
            q, m, dict(calculator_modules=[dict(name="X", path=str(root))])
        )
        cm.register()
        m.command(0, "running")
        m.tick()
        client.hset(BOARD, "worker/0", "active")
        worker.management_identity = Identity(m.epoch, 0, "active")
        worker._managed_calculators = {"X": ManagedCalculator(worker, cm.pools["X"])}
    else:
        q.register_calc_pool("X", 1)

    def call(i):
        worker._current_sample_uuid = str(i)
        worker._run_calculator_step("X", Sample(uuid=str(i)))

    call(-1)
    result = measure(client, call, 512)
    return dict(candidate=candidate, rate=512000 / result["ms"], **result)


if __name__ == "__main__":
    with private_redis() as (client, root):
        for rep in range(1, 8):
            for candidate in (False, True) if rep % 2 else (True, False):
                print(
                    json.dumps(dict(rep=rep, **run(client, root, candidate))),
                    flush=True,
                )
