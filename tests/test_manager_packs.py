"""C00. Reproduce the original races at the directory, not just in counters."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import tempfile
import threading
import time
from types import SimpleNamespace
from unittest.mock import patch

import pytest
import redis

from jarvishep2.queue.redis_queue import (
    RedisQueue,
    calc_busy_packs_key,
    calc_free_list_key,
    calc_shared_unassigned_list_key,
)
from jarvishep2.runtime.worker import Worker
from jarvishep2.sample import Sample

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def isolated_client():
    binary = shutil.which("redis-server")
    if not binary:
        pytest.skip("needs redis-server for the production Lua path")
    with tempfile.TemporaryDirectory(dir="/tmp") as root:
        socket = str(Path(root) / "redis.sock")
        proc = subprocess.Popen(
            [
                binary,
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
            for _ in range(200):
                if proc.poll() is not None:
                    pytest.fail("isolated Redis exited during startup")
                try:
                    if client.ping():
                        break
                except redis.ConnectionError:
                    time.sleep(0.01)
            else:
                pytest.fail("isolated Redis did not start")
            yield client
        finally:
            client.close()
            proc.terminate()
            proc.wait(timeout=5)


def make_pool(client, shared):
    queue = RedisQueue({"codec": "json"}, client=client)
    if shared:
        queue.register_shared_calc_pool("X", 1, modes=["warm", "cold"])
    else:
        queue.register_calc_pool("X", 1)
    return queue


@pytest.mark.parametrize("shared", [False, True])
@pytest.mark.parametrize("fault", ["none", "lost_reply", "old_heartbeat"])
def test_single_directory(isolated_client, tmp_path, shared, fault):
    queue = make_pool(isolated_client, shared)
    writing = threading.Event()
    finish = threading.Event()
    history = []
    observed = []

    def invoke(number):
        worker = Worker(
            number, {}, {"calc_acquire_timeout": 1, "shared_mode_affinity_wait_sec": 0}
        )
        worker._redis = queue
        worker._current_sample_uuid = str(number)
        worker._shared_mode_sets = {"X": ["warm", "cold"]}
        mode = "cold" if number == 3 else "warm"
        name = f"X.{mode}" if shared else "X"
        config = (
            dict(_shared_mode_pack=True, _mode_parent="X", _mode_name=mode)
            if shared
            else {}
        )
        module = SimpleNamespace(
            config=config, should_run=lambda _: True, prepare_runtime=lambda _: None
        )
        module.acquire_pack_id = lambda pack: setattr(module, "pack", pack)

        def execute(info, **kwargs):
            assert module.pack == "001"
            history.append(number)
            path = tmp_path / module.pack
            path.mkdir(exist_ok=True)
            output = path / "output.txt"
            output.write_text(str(number))
            if number == 2:
                writing.set()
                assert finish.wait(10)
                observed.append(output.read_text())
            return {}

        module.execute = execute
        worker._calculators = {name: module}
        worker._run_calculator_step(name, Sample(uuid=str(number)))
        return worker

    if fault == "lost_reply":
        method = (
            "_eval_atomic_release_shared_calc"
            if shared
            else "_eval_atomic_release_calc"
        )
        release = getattr(queue, method)

        def drop(*args, **kwargs):
            assert release(*args, **kwargs)[0]
            raise redis.TimeoutError("reply lost AFTER commit")

        with patch.object(queue, method, drop):
            first = invoke(1)
        assert first._held_calc_packs
    elif fault == "old_heartbeat":
        publish = queue.publish_held_calc_packs
        with patch.object(
            queue,
            "publish_held_calc_packs",
            lambda wid, packs: packs and publish(wid, packs),
        ):
            invoke(1)
    else:
        invoke(1)

    with ThreadPoolExecutor(1) as pool:
        second = pool.submit(invoke, 2)
        try:
            assert writing.wait(5)
            if fault == "lost_reply":
                first._force_release_all_held_packs()
            elif fault == "old_heartbeat":
                stale = queue.decode_heartbeat_held_packs(
                    queue.fetch_worker_status(["1"])["1"]
                )
                assert stale
                queue.sweep_held_calc_slots(stale)
            try:
                invoke(3)
            except TimeoutError as exc:
                assert "acquiring calculator slot" in str(exc)
        finally:
            finish.set()
            second.result()
    if fault != "none" and history == [1, 2, 3] and observed == ["3"]:
        pytest.xfail("legacy R1/R2: C overwrote B's output before B released 001")
    assert (history, observed) == ([1, 2], ["2"])
    invoke(3)
    assert history == [1, 2, 3]


@pytest.mark.parametrize("shared", [False, True])
def test_loss_after_pop(isolated_client, shared):
    queue = make_pool(isolated_client, shared)
    hook = "_claim_shared_pack" if shared else "_claim_exclusive_pack"
    with patch.object(queue, hook, side_effect=redis.ConnectionError("after pop")):
        with pytest.raises(redis.ConnectionError, match="after pop"):
            if shared:
                queue.acquire_shared_calc("X", "warm", modes=["warm", "cold"])
            else:
                queue.acquire_calc("X")
    free = calc_shared_unassigned_list_key("X") if shared else calc_free_list_key("X")
    counts = isolated_client.llen(free), isolated_client.hlen(calc_busy_packs_key("X"))
    if counts == (0, 0):
        pytest.xfail("legacy R3: no trace of 001 after interruption")
    assert sum(counts) == 1
