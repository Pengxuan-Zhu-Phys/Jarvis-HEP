"""Calculator resource lifetimes and barriers between samples."""

import asyncio
from concurrent.futures import ThreadPoolExecutor, TimeoutError
from contextvars import ContextVar
import threading
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from jarvishep2.io_portal import (
    PortalLoops, _run_coro_sync, build_io_context, read_io_output_sync, write_io_input_sync,
)
from jarvishep2.runtime.sample_executor import SampleExecutor
from jarvishep2.sample import ExecutionStep


@pytest.fixture
def loops():
    cache = PortalLoops()
    yield cache
    cache.close()


def test_real_json_adapters_share_loop_and_read_fresh_files(tmp_path, loops, monkeypatch):
    created = []
    new = asyncio.new_event_loop

    def factory():
        loop = new()
        created.append(loop)
        return loop

    monkeypatch.setattr(asyncio, "new_event_loop", factory)
    path = str(tmp_path / "io.json")
    for x in (2, 3):
        context = build_io_context(sample_info={"uuid": str(x), "save_dir": str(tmp_path)},
                                   module="Unit", runtime_values={"x": x})
        write_io_input_sync(
            {"type": "JSON", "name": "in", "actions": [
                {"type": "Dump", "variables": [{"name": "z", "expression": "x * 2"}]}]},
            {"x": x}, context=context, path=path, loops=loops,
        )
        out = read_io_output_sync(
            {"type": "JSON", "name": "out", "variables": [{"name": "z", "entry": "z"}]},
            context=context, path=path, loops=loops,
        )
        assert out["z"] == 2 * x
    assert len(created) == 1
    loops.close()
    assert created[0].is_closed()


@pytest.mark.parametrize("fail", [False, True])
def test_background_task_and_timer_are_discarded_before_return(loops, fail):
    seen = []
    cancelled = threading.Event()

    async def unfinished():
        try:
            await asyncio.sleep(30)
        finally:
            cancelled.set()

    async def adapter():
        loop = asyncio.get_running_loop()
        seen.append(loop)
        loop.call_later(10, pytest.fail, "late write")
        asyncio.create_task(unfinished())
        await asyncio.sleep(0)
        if fail:
            raise ValueError("adapter failure")

    if fail:
        with pytest.raises(ValueError, match="adapter failure"):
            loops.run(adapter())
    else:
        loops.run(adapter())
    assert seen[0].is_closed() and cancelled.is_set()


def test_unawaited_executor_job_finishes_before_pack_return(loops):
    started, release, finished = (threading.Event() for _ in range(3))

    def write():
        started.set()
        assert release.wait(5)
        finished.set()

    async def adapter():
        loop = asyncio.get_running_loop()
        loop.run_in_executor(None, write)
        return loop

    with ThreadPoolExecutor(1) as caller:
        result = caller.submit(loops.run, adapter())
        try:
            assert started.wait(5)
            with pytest.raises(TimeoutError):
                result.result(timeout=0.05)
        finally:
            release.set()
        assert result.result(timeout=5).is_closed()
        assert finished.is_set()


def test_nested_sync_use_rejected_and_context_isolated(loops):
    sample = ContextVar("sample", default="unset")

    async def adapter():
        assert sample.get() == "unset"
        sample.set("first")
        with pytest.raises(RuntimeError, match="active event loop"):
            _run_coro_sync(asyncio.sleep(0), loops)
        return asyncio.get_running_loop()

    assert loops.run(adapter()) is loops.run(adapter())


def layer_worker():
    worker = SimpleNamespace(
        _calculators={name: SimpleNamespace(config={}) for name in "ABC"},
        _force_serial_layers=lambda: False,
    )
    steps = [ExecutionStep(type="calculator", name=name, layer=0) for name in "ABC"]
    return worker, steps


def test_parallel_layers_reuse_threads_without_sharing_loops_or_context():
    worker, steps = layer_worker()
    executor = SampleExecutor(worker)
    observed = {}
    marker = ContextVar("marker", default=None)

    def run(name, barrier):
        assert marker.get() is None
        marker.set(name)
        async def adapter():
            assert marker.get() == name
            barrier.wait(timeout=5)
            return asyncio.get_running_loop()
        loop = executor.portal_loops.run(adapter())
        observed.setdefault(threading.current_thread(), set()).add(loop)

    worker._run_calculator_step = run
    try:
        executor._run_calculator_steps(steps[:1], threading.Barrier(1))
        assert executor._layer_pool is None
        for width in (2, 3, 3):
            executor._run_calculator_steps(steps[:width], threading.Barrier(width))
        assert len(observed) == 4  # caller and three pool threads
        assert all(len(group) == 1 for group in observed.values())
        assert len(set.union(*observed.values())) == 4
    finally:
        executor.close()
    assert all(loop.is_closed() for group in observed.values() for loop in group)
    assert all(not thread.is_alive() for thread in observed if thread != threading.current_thread())


def test_failed_layer_waits_for_sibling_before_next_sample():
    worker, steps = layer_worker()
    executor = SampleExecutor(worker)
    started, release, finished = (threading.Event() for _ in range(3))

    def run(name, sample):
        if name == "A":
            assert started.wait(5)
            raise ValueError("failed A")
        started.set()
        assert release.wait(5)
        finished.set()

    worker._run_calculator_step = run
    try:
        with ThreadPoolExecutor(1) as caller:
            result = caller.submit(executor._run_calculator_steps, steps[:2], object())
            try:
                assert started.wait(5)
                with pytest.raises(TimeoutError):
                    result.result(timeout=0.05)
            finally:
                release.set()
            with pytest.raises(ValueError, match="failed A"):
                result.result(timeout=5)
            assert finished.is_set()
        worker._run_calculator_step = Mock()
        executor._run_calculator_steps(steps[:2], object())
        assert worker._run_calculator_step.call_count == 2
    finally:
        executor.close()


def test_default_executor_does_not_leak_context_between_samples(loops):
    marker = ContextVar("marker", default=None)

    def compute():
        assert marker.get() is None
        marker.set("old")
        return threading.current_thread()

    async def adapter():
        return await asyncio.get_running_loop().run_in_executor(None, compute)

    thread = loops.run(adapter())
    assert thread is loops.run(adapter())
    loops.close()
    assert not thread.is_alive()
