import sys
from concurrent.futures import TimeoutError as FutureTimeoutError
from unittest.mock import Mock, patch

import pytest

from jarvishep2.management.jobs import Invocation
from jarvishep2.async_subprocess import (
    AsyncSubprocessScheduler,
    SubprocessRuntimeConfig,
    SubprocessJob,
)


def test_close_vs_start():
    invocation = Invocation(None)
    invocation.begin("one")
    assert not invocation.close()
    with pytest.raises(RuntimeError):
        invocation.begin("late")
    with patch("os.killpg", side_effect=ProcessLookupError):
        invocation.ended("one", 234)
    assert invocation.close()


def test_live_or_inaccessible_group_stays_unsafe():
    for err in (None, PermissionError()):
        invocation = Invocation(None)
        invocation.begin("one")
        with patch("os.killpg", side_effect=err), pytest.raises(RuntimeError):
            invocation.ended("one", 123)
        assert not invocation.close()


def test_waiter_timeout_does_not_release_started_job():
    scheduler = Mock()

    def started(job, timeout):
        job.invocation.begin(job.task_id)
        raise FutureTimeoutError

    scheduler.run.side_effect = started
    invocation = Invocation(scheduler)
    with pytest.raises(FutureTimeoutError):
        invocation.run(SubprocessJob(cmd="never"))
    assert not invocation.close()


def test_queue_timeout_cannot_launch_late_writer(tmp_path):
    scheduler = AsyncSubprocessScheduler(
        SubprocessRuntimeConfig(max_concurrency=1, log_policy="quiet")
    )

    def command(code):
        return SubprocessJob(
            cmd=[sys.executable, "-c", code], shell=False, cwd=str(tmp_path)
        )

    try:
        first = scheduler.submit(command("import time;time.sleep(.35)"))
        invocation = Invocation(scheduler)
        # Future.result() raises a distinct exception on Python 3.10.
        with pytest.raises(FutureTimeoutError):
            invocation.run(command("open('unsafe','w').close()"), timeout=0.02)
        assert invocation.close()
        first.result(timeout=4)
        other = Invocation(scheduler)
        assert other.run(command("pass"), timeout=4).ok
        assert other.close()
        assert not (tmp_path / "unsafe").exists()
    finally:
        scheduler.shutdown()


@pytest.mark.parametrize("permit", [False, True])
def test_managed_shell_cannot_write_before_pid_publication(tmp_path, monkeypatch, permit):
    import asyncio
    import psutil
    from jarvishep2.management.writer_fence import WriterSlots

    slots = WriterSlots(None, "worker", 3)
    scheduler = AsyncSubprocessScheduler(writer_pids=slots)
    inv = Invocation(scheduler, slot=2)
    job = SubprocessJob(cmd="printf '%s' $$ > started", cwd=str(tmp_path), invocation=inv)
    create = asyncio.create_subprocess_shell
    spawned = []

    async def intercepted(*args, **kwargs):
        process = await create(*args, **kwargs)
        spawned.append(process)
        await asyncio.sleep(.05)
        assert not (tmp_path / "started").exists()
        assert slots[2] == 0
        if not permit:
            # Simulate loss of the transport after exec, before publishing PID.
            raise OSError("no acknowledgement")
        return process

    async def run():
        if permit:
            assert (await scheduler._run_job(job)).ok
            assert int((tmp_path / "started").read_text()) == spawned[0].pid
            assert slots.births[2] > 0
        else:
            with pytest.raises(RuntimeError, match="no acknowledgement"):
                await scheduler._run_job(job)
            assert await asyncio.wait_for(spawned[0].wait(), timeout=3) == 125
            assert not (tmp_path / "started").exists()
            assert not psutil.pid_exists(spawned[0].pid)
        assert list(slots) == [0, 0, 0] and inv.close()

    monkeypatch.setattr(asyncio, "create_subprocess_shell", intercepted)
    asyncio.run(run())
