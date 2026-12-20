import sys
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
        raise TimeoutError

    scheduler.run.side_effect = started
    invocation = Invocation(scheduler)
    with pytest.raises(TimeoutError):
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
        with pytest.raises(TimeoutError):
            invocation.run(command("open('unsafe','w').close()"), timeout=0.02)
        assert invocation.close()
        first.result(timeout=4)
        other = Invocation(scheduler)
        assert other.run(command("pass"), timeout=4).ok
        assert other.close()
        assert not (tmp_path / "unsafe").exists()
    finally:
        scheduler.shutdown()
