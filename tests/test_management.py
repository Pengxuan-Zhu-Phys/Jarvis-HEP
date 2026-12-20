"""Integration tests for the isolated candidate team, never the user's Redis."""

from types import SimpleNamespace
import shutil
import time
from unittest.mock import Mock

import pytest

from scripts.benchmark_manager import private_redis
from jarvishep2.management.general import GeneralManager, BOARD, PERMIT
from jarvishep2.queue.redis_queue import CONTROL_LOCK, RedisQueue
from jarvishep2.runtime.factory import TaskFactory

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def server():
    if not shutil.which("redis-server"):
        pytest.skip("needs redis-server")
    with private_redis() as (client, root):
        yield client


@pytest.fixture
def rig(server):
    server.flushdb()
    q = RedisQueue(client=server)
    assert q.claim_control_lock("run")
    manager = GeneralManager(server, "run")
    return q, manager


def test_pause_reasons_and_stale_commands(rig):
    q, m = rig
    assert m.command(0, "running").version == 1
    assert m.command(1, "pause", "user").mode == "paused"
    m.command(2, "pause", "archive")
    assert m.command(3, "resume", "archive").mode == "paused"
    with pytest.raises(ValueError):
        m.command(2, "resume", "user")
    with pytest.raises(ValueError):
        m.command(4, "draining")
    assert m.command(4, "resume", "user").mode == "running"
    m.command(5, "draining")
    m.command(6, "stopping")
    with pytest.raises(ValueError):
        m.command(7, "running")
    m.command(7, "stopped")
    assert q.r.hget(BOARD, "mode") == "stopped"


def test_lease_is_not_management_progress(rig):
    q, m = rig
    m.tick()
    assert q.r.get(PERMIT) == m.epoch
    q.r.pexpire(PERMIT, 1)
    time.sleep(0.01)
    assert q.refresh_control_lock("run")
    assert q.r.get(PERMIT) is None
    with pytest.raises(RuntimeError):
        m.tick()
    q.r.set(CONTROL_LOCK, "different")
    with pytest.raises(RuntimeError):
        m.command(0, "running")
    assert m.state.version == 0


def test_manager_failure_stops_refresh(rig):
    q, m = rig
    m.start(Mock(side_effect=OSError("simulated outage")), interval=0.02)
    assert m._stop.wait(2)
    m.stop()
    with pytest.raises(RuntimeError, match="lost progress"):
        m.check_progress()
    assert not q.r.get(PERMIT)


def test_candidate_watchdog_reports_only(rig):
    q, m = rig
    f = TaskFactory()
    f.redis = q
    f.workers = [
        SimpleNamespace(
            worker_id=0, management_instance="first", is_alive=lambda: False
        )
    ]
    f._handle_worker_failure = Mock(side_effect=AssertionError)
    f._fill_empty_slots = Mock(side_effect=AssertionError)
    for _ in range(2):
        f._watchdog.inspect_workers(report=m.report)
    (report,) = m.reports()
    assert report.instance == "first" and report.reason == "process_exit"
    f.workers[0].management_instance = "second"
    f._watchdog.inspect_workers(report=m.report)
    m.acknowledge(report)
    assert [r.instance for r in m.reports()] == ["second"]


def test_worker_registration_reuse_and_cooldown(rig, monkeypatch):
    from jarvishep2.management.workers import WorkerManager

    q, m = rig
    factory = TaskFactory()
    factory.redis = q
    workers = WorkerManager(factory, m, 1, {})

    def launch(worker):
        worker.is_alive = Mock(return_value=True)
        worker.startup_status = Mock(return_value=None)

    monkeypatch.setattr(factory, "_launch_worker", launch)
    old = workers.hire(0)
    identity = old.management_identity
    assert not workers.activate(old)
    assert q.r.hget(BOARD, "worker/0").startswith("starting/")
    old.startup_status.return_value = {"ready": True}
    assert workers.activate(old)
    with pytest.raises(ValueError):
        workers.hire(0)
    assert workers.revoke(identity)
    assert not workers.activate(old)
    assert not workers.retire(old)
    old.is_alive.return_value = False
    q.r.lpush(q._inflight_key("0"), "unfinished")
    assert not workers.retire(old)
    q.r.delete(q._inflight_key("0"))
    assert workers.retire(old)
    m.command(0, "running")
    workers.replenish()
    assert not factory.workers
    workers._cooldowns.clear()
    m.command(1, "pause", "user")
    workers.replenish()
    assert not factory.workers
    m.command(2, "resume", "user")
    workers.replenish()
    (new,) = factory.workers
    new.startup_status.return_value = {"ready": True}
    assert workers.activate(new)
    assert not workers.revoke(identity)
    assert q.r.hget(BOARD, "worker/0") == new.management_instance != identity.instance


def test_failed_launch_does_not_occupy_slot(rig, monkeypatch):
    from jarvishep2.management.workers import WorkerManager

    q, m = rig
    factory = TaskFactory()
    factory.redis = q
    workers = WorkerManager(factory, m, 1, {})
    monkeypatch.setattr(
        factory, "_launch_worker", Mock(side_effect=OSError("launch failed"))
    )
    with pytest.raises(OSError):
        workers.hire(0)
    assert not factory.workers and not q.r.hexists(BOARD, "worker/0")
