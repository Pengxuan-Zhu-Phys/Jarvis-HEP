"""Archive supervision tests use one isolated Redis namespace per case."""

from types import SimpleNamespace
from unittest.mock import Mock
import threading


import pytest

from jarvishep2.archiver import ArchiverProcess
from jarvishep2.management.archive import ArchiveManager
from jarvishep2.management.general import GeneralManager, PERMIT
from jarvishep2.queue.redis_queue import RedisQueue
from scripts.benchmark_manager_scan import run
from test_management import server  # noqa: F401


pytestmark = pytest.mark.slow


@pytest.fixture
def archive(server):  # noqa: F811
    server.flushdb()
    q = RedisQueue(client=server)
    assert q.claim_control_lock("control")
    m = GeneralManager(server, "control")
    m.tick()
    m.command(0, "running")
    writer = Mock(spec=ArchiverProcess, db_path="samples.hdf5", exitcode=1)
    writer.is_alive.return_value = True
    core = SimpleNamespace(
        archiver=writer,
        _shutdown_in_progress=False,
        _interrupt_requested=False,
        init_archiver=Mock(),
    )
    factory = SimpleNamespace(
        manager=m, redis=q, _archive_admission=None, ready=True, drained=False
    )
    a = ArchiveManager(factory)
    a.start(core)
    try:
        yield a
    finally:
        a.stopping.set()
        a.notify()
        a.thread.join(2)


def test_pressure_is_composed(archive):
    m = archive.manager
    m.command(m.state.version, "pause", "user")
    archive.pressure(True, 3)
    archive.pressure(False, 2)
    assert m.state.reasons == {"archive", "user"}
    archive.pressure(False, 4)
    assert m.state.reasons == {"user"}
    archive.stop()
    archive.pressure(True, 5)
    assert m.state.reasons == {"user"}


def test_single_restart_with_duplicate_reports(archive, monkeypatch, tmp_path):
    from jarvishep2.logging import setup_jarvis_logging, shutdown_jarvis_logging

    setup_jarvis_logging(scan_logs_dir=str(tmp_path), role="core", console=False)
    a = archive
    old = a.writer
    successor = Mock(spec=ArchiverProcess)
    a.core.init_archiver.side_effect = lambda path: setattr(
        a.core, "archiver", successor
    )
    monkeypatch.setattr(a, "can_restart", lambda: True)
    a.inspect("stale", old)
    old.is_alive.return_value = False
    callers = [
        threading.Thread(target=a.inspect, args=(a.epoch, old)) for _ in range(5)
    ]
    for thread in callers:
        thread.start()
    for thread in callers:
        thread.join()
    a.core.init_archiver.assert_called_once_with("samples.hdf5")
    assert a.writer is successor and a.restarts == 1
    a.stop()
    successor.is_alive.return_value = False
    a.inspect(a.epoch, successor)
    assert a.restarts == 1
    shutdown_jarvis_logging()
    log = (tmp_path / "factory.log").read_text()
    assert log.count("Archive writer exited") == log.count("Archive writer replaced") == 1
    assert "running -> paused" in log and "restrictions=archive-writer" in log
    assert "paused -> running" in log


def test_stop_during_join(archive):
    a = archive
    a.writer.join.side_effect = lambda **kw: a.stopping.set()
    a.writer.is_alive.return_value = False
    a.inspect(a.epoch, a.writer)
    a.stop()
    a.core.init_archiver.assert_not_called()


def test_uncertain_exit_revokes_permit(archive, monkeypatch):
    a = archive
    monkeypatch.setattr(a, "can_restart", lambda: False)
    a.writer.is_alive.return_value = False
    a.notify()
    a.thread.join(2)
    assert a.core._interrupt_requested and a.manager.error
    assert not a.factory.redis.r.exists(PERMIT)
    a.core.init_archiver.assert_not_called()
    with pytest.raises(RuntimeError, match="reconciliation"):
        a.stop()


def test_blocked_inspection_does_not_block_permit(archive):
    a = archive
    entered, release = threading.Event(), threading.Event()

    def blocked():
        entered.set()
        return release.wait(3)

    a.writer.is_alive.side_effect = blocked
    a.notify()
    assert entered.wait(2)
    try:
        a.manager.tick()
        assert a.factory.redis.r.pttl(PERMIT) > 0
        a.notify()
    finally:
        release.set()
        a.stop()


@pytest.mark.parametrize("case", ["thread", "admission"])
def test_archive_supervision_during_scan(case):
    result = run(case, 128, 2)
    assert result["archive_checks"] and not result["restarts"]
