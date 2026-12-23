"""Opt-in protocol tests. Every run owns an isolated Redis and scratch tree."""

from contextlib import contextmanager
import shutil

import pytest

from jarvishep2.management.general import BOARD
from jarvishep2.runtime.factory import TaskFactory
from scripts.benchmark_manager import private_redis
from scripts.benchmark_manager_scan import run
from test_layer_concurrency import _slow_calc_module
from test_worker_calculator import _worker_config
from test_worker_failure import _opera_worker_config, _task, _wait_until


pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(not shutil.which("redis-server"), reason="needs redis-server"),
]


@contextmanager
def running(config, count=1):
    with private_redis() as (client, root):
        factory = TaskFactory({"url": f"unix://{root}/redis.sock"})
        factory.init_redis()
        q = factory.redis
        assert q.claim_control_lock("test", ttl_sec=120)
        try:
            factory.start_workers(count, control_lock_owner="test", **config)
            factory.start_watchdog(
                stale_sec=1, poll_interval_sec=0.1, respawn_cooldown_sec_base=0
            )
            factory.wait_for_worker_startup(timeout=20)
            assert factory.manager._thread.is_alive()
            yield factory, q
            if factory.closed:
                assert not client.exists(BOARD)
                factory.shutdown()
        finally:
            if factory.manager:
                factory.manager.stop()
            factory.request_worker_shutdown()
            for worker in factory.workers:
                worker.join(timeout=4)
                if worker.is_alive():
                    worker.kill()
                    worker.join(timeout=3)
            q.close()


def test_real_scan_drains_before_lease_release():
    scan = run("egg", 128, 2)
    assert scan["inspections"] > 0 and scan["archive_checks"] > 0
    assert not scan["restarts"]
    assert scan["count"] == scan["unique"] == 128


def test_replace_dead_worker_and_reject_old_reports(tmp_path):
    with running(_opera_worker_config(str(tmp_path), delay_sec=0.35)) as (f, q):
        m = f.manager
        (old,) = f.workers
        q.push_task(_task("retry", x=0.25, y=0.3, shift=0.1))
        _wait_until(lambda: q.inflight_tasks("0"))
        old.kill()
        _wait_until(
            lambda: (
                f.workers
                and f.workers[0] is not old
                and f.staff.is_active(f.workers[0])
            )
        )
        m.report(old, reason="process_exit")
        _wait_until(lambda: not m.reports())
        result = q.pull_result(timeout=10)
        assert result and result["uuid"] == "retry" and result["status"] == "Completed"
        assert f._respawn_count == 1
        assert q.get_queue_lengths()["archive_queue_length"] == 0
        assert f.quiesce_workers()
        f.finish_management(clean=True)
        assert f.closed


def physical_config(root, *, pause=0.12):
    pack = root / "pack"
    pack.mkdir()
    script = root / "calc.py"
    script.write_text(
        "from pathlib import Path\nimport time, sys, json\n"
        "root = Path(__file__).parent / 'pack'\n"
        "with (root/'busy').open('x') as stream:\n"
        "    stream.write(sys.argv[1])\n"
        f"time.sleep({pause})\n"
        "assert (root/'busy').read_text() == sys.argv[1]\n"
        "Path(sys.argv[1]).write_text(json.dumps({'a':1}))\n"
        "(root/'busy').unlink()\n"
    )
    module = _slow_calc_module("Physical", str(script), "a")
    module["path"] = module["execution"]["path"] = str(pack)
    cfg = _worker_config(str(root))
    cfg.update(
        calculator_modules=[module],
        _calculator_fence=str(root / "writers"),
        calculator_pools={"Physical": 1},
        likelihood_expressions=[],
        handoff_to_staging=False,
        heartbeat_interval_sec=0.25,
    )
    return cfg


def physical_task(uid):
    return dict(
        uuid=uid,
        u_coords=[0.1, 0.2],
        execution_plan=[dict(name="Physical", type="calculator", layer=0)],
    )


def test_paused_then_drained_two_workers_one_physical_directory(tmp_path):
    with running(physical_config(tmp_path), 2) as (f, q):
        m = f.manager
        m.command(m.state.version, "pause", "user")
        for i in range(6):
            q.push_task(physical_task(str(i)))
        before = f.inspections
        _wait_until(lambda: f.inspections > before + 1)
        assert not (tmp_path / "pack" / "busy").exists()
        assert q.get_queue_lengths()["archive_queue_length"] == 0
        m.command(m.state.version, "resume", "user")
        m.command(m.state.version, "draining")
        rows = [q.pull_result(timeout=10) for _ in range(6)]
        assert all(
            r and r["status"] == "Completed" and r["observables"]["a"] == 1
            for r in rows
        )
        assert {r["uuid"] for r in rows} == set(map(str, range(6)))
        assert f.calculators.summary("Physical")["free"] == 1
        assert f._respawn_count == 0
        assert f.quiesce_workers()
        f.finish_management(clean=True)
        assert not (tmp_path / ".pack.jarvis-owner").exists()


def test_dead_worker_with_pending_subprocess_preserves_evidence(tmp_path):
    with running(physical_config(tmp_path, pause=1.5)) as (f, q):
        q.push_task(physical_task("uncertain"))
        marker = tmp_path / "pack" / "busy"
        _wait_until(marker.exists)
        old = f.workers[0]
        old.kill()
        _wait_until(lambda: f._respawn_count == 1 or f.manager.error)
        f.manager.check_progress()
        assert marker.exists()
        assert f.calculators.summary("Physical")["quarantined"] == 1
        assert q.inflight_tasks("retired-" + old.management_instance)[0]["uuid"] == "uncertain"
        assert (tmp_path / ".pack.jarvis-owner").exists()
        result = q.pull_result(timeout=12)
        assert result and result["status"] == "Completed"
        assert result["uuid"] == "uncertain"
        assert f.calculators.summary("Physical")["free"] == 1
        assert not f._parked and not marker.exists()
        assert f.quiesce_workers()
        f.finish_management(clean=True)


def test_orphan_timeout_reinstalls_only_after_exit_and_retries_once(tmp_path):
    from unittest.mock import Mock
    from jarvishep2.logging import setup_jarvis_logging, shutdown_jarvis_logging

    setup_jarvis_logging(scan_logs_dir=str(tmp_path), role="core", console=False)
    config = physical_config(tmp_path)
    config["logs_dir"] = str(tmp_path)
    module, = config["calculator_modules"]
    pack = tmp_path / "pack"
    marker = pack / "first.pid"
    installs = pack / "installs"
    module.update(clone_shadow=True, installation=[f"echo installed >> {installs}"])
    script = tmp_path / "calc.py"
    script.write_text(
        "import sys, os, time, json\n"
        "from pathlib import Path\n"
        f"marker = Path({str(marker)!r})\n"
        "if not marker.exists():\n"
        "    Path(sys.argv[1]).write_text(json.dumps({'a':98765}))\n"
        "    marker.write_text(str(os.getpid()))\n"
        "    time.sleep(15)\n"
        "    raise AssertionError('orphan survived')\n"
        "try: os.kill(int(marker.read_text()), 0)\n"
        "except ProcessLookupError: pass\n"
        "else: raise AssertionError('concurrent pack writers')\n"
        "assert not Path(sys.argv[1]).exists(), 'stale @Sdir output'\n"
        "Path(sys.argv[1]).write_text(json.dumps({'a':1}))\n"
    )
    with running(config) as (f, q):
        # Only compress the waiting time. Use the actual shell, group, Redis,
        # Worker replacement, install stamp and retry path.
        wait = f.calculators.recovery_timeout = Mock(return_value=.2)
        root = tmp_path / "SAMPLE"
        q.init_sample_buckets(sample_root=str(root), pack=False)
        q.push_task(physical_task("stranded"))
        _wait_until(marker.exists, timeout=8)
        old = f.workers[0]
        old.kill()
        result = q.pull_result(timeout=12)
        f.manager.check_progress()
        assert result and result["status"] == "Completed" and result["uuid"] == "stranded"
        assert result["observables"]["a"] == 1 and result["bucket_id"] == 1
        stale, = root.glob(".retry-*/output_a.json")
        assert "98765" in stale.read_text()
        assert q.get_bucket_state(1)["assigned"] == 1
        assert f._respawn_count == 1 and not f._parked
        assert f.calculators.summary("Physical")["free"] == 1
        assert installs.read_text().splitlines() == ["installed", "installed"]
        wait.assert_called_once_with("Physical", "001")
        assert q.get_queue_lengths()["archive_queue_length"] == 0
        assert f.quiesce_workers()
        f.finish_management(clean=True)
    shutdown_jarvis_logging()
    log = (tmp_path / "factory.log").read_text()
    assert "Waiting for Calculator Physical PackID=001" in log
    assert "recovery_limit=0.200s" in log
    assert log.count("Replacement Worker 0 launched") == 1
    assert log.count("Sample requeued -> uuid=stranded retry=1/") == 1
    assert log.index("recovered after writer exit") < log.index("Sample requeued")
    assert "Physical PackID=001 ready after recovery" in (tmp_path / "worker-00.log").read_text()


def test_team_long_job_survives_one_second_watchdog(tmp_path):
    with running(physical_config(tmp_path, pause=3.0)) as (f, q):
        before = f.inspections
        q.push_task(physical_task("long"))
        result = q.pull_result(timeout=15)
        assert result and result["status"] == "Completed"
        assert result["observables"]["a"] == 1
        assert f._respawn_count == 0 and f.inspections > before + 2
        assert f.quiesce_workers()
        f.finish_management(clean=True)
        assert f.closed


def test_bootstrap_preserves_the_unit_of_pairing(tmp_path):
    import json
    from scripts.benchmark_manager_report import interval, summarize

    assert interval([1, 2, 3, 4, 5, 6, 7]) == (4, 2, 6)
    path = tmp_path / "pairs.jsonl"
    rows = [
        dict(rep=idx, candidate=flag, rate=pair[int(flag)])
        for idx, pair in enumerate([(4, 4), (2, 4), (1, 9)])
        for flag in (True, False)
    ]
    path.write_text("".join(json.dumps(row) + "\n" for row in rows))
    (group,) = summarize(path)
    assert group["rate"]["ratio"] == 2
    path.write_text(path.read_text() + json.dumps(rows[0]))
    with pytest.raises(ValueError, match="duplicate"):
        list(summarize(path))


@pytest.mark.parametrize("matched", [True, False])
def test_ready_worker_waits_for_its_own_activation(matched):
    from concurrent.futures import ThreadPoolExecutor
    from jarvishep2.runtime.worker import Worker

    worker = Worker(0, {}, {})
    worker.management_identity = object()
    worker.management_instance = "new"
    worker._is_running = True
    worker.enable_startup_report()
    with ThreadPoolExecutor(1) as executor:
        ready = executor.submit(worker._report_startup)
        try:
            _wait_until(lambda: worker.startup_status(), timeout=2)
            assert not ready.done()
            if matched:
                worker.confirm_activation()
            else:
                worker._startup_reader.send("previous")
            ready.result(timeout=2)
            assert worker._is_running is matched
        finally:
            worker._is_running = False
            worker.close_startup_report()
