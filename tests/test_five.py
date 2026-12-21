"""End-to-end controller races, private Redis and disposable directories only."""

import threading
from types import SimpleNamespace

import pytest

from jarvishep2.archiver import ArchiverProcess
from jarvishep2.management.general import BOARD, PERMIT
from jarvishep2.runtime.factory import TaskFactory
from scripts.benchmark_manager import private_redis
from scripts.benchmark_manager_scan import run
from test_manager_factory import (
    physical_config,
    physical_task,
    pytestmark as pytestmark,
)
from test_worker_failure import _wait_until


@pytest.mark.parametrize("case", ["egg", "grid"])
def test_cli_and_python_use_same_manager_team(case):
    managed = run(case, 128, 2, cli=True)
    python = run(case, 128, 2)
    assert managed["managers"] == 5 and python["managers"] == 5
    assert python["hash"] == managed["hash"]


def test_pauses_slow_isolation_and_two_exits(tmp_path, monkeypatch):
    with private_redis() as (client, root):
        cfg = {"url": f"unix://{root}/redis.sock"}
        f = TaskFactory(cfg)
        f.init_redis()
        q = f.redis
        assert q.claim_control_lock("test", ttl_sec=120)
        a = f.archive_manager
        core = SimpleNamespace(_interrupt_requested=False, archiver=None)
        blocked, release = threading.Event(), threading.Event()

        def launch(path):
            config = dict(store_samples=False, batch_size=1, control_lock_owner="test")
            a.configure(config, path)
            core.archiver = ArchiverProcess(
                cfg,
                db_path=path,
                sample_root=str(tmp_path / "SAMPLE"),
                archiver_config=config,
                scan_name="scan",
            )
            core.archiver.start()

        core.init_archiver = launch
        gate = f.prepare_archive_admission(2, dict(high_water_sec=5, low_water_sec=1))
        try:
            f.start_workers(
                2,
                control_lock_owner="test",
                _archive_admission_epoch=gate,
                **physical_config(tmp_path),
            )
            f.start_watchdog(
                stale_sec=1, poll_interval_sec=0.1, respawn_cooldown_sec_base=0
            )
            launch(str(tmp_path / "samples.hdf5"))
            f.wait_for_worker_startup(timeout=20)
            a.start(core)
            m = f.manager
            m.command(m.state.version, "pause", "user")
            # The real pressure loop receives high then low water observations.
            read_pressure = q.sample_pack_pressure
            monkeypatch.setattr(
                q,
                "sample_pack_pressure",
                lambda: dict(pack_owner="slow", pack_progress="1", ready_buckets="20"),
            )
            _wait_until(lambda: "archive" in m.state.reasons, timeout=5)
            q.push_task(physical_task("first"))
            monkeypatch.setattr(q, "sample_pack_pressure", read_pressure)
            _wait_until(lambda: m.state.reasons == {"user"}, timeout=5)
            assert q.get_queue_lengths()["task_queue_length"] == 1
            inspect = f.recovery.inspect_revoked
            dead = f.workers[0]

            def slow(identity):
                held = inspect(identity)
                if identity == dead.management_identity:
                    blocked.set()
                    assert release.wait(8)
                return held

            monkeypatch.setattr(f.recovery, "inspect_revoked", slow)
            dead.kill()
            assert blocked.wait(4)
            before = f.inspections
            m.command(m.state.version, "resume", "user")
            _wait_until(
                lambda: not q.missing_archived_uuids("scan", ["first"]), timeout=6
            )
            assert (
                f.inspections > before
                and client.pttl(PERMIT) > 0
                and not f._respawn_count
            )
            release.set()
            _wait_until(
                lambda: (
                    f._respawn_count == 1
                    and all(f.staff.is_active(w) for w in f.workers)
                )
            )
            old = core.archiver
            old.kill()
            old.join(4)
            a.notify()
            _wait_until(lambda: a.restarts == 1 or a.error, timeout=10)
            assert not a.error
            from jarvishep2.sample import Sample
            from jarvishep2.sampling.fixed_set_sampler import FixedSetSampler

            class Fixed(FixedSetSampler):
                def propose_next(self):
                    return next(proposals, None)

            proposals = iter(
                [Sample.from_task_dict(dict(physical_task("second"), sample_index=1))]
            )
            sampler = Fixed()
            sampler.redis = q
            assert sampler.run_distributed() == 1
            _wait_until(
                lambda: not q.missing_archived_uuids("scan", ["second"]), timeout=10
            )
            assert f.calculators.summary("Physical")["free"] == 1
            a.stop()
            assert f.quiesce_workers()
            assert core.archiver.stop(producers_stopped=True, timeout=8)
            assert a.seal() == 2
            f.finish_management(clean=True)
            assert f.closed and not client.exists(BOARD)
            assert not (tmp_path / ".pack.jarvis-owner").exists()
        finally:
            release.set()
            a.stopping.set()
            a.notify()
            if a.thread:
                a.thread.join(3)
            if f.manager:
                f.manager.stop()
            f.request_worker_shutdown()
            for worker in f.workers:
                worker.join(4)
                if worker.is_alive():
                    worker.kill()
                    worker.join(3)
            if core.archiver and core.archiver.is_alive():
                core.archiver.stop(timeout=6)
            q.close()
