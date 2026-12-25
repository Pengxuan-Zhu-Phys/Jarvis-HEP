"""Regression probes for Jarvis-HEP 96e2e046. Run from the repository root.

PYTHONPATH=.:tests python -m pytest -q --tb=short .github/reviews/2026-12-20/probes.py
Assertions describe the expected behaviour and should fail on the reviewed revision.
The tests use the HEP test suite's existing fixtures, temporary files and in-memory Redis.
"""

import csv
import sys
from pathlib import Path
from types import SimpleNamespace as Stub

import h5py
import numpy as np
import pytest
from test_sample_checkpoint import config, make_sampler, terminal
from test_mcmc_sampler import _mcmc_config
from jarvishep2.async_subprocess import (
    AsyncSubprocessScheduler,
    SubprocessRuntimeConfig,
    SubprocessJob,
)
from jarvishep2.calculators.profile1d import Profile1DProfiler
from jarvishep2.io.archiver import ArchiveProcessor
from jarvishep2.io.database import (
    SimpleHDF5Writer,
    convert_hdf5_to_csv,
    ensure_samples_csv_shards,
)
from jarvishep2.queue.redis_queue import make_fakeredis_queue
from jarvishep2.runtime.core import Jarvis2Core
from jarvishep2.runtime.factory import _Watchdog
from jarvishep2.runtime.sample_executor import SampleExecutor
from jarvishep2.runtime.worker import Worker
from jarvishep2.runtime.worker_config import build_worker_config
from jarvishep2.sample import Sample
from jarvishep2.sampling.sample_checkpoint import FORMAT, VERSION, atomic_pickle


@pytest.fixture(autouse=True)
def isolate(tmp_path, monkeypatch):
    monkeypatch.setenv("JARVIS_SAMPLERS_HOME", str(tmp_path / "registry"))
    monkeypatch.delenv("JARVIS2_WORKER_PROFILE", raising=False)


@pytest.mark.parametrize("method", ["Grid", "CSV", "Random"])
def test_resume_keeps_original_and_stops(tmp_path, method):
    cfg = config(tmp_path, method)
    core = Jarvis2Core(cfg)
    path = Path(core.checkpoint_file())
    assert tmp_path.resolve() in path.resolve().parents
    s = make_sampler(cfg)
    if method == "Grid":
        s._prepare_checkpoint_data(str(path))
    s.accept_completion(terminal(s.propose_next()))
    state = s.checkpoint_state()
    if method == "Random":
        state["completed_count"] = 10
    atomic_pickle(
        str(path),
        dict(
            format=FORMAT,
            version=VERSION,
            method=method.lower(),
            config_id=s._config_id,
            sampler_state=state,
        ),
    )
    old = path.read_bytes()
    if method == "CSV":
        (tmp_path / "points.csv").write_text("uuid,x,y\nchanged,0.7,0.9\n")
    if method == "Grid":
        path.with_name("all.pickle").unlink()
    try:
        core.prepare_resume(resume=True)
        core.set_sampler(make_sampler(cfg))
    except (ValueError, OSError, RuntimeError):
        assert path.is_file() and path.read_bytes() == old
    else:
        pytest.fail(
            f"policy={core._resume_policy}, original still exists={path.exists()}"
        )


def test_profile_observables_belong_to_best_point():
    profiler = Profile1DProfiler(
        var_name="t",
        zmin=0,
        zmax=1,
        logl_registry=Stub(evaluate_all=lambda d: {"L": (d["t"] - 0.4) ** 2}),
        pass_registry=Stub(evaluate_all=lambda d: {}),
        max_attempt=2,
    )
    worker = Stub(
        _nuisance_profiler=profiler,
        _rerun_physics_pipeline=lambda s: s.observables.update(
            prediction=10 * s.params["t"]
        ),
    )
    sample = Sample(uuid="p", u_coords=np.array([0.5]), execution_plan=[])
    SampleExecutor(worker)._run_nuisance_optimize(sample)
    assert sample.observables["prediction"] == pytest.approx(10 * sample.params["t"])


def test_csv_identity_is_current(tmp_path):
    cfg = config(tmp_path, "CSV")
    (tmp_path / "points.csv").write_text(
        "uuid,x,sample_index,status\nold,1,77,Failed\n"
    )
    p = make_sampler(cfg).propose_next()
    p.info = {"store_samples": False}
    SampleExecutor(Stub(worker_config={}, _mapper=None, worker_id=0)).process(p)
    writer = SimpleHDF5Writer(str(tmp_path / "db.hdf5"))
    ArchiveProcessor(writer, sample_root=str(tmp_path), store_samples=False).ingest(
        p.to_info_dict()
    )
    (row,) = writer.read_records()
    assert (row["sample_index"], row["status"]) == (p.sample_index, p.status)


def test_csv_normalized_duplicate_uuid(tmp_path):
    cfg = config(tmp_path, "CSV")
    (tmp_path / "points.csv").write_text(" uuid ,x\na,2\na,3\n")
    with pytest.raises(ValueError):
        s = make_sampler(cfg)
        s.accept_completion(terminal(s.propose_next()))
        s.propose_next()


def test_csv_blank_lines_are_not_points(tmp_path):
    cfg = config(tmp_path, "CSV")
    (tmp_path / "points.csv").write_text("uuid,x\na,1\n\nb,2\n")
    s = make_sampler(cfg)
    s.propose_next()
    assert s.propose_next().opera_params == {"x": 2}


def exhausted(tmp_path):
    cfg = config(tmp_path, "Random")
    cfg["Sampling"].update(
        Method="AdaptiveBridson", Bounds={"target_expression": "x", "target_value": 0.5}
    )
    template = build_worker_config(cfg, task_result_dir=str(tmp_path))
    q = make_fakeredis_queue()
    w = _Watchdog(Stub(redis=q, _worker_spawn_template=template))
    q.push_task(
        dict(
            uuid="A",
            u_coords=[0.5, 0.2],
            sample_index=0,
            execution_plan=[],
            _retry_count=3,
        )
    )
    assert q.pull_task_to_inflight("1", timeout=1)["uuid"] == "A"
    w.requeue_in_flight_task({}, worker_id="1")
    return q


def test_exhaustion_publishes_feedback(tmp_path):
    q = exhausted(tmp_path)
    assert [r["uuid"] for r in q.poll_feedback_batch(1)] == ["A"]


def test_exhaustion_releases_running_once(tmp_path):
    q = exhausted(tmp_path)
    q.push_task(dict(uuid="B", u_coords=[0.1, 0.2], sample_index=1, execution_plan=[]))
    assert q.pull_task_to_inflight("1", timeout=1)["uuid"] == "B"
    assert q.fetch_sample_stats()["running"] == 1


def test_no_ack_if_feedback_lost():
    def fail(_):
        raise ConnectionError("feedback transport failed")

    queue = Stub(submit_result=lambda info: None, publish_feedback=fail)
    worker = Stub(
        worker_config={"completion_feedback": True},
        _redis=queue,
        _inflight_submitted=False,
    )
    p = Sample(uuid="p", u_coords=np.array([0.5]), execution_plan=[])
    with pytest.raises(ConnectionError):
        Worker._stage_and_submit(worker, p)
    assert not worker._inflight_submitted


def test_mcmc_replay_history_is_unique(tmp_path):
    cfg = _mcmc_config(method="ToyMCMC", tmpdir=str(tmp_path), nchains=2, niters=20)

    def advance(s):
        props = s.propose_generation()
        s.absorb_generation([{"uuid": p.uuid, "logL": -0.25} for p in props])
        s._sync_generation_from_chains()
        s._on_generation_completed()

    a = make_sampler(cfg)
    advance(a)
    ck = a.checkpoint_state()
    advance(a)
    a._close_history_csv()
    b = make_sampler(cfg)
    b.restore_checkpoint(ck)
    advance(b)
    b._close_history_csv()
    with (tmp_path / "DATABASE/chain_history.csv").open() as handle:
        keys = [(r["chain_id"], r["step"]) for r in csv.DictReader(handle)]
    assert len(set(keys)) == len(keys) == 4


def test_check_does_not_reuse_existing_identity(tmp_path):
    cfg = config(tmp_path, "Random")
    cfg["task_result_dir"] = str(tmp_path)
    cfg["EnvReqs"]["V2"]["check_modules"] = {"data": "missing.csv", "n_samples": 2}
    sample = make_sampler(cfg).propose_next()
    db = tmp_path / "DATABASE" / "test"
    db.mkdir(parents=True)
    SimpleHDF5Writer(str(db / "samples.hdf5")).add_record(
        dict(uuid=sample.uuid, sample_index=0, status="Completed")
    )
    core = Jarvis2Core(cfg)
    core._apply_check_modules_runtime_policy()
    core.sampler = make_sampler(cfg)
    core._load_persisted_database_state(str(db))
    driver = core._get_scan()
    start = driver._continue_check_sampler_from_database()
    new = driver._ensure_unique_check_identities(
        core._build_check_module_samples(), start
    )
    assert new[0].uuid != sample.uuid and new[0].sample_index > 0


def test_check_csv_does_not_pad_with_empty_inputs(tmp_path):
    cfg = config(tmp_path, "CSV")
    cfg["task_result_dir"] = str(tmp_path)
    cfg["EnvReqs"]["V2"]["check_modules"] = {"data": "missing.csv", "n_samples": 3}
    (tmp_path / "points.csv").write_text("uuid,x\nA,1\n")
    core = Jarvis2Core(cfg)
    core.sampler = make_sampler(cfg)
    assert [p.opera_params for p in core._build_check_module_samples()] == [{"x": 1}]


def test_empty_live_shard_excludes_old_csv(tmp_path):
    db = tmp_path / "samples.hdf5"
    SimpleHDF5Writer(str(db)).add_record({"x": 1})
    convert_hdf5_to_csv(str(db))
    db.rename(tmp_path / "previous.bak")
    with h5py.File(db, "w"):
        pass
    assert ensure_samples_csv_shards(str(tmp_path)) == []


def test_timeout_includes_pipe_drain():
    scheduler = AsyncSubprocessScheduler(
        SubprocessRuntimeConfig(terminate_grace_sec=0.1, log_policy="quiet")
    )
    scheduler.start()
    try:
        # The detached child inherits the pipes and exits on its own.
        cmd = [
            sys.executable,
            "-c",
            'import subprocess,sys,time; subprocess.Popen([sys.executable,"-c","import time;time.sleep(1.6)"],start_new_session=True);time.sleep(2)',
        ]
        result = scheduler.run(SubprocessJob(cmd=cmd, shell=False, timeout_sec=0.3))
        assert result.timed_out and result.duration_sec < 1.3
    finally:
        scheduler.shutdown()


def test_stalled_chains_do_not_look_like_moving_chains(tmp_path):
    cfg = _mcmc_config(method="ToyMCMC", tmpdir=str(tmp_path), nchains=2, niters=256)

    def diagnostics(wait):
        s = make_sampler(cfg)
        for chain in s._ensure_registry().all():
            for i in range(8 + wait):
                chain.history.append_from_values(
                    iter=i + 1,
                    state="UPDATE",
                    proposal=None,
                    logl=i % 2 if i < 8 else 1.0,
                    accepted=i < 8,
                    temperature=1.0,
                )
            chain.accepted, chain.rejected = 8, wait
            chain.engine.iterations = 8 + wait
        summary = s._build_summary()
        return (summary["rhat_logl"], summary["ess_logl_mean"])

    moving = diagnostics(0)
    stuck = diagnostics(248)
    assert stuck != moving or stuck == (None, None)


def test_random_does_not_retain_all_receipts(tmp_path):
    from jarvishep2.runtime_config import get_archiver_config
    from jarvishep2.io.archiver import SimpleArchiver

    cfg = config(tmp_path, "Random")
    cfg["task_result_dir"] = str(tmp_path)
    cfg["EnvReqs"]["V2"].update(store_samples=False, archiver={"mode": "thread"})
    core = Jarvis2Core(cfg)
    core.sampler = make_sampler(cfg)
    core.redis = make_fakeredis_queue()
    assert get_archiver_config(cfg)["mode"] == "thread"
    arch = core.init_archiver(str(tmp_path / "samples.hdf5"))
    try:
        assert isinstance(arch, SimpleArchiver)
        count = 0
        while (p := core.sampler.propose_next()) is not None:
            core.sampler.accept_completion(terminal(p))
            core.redis.submit_result(
                {
                    "uuid": p.uuid,
                    "sample_index": p.sample_index,
                    "observables": {"x": 1},
                    "status": "Completed",
                }
            )
            count += 1
    finally:
        arch.stop(wait=True, producers_stopped=True)
    assert arch.records_written == count
    assert len(core.redis.get_archived_uuids(arch.scan_name)) < count


def test_crash_after_feedback_before_archive_retains_recovery_path(tmp_path):
    """Simulate a crash boundary with a surviving Redis and no Archiver commit."""
    from jarvishep2.queue.redis_queue import ARCHIVE_QUEUE
    from jarvishep2.sampling.runtime_checkpoint import prepare_resume
    from jarvishep2.sampling.sample_checkpoint import load_runtime

    cfg = config(tmp_path, "Random")
    cfg["Sampling"]["Bounds"]["point_number"] = 1
    s = make_sampler(cfg)
    q = make_fakeredis_queue()
    s.set_redis(q)
    p = s.propose_next()
    s.flush_batch([p])
    assert q.pull_task_to_inflight("0", timeout=1)["uuid"] == p.uuid
    p.set_status("Completed")
    worker = Stub(_redis=q, worker_config={"completion_feedback": True})
    Worker._stage_and_submit(worker, p)
    assert q.ack_inflight_task("0", p.uuid)
    assert s._drain_completions() == 1
    assert q.r.llen(ARCHIVE_QUEUE) == 1
    path = str(tmp_path / "runtime.pickle")
    s._pickle_writer = Stub(
        wait=lambda: True,
        available=lambda: True,
        submit=lambda payload: atomic_pickle(path, payload) or True,
    )
    assert s.save_checkpoint(force=True)
    state = load_runtime(path, cfg)["sampler_state"]
    restored = make_sampler(cfg)
    restored.restore_checkpoint(state)
    prepare_resume(q, worker_config={}, persisted_count=state["completed_count"])
    assert (
        q.r.llen(ARCHIVE_QUEUE)
        or restored._resume_pending
        or restored.propose_next() is not None
    )
