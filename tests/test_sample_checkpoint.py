"""Completion-based finite sampler snapshots, independent of HDF5/Archiver."""

from collections import Counter
from copy import deepcopy
from pathlib import Path
import pickle
from types import SimpleNamespace

import numpy as np
import pytest

from jarvishep2.distributor import Distributor
from jarvishep2.runtime.core import Jarvis2Core
from jarvishep2.sampling.completion_sampler import PointSetSampler
from jarvishep2.sampling.sample_checkpoint import (
    atomic_pickle, load_runtime, read_pickle,
)

METHODS = ["Grid", "Random", "Bridson", "CSV"]


def config(tmp_path, method, *, enabled=True, selection=None, window=4):
    csv = tmp_path / "points.csv"
    csv.write_text("uuid,x,y\n" + "".join(f"row-{i},{i / 20},0.5\n" for i in range(20)))
    bounds = {
        "Grid": {"seed": 7},
        "Random": {"seed": 7, "point_number": 20},
        "Bridson": {"seed": 7, "radius": 0.2, "max_attempt": 20, "max_worker": window},
        "CSV": {"path": str(csv)},
    }[method]
    return {
        "task_root": str(tmp_path), "scan_name": "completion",
        "Sampling": {
            "Method": method, "Bounds": bounds, "selection": selection,
            "Variables": [
                {"name": name, "distribution": {"type": "Flat", "parameters": {
                    "min": 0, "max": 1, "length": 1, "num": 5,
                }}} for name in ("x", "y")
            ] if method != "CSV" else [],
        },
        "EnvReqs": {"V2": {
            "workers": window, "batch_size": 3,
            "checkpoint": {"enabled": enabled, "heartbeat": 30},
        }},
    }


def make_sampler(cfg):
    sampler = Distributor.set_method(cfg["Sampling"]["Method"])
    sampler.set_config(cfg)
    if sampler.method == "Bridson":
        # The checkpoint tests exercise a precomputed point cloud, not its
        # Poisson-disk construction or external calculator programs.
        sampler._P = np.arange(40, dtype=float).reshape(20, 2) / 40
        sampler.info["NSamples"] = 20
    return sampler


def terminal(sample, status="Completed"):
    return {"uuid": sample.uuid, "sample_index": sample.sample_index, "terminal_status": status}


def publish_builtin(core, payload):
    from jarvishep2.runtime.checkpoint_store import publish
    core.prepare_resume(fresh=True)
    publish(core.checkpoint_file(), dict(payload, task_id=core._checkpoint_task_id),
            dict(scan_id="test", rows=0, failed=0, shards=[]))


def prepare_points(sampler, path):
    from unittest.mock import Mock
    from jarvishep2.runtime.checkpoint_store import _publish_points, publish
    core = Jarvis2Core(sampler.config)
    core.prepare_resume(fresh=True)
    previous = {}

    def submit(payload):
        state = payload["sampler_state"]
        boundary = dict(scan_id="test", rows=state["completed_count"] + state["failed_count"],
                        failed=state["failed_count"], shards=[])
        if isinstance(sampler, PointSetSampler):
            sampler._ensure_grid()
            state["fixed_points"] = True
            payload["_points"] = (sampler._P, sampler._point_uuids)
            _publish_points(path, payload, previous, boundary)
        publish(path, dict(payload, task_id=core._checkpoint_task_id), boundary)
        previous.update(boundary)
        return True

    sampler.configure_checkpoint(checkpoint_file=str(path), writer=Mock(submit=submit))


def snapshot(sampler, path):
    assert sampler.save_checkpoint(force=True)
    return load_runtime(str(path), sampler.config)["sampler_state"]


@pytest.mark.parametrize("method", METHODS)
def test_out_of_order_completion_restores_holes_and_then_new_points(tmp_path, method):
    cfg = config(tmp_path, method)
    sampler = make_sampler(cfg)
    path = tmp_path / method / "checkpoint.sqlite"
    prepare_points(sampler, path)
    samples = [sampler.propose_next() for _ in range(9)]
    for i in [8, 1, 7, 0, 4, 2, 5]:
        assert sampler.accept_completion(terminal(samples[i], "Failed" if i == 4 else "Completed"))
    assert not sampler.accept_completion(terminal(samples[8]))
    state = snapshot(sampler, path)
    assert state["next_sample_index"] == 9
    assert set(state["unfinished"]) == {3, 6}
    assert (state["completed_count"], state["failed_count"]) == (6, 1)

    restored = make_sampler(cfg)
    if isinstance(restored, PointSetSampler):
        restored.prepare_resume_points(str(path), state)
    restored.restore_checkpoint(state)
    for i in (3, 6):
        sample = restored._rebuild_unfinished(i)
        assert sample.uuid == samples[i].uuid
        assert sample.sample_index == i
        np.testing.assert_array_equal(sample.u_coords, samples[i].u_coords)
        assert sample.opera_params == samples[i].opera_params
    expected, actual = sampler.propose_next(), restored.propose_next()
    assert expected.uuid == actual.uuid
    np.testing.assert_array_equal(expected.u_coords, actual.u_coords)
    assert expected.opera_params == actual.opera_params


def test_flat_resume_cleans_only_recomputed_sample(tmp_path):
    from jarvishep2.queue.redis_queue import make_fakeredis_queue
    from jarvishep2.runtime.worker import Worker

    cfg = config(tmp_path, "Grid")
    sampler = make_sampler(cfg)
    done, pending = sampler.propose_next(), sampler.propose_next()
    assert sampler.accept_completion(terminal(done))
    restored = make_sampler(cfg)
    restored.restore_checkpoint(sampler.checkpoint_state())
    replay = restored._rebuild_unfinished(pending.sample_index)
    root = tmp_path / "SAMPLE"
    for point in (done, pending):
        folder = root / point.uuid
        folder.mkdir(parents=True)
        (folder / "old.dat").touch()

    worker = Worker(0, {}, dict(_checkpoint_scan_id="resume", sample_config={
        "store_samples": True, "sample_dirs": str(root), "sample_artifacts": "always",
    }))
    worker._sample_buckets_enabled = False
    worker._redis = make_fakeredis_queue()
    worker._redis.push_task(replay.to_task_dict())
    worker._claimed_task = worker._redis.pull_task_to_inflight("0")
    worker.process_task(worker._claimed_task)
    assert worker._redis.pull_result(timeout=1)["status"] == "Completed"
    assert (root / done.uuid / "old.dat").exists()
    assert not (root / pending.uuid / "old.dat").exists()
    assert (root / pending.uuid / "Sample_running.log").exists()

    (root / "alias").symlink_to(root / done.uuid, target_is_directory=True)
    for uid in ("..", "../SAMPLE", "test", "alias"):
        worker._claimed_task = dict(replay.to_task_dict(), uuid=uid)
        with pytest.raises(ValueError, match="unsafe checkpoint Sample directory"):
            worker.process_task(worker._claimed_task)
    assert (root / done.uuid / "old.dat").exists()


class ReverseQueue:
    """Return newest results first; keep index zero outstanding until the end."""

    def __init__(self, total, sampler):
        self.total, self.sampler = total, sampler
        self.sent, self.pending = [], []
        self.peak = 0

    def read_proc_board(self, role):
        return {}

    def push_task(self, task):
        assert task["sample_index"] in self.sampler._unfinished
        self.sent.append(task)
        self.pending.append(task)
        self.peak = max(self.peak, len(self.pending))

    def push_many_tasks(self, tasks):
        for task in tasks:
            self.push_task(task)

    def poll_feedback_batch(self, limit):
        records = []
        for task in list(reversed(self.pending)):
            if task["sample_index"] == 0 and len(self.sent) < self.total:
                continue
            if len(records) >= limit:
                break
            self.pending.remove(task)
            records.append({
                "uuid": task["uuid"], "sample_index": task["sample_index"],
                "terminal_status": "Failed" if task["sample_index"] == 5 else "Completed",
            })
        return records


@pytest.mark.parametrize("method", METHODS)
def test_disabled_checkpoint_still_consumes_feedback_with_bounded_window(tmp_path, method):
    sampler = make_sampler(config(tmp_path, method, enabled=False))
    total = 25 if method == "Grid" else 20
    queue = ReverseQueue(total, sampler)
    sampler.set_redis(queue)
    sampler.configure_checkpoint(checkpoint_file=str(tmp_path / "checkpoint.sqlite"))
    assert sampler.run_distributed(timeout=2) == total
    assert not sampler._unfinished
    assert sampler._completed_count == total - 1
    assert sampler._failed_count == 1
    assert queue.peak <= sampler._max_inflight
    assert Counter(t["sample_index"] for t in queue.sent) == Counter(range(total))
    assert not (tmp_path / "checkpoint.sqlite").exists()


@pytest.mark.parametrize("method", METHODS)
def test_resume_drains_saved_window_even_with_fewer_workers(tmp_path, method):
    cfg = config(tmp_path, method, window=8)
    original = make_sampler(cfg)
    path = tmp_path / method / "checkpoint.sqlite"
    prepare_points(original, path)
    for _ in range(9):
        original.propose_next()
    state = snapshot(original, path)
    resumed_cfg = deepcopy(cfg)
    resumed_cfg["EnvReqs"]["V2"].update(workers=1, batch_size=1)
    if method == "Bridson":
        resumed_cfg["Sampling"]["Bounds"]["max_worker"] = 1
    restored = make_sampler(resumed_cfg)
    if isinstance(restored, PointSetSampler):
        restored.prepare_resume_points(str(path), state)
    restored.restore_checkpoint(state)
    restored._max_inflight = restored._batch_size = 1
    total = 25 if method == "Grid" else 20
    queue = ReverseQueue(total, restored)
    # Don't delay the replay's first entry: this test isolates the reduced cap.
    queue.total = 0
    restored.set_redis(queue)
    assert restored.run_distributed(timeout=2) == total
    assert queue.peak == 1
    assert not restored._unfinished
    assert Counter(t["sample_index"] for t in queue.sent) == Counter(range(total))


@pytest.mark.parametrize("method", METHODS)
def test_selection_does_not_confuse_source_positions_with_sample_indices(tmp_path, method):
    sampler = make_sampler(config(tmp_path, method, selection="x > 0.4"))
    sample = sampler.propose_next()
    assert sample.sample_index == 0
    assert set(sampler._unfinished) == {0}
    state = sampler.checkpoint_state()
    assert state["next_sample_index"] == 1
    assert sampler.accept_completion(terminal(sample))
    assert state["unfinished"]  # Snapshot is detached from the live state.


@pytest.mark.parametrize("method", METHODS)
def test_rejection_checkpoint_retries_busy_writer_and_resumes_same_point(tmp_path, method):
    from unittest.mock import Mock

    cfg = config(tmp_path, method, selection="x > 0.998")
    if method == "CSV":
        (tmp_path / "points.csv").write_text("x,y\n" + "0,0\n" * 600 + "1,0\n")
    elif method == "Grid":
        cfg["Sampling"]["Variables"][0]["distribution"]["parameters"]["num"] = 700
        cfg["Sampling"]["Variables"][1]["distribution"]["parameters"]["num"] = 1
    elif method == "Random":
        cfg["Sampling"]["Bounds"]["point_number"] = 700
    sampler = make_sampler(cfg)
    if method == "Bridson":
        sampler._P = np.linspace([0., 0.], [1., 1.], 700)
        sampler.info["NSamples"] = len(sampler._P)
    path = tmp_path / "checkpoint.sqlite"
    prepare_points(sampler, path)
    writer = sampler._pickle_writer
    writer.reset_mock()
    writer.submit = Mock(wraps=writer.submit)
    writer.requested.return_value = True
    writer.available.side_effect = [False, True]
    sampler._logger = Mock()

    expected = sampler.propose_next()
    assert expected.sample_index == 0
    writer.wait.assert_not_called()
    writer.submit.assert_called_once()
    warnings = [c for c in sampler._logger.warning.call_args_list if "Sampling.selection" in c.args[0]]
    assert len(warnings) == 1 and warnings[0].args[1] == 256
    state = load_runtime(str(path), cfg)["sampler_state"]
    assert state["next_sample_index"] == 0 and not state["unfinished"]
    restored = make_sampler(cfg)
    if method == "Bridson":
        restored.prepare_resume_points(str(path), state)
    restored.restore_checkpoint(state)
    assert restored._source_position() == 512
    actual = restored.propose_next()
    assert actual.uuid == expected.uuid and actual.opera_params == expected.opera_params
    np.testing.assert_array_equal(actual.u_coords, expected.u_coords)


def test_sparse_csv_flushes_early_without_overfilling_or_polling_per_rejection(tmp_path):
    cfg = config(tmp_path, "CSV", selection="x > 0")
    (tmp_path / "points.csv").write_text("x\n1\n" + "0\n" * 1000 + "2\n3\n")
    sampler = make_sampler(cfg)
    sampler._max_inflight = 2
    sends, polls = [], []

    class Queue(ReverseQueue):
        def push_task(self, task):
            sends.append(sampler._source_position())
            super().push_task(task)

        def poll_feedback_batch(self, limit):
            polls.append(sampler._source_position())
            return super().poll_feedback_batch(limit)

    queue = Queue(3, sampler)
    sampler.set_redis(queue)
    assert sampler.run_distributed(timeout=2) == 3
    assert sends == [257, 1002, 1003] and polls == [0, 1002, 1003]
    assert queue.peak == 2 and not sampler._unfinished
    assert [t["sample_index"] for t in queue.sent] == [0, 1, 2]


def test_rejections_honor_stop_and_drain_without_faking_csv_eof(tmp_path):
    cfg = config(tmp_path, "CSV", selection="x > 0")
    (tmp_path / "points.csv").write_text("x\n" + "0\n" * 600 + "1\n")
    sampler = make_sampler(cfg)
    sampler.set_interrupt_check(lambda: True)
    with pytest.raises(KeyboardInterrupt):
        sampler.propose_next()
    assert sampler._source_position() == 256

    sampler = make_sampler(cfg)
    manager = SimpleNamespace(state=SimpleNamespace(mode="draining"))
    sampler.set_redis(SimpleNamespace(_general_manager=manager))
    assert sampler.propose_next() is None
    assert sampler._source_position() == 256 and not sampler._records_exhausted
    restored = make_sampler(cfg)
    restored.restore_checkpoint(sampler.checkpoint_state())
    assert restored.propose_next().opera_params == {"x": 1}


def test_random_resume_does_not_depend_on_global_numpy_state(tmp_path):
    sampler = make_sampler(config(tmp_path, "Random"))
    sampler.propose_next()
    state = sampler.checkpoint_state()
    expected = sampler.propose_next()
    np.random.seed(999)
    np.random.random(100)
    restored = make_sampler(sampler.config)
    restored.restore_checkpoint(state)
    np.testing.assert_array_equal(restored.propose_next().u_coords, expected.u_coords)


def test_grid_checkpoint_seeks_past_rejections_without_point_file(tmp_path):
    cfg = config(tmp_path, "Grid", selection="x > 0.4")
    sampler = make_sampler(cfg)
    path = tmp_path / "checkpoint.sqlite"
    prepare_points(sampler, path)
    first = sampler.propose_next()
    state = snapshot(sampler, path)
    assert state["source_state"] == {"index": 11}
    assert state["unfinished"][0] == {"point_index": 10, "uuid": first.uuid}
    assert not list(tmp_path.glob("points-*.pickle"))
    restored = make_sampler(cfg)
    restored.restore_checkpoint(state)
    np.testing.assert_array_equal(restored._rebuild_unfinished(0).u_coords, first.u_coords)
    expected, actual = sampler.propose_next(), restored.propose_next()
    assert (actual.uuid, actual.sample_index) == (expected.uuid, 1)
    np.testing.assert_array_equal(actual.u_coords, expected.u_coords)
    altered = deepcopy(state)
    altered["unfinished"][0]["point_index"] = 9
    with pytest.raises(ValueError, match="unfinished UUID"):
        make_sampler(cfg).restore_checkpoint(altered)
    state["source_state"]["index"] = 26
    with pytest.raises(ValueError, match="Grid cursor"):
        make_sampler(cfg).restore_checkpoint(state)


def test_bridson_fixed_dataset_is_written_once_and_resume_never_generates_points(tmp_path, monkeypatch):
    method = "Bridson"
    sampler = make_sampler(config(tmp_path, method))
    path = tmp_path / method / "checkpoint.sqlite"
    prepare_points(sampler, path)
    try:
        all_path = path.with_name(f"points-{sampler._dataset_id}.pickle")
        original = all_path.read_bytes()
        for _ in range(4):
            sample = sampler.propose_next()
            sampler.accept_completion(terminal(sample))
        sampler.save_checkpoint(force=True)
    finally:
        sampler.shutdown_checkpointing()
    assert all_path.read_bytes() == original
    payload = load_runtime(str(path), sampler.config)
    restored = make_sampler(sampler.config)
    monkeypatch.setattr(restored, "initialize", lambda **kwargs: pytest.fail("regenerated point set"))
    restored._P = None
    restored.prepare_resume_points(str(path), payload["sampler_state"])
    restored.restore_checkpoint(payload["sampler_state"])
    assert restored.propose_next().sample_index == 4


def test_runtime_size_depends_on_unfinished_not_completed_history(tmp_path):
    sampler = make_sampler(config(tmp_path, "Random"))
    sample = sampler.propose_next()
    before = len(pickle.dumps(sampler.checkpoint_state()))
    sampler._accepted_index = sampler._index = 10_000_001
    sampler._completed_count = 10_000_000
    after = len(pickle.dumps(sampler.checkpoint_state()))
    assert after < before + 64
    assert set(sampler._unfinished) == {sample.sample_index}


def test_busy_writer_skips_capture_without_blocking_sampler(tmp_path, monkeypatch):
    sampler = make_sampler(config(tmp_path, "Random"))
    path = tmp_path / "checkpoint.sqlite"
    prepare_points(sampler, path)
    writer = sampler._pickle_writer
    writer.available.return_value = False
    writer.requested.return_value = True
    monkeypatch.setattr(sampler, "checkpoint_state", lambda: pytest.fail("captured while writer busy"))
    assert not sampler.save_checkpoint()
    assert sampler.propose_next().sample_index == 0
    assert load_runtime(str(path), sampler.config)["sampler_state"]["next_sample_index"] == 0


def test_runtime_resume_refuses_missing_legacy_and_changed_configuration(tmp_path):
    cfg = config(tmp_path, "Random")
    core = Jarvis2Core(cfg)
    with pytest.raises(FileNotFoundError):
        core.prepare_resume(resume=True)
    path = Path(core.checkpoint_file())
    atomic_pickle(str(path), {"format": "jarvis-hep.v2-distributed"})
    with pytest.raises(ValueError, match="format"):
        core.prepare_resume(resume=True)
    path.unlink()
    sampler = make_sampler(cfg)
    prepare_points(sampler, path)
    sampler.shutdown_checkpointing()
    core.prepare_resume(resume=True)
    core.config["Sampling"]["Bounds"]["seed"] = 8
    with pytest.raises(ValueError, match="configuration"):
        core.prepare_resume(resume=True)


def test_checkpoint_and_restore_never_read_database_state(tmp_path, monkeypatch):
    import jarvishep2.runtime._resume_service as resume

    def forbidden(*args, **kwargs):
        pytest.fail("finite sampler checkpoint touched the database")

    monkeypatch.setattr(resume, "read_persisted_sample_index_state", forbidden)
    monkeypatch.setattr(resume, "read_persisted_outcome_counts", forbidden)
    core = Jarvis2Core(config(tmp_path, "Random"))
    sampler = make_sampler(core.config)
    sample = sampler.propose_next()
    sampler.accept_completion(terminal(sample, "Failed"))
    core._resume_checkpoint_payload = {"sampler_state": sampler.checkpoint_state()}
    core._load_persisted_database_state(str(tmp_path / "missing-DATABASE"))
    assert core._persisted_records_count == core._persisted_failed_count == 1
    core.sampler = sampler
    core._resume_policy = "resume"
    assert core._resumed_record_base() == 0


def test_completion_arriving_during_deadline_check_is_consumed(tmp_path):
    from unittest.mock import Mock

    sampler = make_sampler(config(tmp_path, "Random", enabled=False))
    point = sampler.propose_next()
    queue = ReverseQueue(1, sampler)
    sampler.set_redis(queue)
    sampler._feedback_wait = Mock()
    sampler._feedback_wait.remaining.return_value = -1
    queue.poll_feedback_batch = Mock(side_effect=[[], [terminal(point)]])
    sampler._sampling_tick()
    assert sampler._completed_count == 1 and not sampler._unfinished
    sampler._feedback_wait.restart.assert_called_once()


def test_bad_counters_or_feedback_do_not_silently_advance(tmp_path):
    sampler = make_sampler(config(tmp_path, "Random"))
    sample = sampler.propose_next()
    with pytest.raises(ValueError, match="index"):
        sampler.accept_completion({**terminal(sample), "sample_index": 99})
    assert sample.sample_index in sampler._unfinished
    state = sampler.checkpoint_state()
    state["completed_count"] = 1
    with pytest.raises(ValueError, match="partition"):
        make_sampler(sampler.config).restore_checkpoint(state)


@pytest.mark.parametrize("method", METHODS)
def test_worker_blueprint_requires_completion_feedback_even_without_checkpoint(tmp_path, method):
    from jarvishep2.runtime.worker_config import build_worker_config

    blueprint = build_worker_config(
        config(tmp_path, method, enabled=False), task_result_dir=str(tmp_path),
        extra={"publish_feedback": False, "completion_feedback": False},
    )
    assert blueprint["publish_feedback"] is True
    assert blueprint["completion_feedback"] is True


@pytest.mark.parametrize("status", ["Completed", "Failed"])
def test_worker_reports_terminal_identity_independently_of_archive_ack(status):
    from jarvishep2.runtime.worker import Worker

    events = []
    queue = SimpleNamespace(
        submit_result=lambda info: events.append(("archive", info)),
        publish_feedback=lambda info: events.append(("feedback", info)),
    )
    worker = SimpleNamespace(_redis=queue, worker_config={"completion_feedback": True})
    sample = SimpleNamespace(
        uuid="point-3", sample_index=3, status=status,
        to_info_dict=lambda: {"uuid": "point-3", "status": status},
    )
    Worker._stage_and_submit(worker, sample)
    assert events[-1] == ("feedback", {
        "uuid": "point-3", "sample_index": 3, "terminal_status": status,
    })


@pytest.mark.parametrize("damage", ["missing", "corrupt", "different-dataset"])
def test_missing_or_damaged_fixed_dataset_refuses_resume(tmp_path, damage):
    sampler = make_sampler(config(tmp_path, "Bridson"))
    path = tmp_path / "checkpoint.sqlite"
    prepare_points(sampler, path)
    sampler.shutdown_checkpointing()
    state = load_runtime(str(path), sampler.config)["sampler_state"]
    all_path = path.with_name(f"points-{sampler._dataset_id}.pickle")
    if damage == "missing":
        all_path.unlink()
    elif damage == "corrupt":
        all_path.write_bytes(b"not a pickle")
    else:
        payload = read_pickle(str(all_path))
        payload["dataset_id"] = "a-different-point-set"
        atomic_pickle(str(all_path), payload)
    with pytest.raises((OSError, ValueError, pickle.UnpicklingError)):
        make_sampler(sampler.config).prepare_resume_points(str(path), state)
    assert load_runtime(str(path), sampler.config)["sampler_state"] == state


def test_csv_changed_source_is_rejected_without_overwriting_runtime(tmp_path):
    cfg = config(tmp_path, "CSV")
    sampler = make_sampler(cfg)
    core = Jarvis2Core(cfg)
    path = Path(core.checkpoint_file())
    prepare_points(sampler, path)
    sampler.shutdown_checkpointing()
    original = path.read_bytes()
    source = Path(cfg["Sampling"]["Bounds"]["path"])
    source.write_text(source.read_text().replace("0.5", "0.6"))
    with pytest.raises(ValueError, match="CSV source file changed"):
        core.prepare_resume(resume=True)
        core._import_sampler_checkpoint_state(make_sampler(cfg))
    assert core._resume_policy == "resume"
    core.prompt_resume_from_checkpoint = lambda _: False
    with pytest.raises(ValueError, match="preserved"):
        core.prepare_resume()
    assert path.read_bytes() == original


def test_snapshot_failure_keeps_the_previous_atomic_pickle(tmp_path, monkeypatch):
    import jarvishep2.sampling.sample_checkpoint as storage

    path = tmp_path / "checkpoint.sqlite"
    atomic_pickle(str(path), {"previous": 1})
    original = path.read_bytes()

    def fail_dump(*args, **kwargs):
        raise OSError("injected write failure")

    monkeypatch.setattr(storage.pickle, "dump", fail_dump)
    with pytest.raises(OSError):
        atomic_pickle(str(path), {"next": 2})
    assert path.read_bytes() == original
    assert not list(tmp_path.glob(".pickle-*.tmp"))


def _adaptive_config(tmp_path):
    return {
        "task_root": str(tmp_path),
        "scan_name": "adaptive",
        "Sampling": {
            "Method": "AdaptiveBridson",
            "Bounds": {
                "target_expression": "r2",
                "target_value": 0.04,
                "initial_radius": 0.1,
                "seed": 3,
            },
            "Variables": [
                {"name": name, "distribution": {"type": "Flat", "parameters": {
                    "min": 0, "max": 1,
                }}} for name in ("x", "y")
            ],
        },
        "EnvReqs": {"V2": {"workers": 1, "checkpoint": {"enabled": True, "heartbeat": 30}}},
    }


class _Heartbeat:
    """In-process stand-in: the scan only observes a due flag and an idle slot."""

    def __init__(self):
        self.flag = False
        self.idle = True
        self.payloads = []
        self.waits = 0

    def requested(self):
        return self.flag

    def wait(self, timeout=10.0):
        self.waits += 1
        return True

    def available(self):
        return self.idle

    def submit(self, payload):
        assert self.idle
        self.payloads.append(payload)
        self.flag = False
        return True


def test_adaptive_bridson_heartbeat_skips_copy_and_ignores_redis(tmp_path):
    from jarvishep2.Sampling.adaptive_bridson import AdaptiveBridsonSampler, LevelSetPoint

    sampler = AdaptiveBridsonSampler()
    sampler.set_config(_adaptive_config(tmp_path))
    writer = _Heartbeat()
    sampler.configure_checkpoint(checkpoint_file=str(tmp_path / "checkpoint.sqlite"), writer=writer)
    assert writer.waits == 1
    assert len(writer.payloads) == 1

    sampler._points = [LevelSetPoint(u=[0.2, 0.3], x={"x": 0.2, "y": 0.3}, f=0.04, uuid="p1")]
    sampler._uuid_to_index = {"p1": 0}
    sampler._pending_uuids = {"p1"}
    sampler._accepted_index = 1
    sampler._radius = 0.05
    sampler._last_densify_new = 4
    sampler._last_densify_attempted = True

    def forbidden_copy():
        pytest.fail("idle heartbeat copied AdaptiveBridson state")

    original = sampler.checkpoint_state
    sampler.checkpoint_state = forbidden_copy
    try:
        assert sampler.save_checkpoint() is False
        writer.flag = True
        writer.idle = False
        assert sampler.save_checkpoint() is False
        assert sampler.checkpoint_at_barrier(reason="als_generation_0") is False
    finally:
        sampler.checkpoint_state = original
    assert writer.waits == 1
    assert len(writer.payloads) == 1

    class BoomRedis:
        def __getattr__(self, name):
            raise AssertionError(f"checkpoint touched redis.{name}")

    sampler.redis = BoomRedis()
    writer.idle = True
    writer.flag = True
    assert sampler.save_checkpoint() is True
    payload = writer.payloads[-1]
    assert payload["format"] == "jarvis-hep.sampler-pickle"
    assert payload["method"] == "adaptivebridson"
    assert "persistence" not in payload
    point = payload["sampler_state"]["points"][0]
    assert point["uuid"] == "p1"
    assert point["f"] == 0.04
    assert payload["sampler_state"]["pending_uuids"] == ["p1"]
    assert payload["sampler_state"]["last_densify_new"] == 4
    assert writer.waits == 1

    restored = AdaptiveBridsonSampler()
    restored.set_config(sampler.config)
    restored.restore_checkpoint(payload["sampler_state"])
    assert restored._points[0].f == 0.04
    assert restored._points[0].uuid == "p1"
    assert restored._pending_uuids == {"p1"}
    assert restored._radius == 0.05
    assert restored._last_densify_new == 4
    assert restored._last_densify_attempted is True
    assert restored._accepted_index == 1


def test_adaptive_bridson_resume_reads_sqlite_not_hdf5(tmp_path, monkeypatch):
    import jarvishep2.runtime._resume_service as resume
    from jarvishep2.Sampling.adaptive_bridson import AdaptiveBridsonSampler, LevelSetPoint
    from jarvishep2.runtime.worker_config import build_worker_config
    from jarvishep2.sampling.sample_checkpoint import uses_completion_feedback, uses_sample_checkpoint

    def forbidden(*_args, **_kwargs):
        pytest.fail("AdaptiveBridson resume inspected the HDF5 database")

    monkeypatch.setattr(resume, "read_persisted_sample_index_state", forbidden)
    monkeypatch.setattr(resume, "read_persisted_outcome_counts", forbidden)
    cfg = _adaptive_config(tmp_path)
    assert uses_sample_checkpoint(cfg) is True
    assert uses_completion_feedback(cfg) is False
    blueprint = build_worker_config(
        cfg, task_result_dir=str(tmp_path),
        extra={"publish_feedback": False, "completion_feedback": False},
    )
    assert blueprint["publish_feedback"] is True
    assert blueprint["completion_feedback"] is False

    core = Jarvis2Core(cfg)
    assert core.checkpoint_file().endswith("AdaptiveBridson/checkpoint.sqlite")
    sampler = AdaptiveBridsonSampler()
    sampler.set_config(core.config)
    sampler._points = [LevelSetPoint(u=[0.2, 0.3], x={"x": 0.2, "y": 0.3}, f=0.11, uuid="kept")]
    sampler._uuid_to_index = {"kept": 0}
    sampler._accepted_index = 1
    database = tmp_path / "DATABASE" / "samples.hdf5"
    database.parent.mkdir()
    database.write_bytes(b"not an hdf5 file")
    publish_builtin(core, {
        "format": "jarvis-hep.sampler-pickle",
        "version": 1,
        "method": "adaptivebridson",
        "config_id": sampler._config_id,
        "integrity": {},
        "sampler_state": sampler.checkpoint_state(),
    })
    core.prepare_resume(resume=True)
    core._load_persisted_database_state(str(database.parent))
    assert database.read_bytes() == b"not an hdf5 file"
    assert core._resume_policy == "resume"
    assert core._persisted_uuids == set()
    assert core._persisted_index_prefix == 0
    restored = AdaptiveBridsonSampler()
    restored.set_config(core.config)
    assert core._import_sampler_checkpoint_state(restored) is True
    assert restored._points[0].uuid == "kept"
    assert restored._points[0].f == 0.11


def test_csv_multiline_checkpoint_counts_records(tmp_path):
    cfg = config(tmp_path, "CSV")
    (tmp_path / "points.csv").write_text('uuid,x,y,note\na,0,1,"two\nlines"\nb,1,0,end\n')
    sampler = make_sampler(cfg)
    assert sampler._row_count == 2
    sampler.propose_next()
    restored = make_sampler(cfg)
    restored.restore_checkpoint(sampler.checkpoint_state())
    assert restored.propose_next().uuid == "b"


def test_cloud_delta_prune_rollback_and_rng(tmp_path):
    from jarvishep2.runtime.checkpoint_cloud import CloudChanges, FIELDS
    from jarvishep2.runtime.checkpoint_store import load, publish
    from jarvishep2.sampling.adaptive_bridson import AdaptiveBridsonSampler, LevelSetPoint

    sampler = AdaptiveBridsonSampler()
    sampler.set_config(_adaptive_config(tmp_path))
    sampler._points = [LevelSetPoint([u, u], {}, 0.05, str(i)) for i, u in enumerate([0.1, 0.8])]
    sampler._submitted_u_keys = {sampler._u_key(p.u) for p in sampler._points}
    sampler._accepted_index = 2
    path = tmp_path / "checkpoint.sqlite"

    def frozen():
        state = sampler.export_runtime_state(compact=True)
        state["cloud_sizes"] = {name: len(getattr(sampler, "_" + name)) for name in FIELDS}
        return dict(sampler_state=state, _cloud=CloudChanges.freeze(sampler, sampler._cloud_changes))

    publish(path, frozen(), {})
    sampler._cloud_changes = CloudChanges()
    sampler._prune_to_indices([1])
    sampler._register_cores([0])
    sampler._fill_pass += 1
    delta = frozen()
    assert not delta["_cloud"]["points"] and not delta["_cloud"]["submitted_u_keys"]
    with pytest.raises(ZeroDivisionError):
        publish(path, delta, {}, validate=lambda: 1 / 0)
    assert load(path, hydrate_cloud=False)["sampler_state"]["points"] is None
    assert len(load(path)["sampler_state"]["points"]) == 2
    publish(path, delta, {})
    restored = AdaptiveBridsonSampler()
    restored.set_config(sampler.config)
    restored.restore_checkpoint(load(path)["sampler_state"])
    assert restored._points == sampler._points
    assert restored._submitted_u_keys == sampler._submitted_u_keys
    assert restored._accumulated_core_uuids == {"1"}
    np.testing.assert_array_equal(restored._fill_rng(1).random(5), sampler._fill_rng(1).random(5))


def test_legacy_free_workflow_identity_covers_libdeps_and_resolved_files(tmp_path):
    from jarvishep2.runtime.checkpoint_store import bind_evaluation_files, publish
    from jarvishep2.sampling.sample_checkpoint import FORMAT, VERSION, config_identity

    cfg = config(tmp_path, "Random")
    tool = tmp_path / "evaluate"
    tool.write_bytes(b"first")
    cfg["LibDeps"] = {"path": str(tmp_path), "make_parallel": 1,
                      "registered_executables": [{"name": "tool", "source": str(tool)}]}
    core = Jarvis2Core(cfg)
    core.prepare_resume()
    core.init_command_parser()
    bind_evaluation_files(core)
    path = Path(core.checkpoint_file()).with_name("checkpoint.sqlite")
    publish(path, dict(format=FORMAT, version=VERSION, config_id=config_identity(core.config),
                       method="random", sampler_state={}, task_id=core._checkpoint_task_id,
                       evaluation_files=core._checkpoint_files_id), {})
    cfg["LibDeps"]["make_parallel"] = 8
    cfg.setdefault("Runtime", {})["workers"] = 8
    again = Jarvis2Core(cfg)
    again.prepare_resume(resume=True)
    again.init_command_parser()
    bind_evaluation_files(again)
    tool.write_bytes(b"other")
    with pytest.raises(ValueError, match="registered executables"):
        bind_evaluation_files(again)
    cfg["LibDeps"]["path"] = str(tmp_path / "changed")
    with pytest.raises(ValueError, match="workflow"):
        Jarvis2Core(cfg).prepare_resume(resume=True)


@pytest.mark.parametrize("uuid_column", [True, False])
def test_blank_csv_records_do_not_move_the_cursor(tmp_path, uuid_column):
    cfg = config(tmp_path, "CSV")
    header = " uuid ,x,y" if uuid_column else "id,x,y"
    (tmp_path / "points.csv").write_text(header + '\n\na,0,1\n\nb,1,0\n\n')
    sampler = make_sampler(cfg)
    assert sampler._row_count == (2 if uuid_column else None)
    assert sampler.propose_next().opera_params["x"] == 0
    state = sampler.checkpoint_state()
    restored = make_sampler(cfg)
    restored.restore_checkpoint(state)
    assert restored.propose_next().opera_params["x"] == 1
    assert restored.propose_next() is None
    assert restored._row_count == 2
    state["source_state"].pop("logical_records")
    with pytest.raises(ValueError, match="ambiguous"):
        make_sampler(cfg).restore_checkpoint(state)


def test_whitespace_in_method_uses_lazy_writer(tmp_path):
    from unittest.mock import Mock
    from jarvishep2.runtime.factory import TaskFactory
    from jarvishep2.runtime.checkpoint_policy import CheckpointPolicy
    core = Jarvis2Core(config(tmp_path, "Random"))
    core.sampler = make_sampler(core.config)
    core.config["Sampling"]["Method"] = " Random "
    core.factory = Mock(spec=TaskFactory)
    core.factory.manager = SimpleNamespace()
    core.start_runtime_checkpoint()
    assert isinstance(core.checkpoint_process, CheckpointPolicy)
    assert core.checkpoint_process.writer is None


@pytest.mark.parametrize("name", ["checkpoint.sqlite", "runtime.pickle", "state.pkl"])
def test_disabled_checkpoint_refuses_existing_output(tmp_path, name):
    core = Jarvis2Core(config(tmp_path, "Random", enabled=False))
    core.prepare_resume()
    path = Path(core.checkpoint_file()).with_name(name)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"original")
    with pytest.raises(ValueError, match="enabled=false"):
        core.prepare_resume(resume=True)
    with pytest.raises(ValueError, match="preserved"):
        core.prepare_resume()
    core.prepare_resume(fresh=True)
    assert path.read_bytes() == b"original"


@pytest.mark.parametrize("name", ["state.pkl", "runtime.pickle", "all.pickle", "nested_engine.pkl"])
def test_builtin_refuses_old_files_without_deserializing(tmp_path, name, monkeypatch):
    core = Jarvis2Core(config(tmp_path, "Grid"))
    path = Path(core.checkpoint_file()).with_name(name)
    path.parent.mkdir(parents=True)
    path.write_bytes(b"original")
    monkeypatch.setattr(pickle, "load", lambda *a: pytest.fail("read legacy pickle"))
    for explicit in (False, True):
        with pytest.raises(ValueError, match="unsupported checkpoint format"):
            core.prepare_resume(resume=explicit)
    assert path.read_bytes() == b"original"


def test_csv_uuid_validation_spills_only_during_setup(tmp_path, monkeypatch):
    import sqlite3
    from jarvishep2.io import resume_index

    opened = []

    class TrackedDiskSet(resume_index.DiskSet):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            opened.append(self)  # Keep alive to verify explicit cleanup, even on errors.

    monkeypatch.setattr(resume_index, "DiskSet", TrackedDiskSet)
    cfg = config(tmp_path, "CSV")
    cfg["Sampling"]["Bounds"]["uuid_column"] = "id"
    path = tmp_path / "points.csv"
    limit = resume_index.RAM_LIMIT
    rows = "x, id \n" + "".join(f"{i},p{i}\n" for i in range(limit))
    path.write_text(rows + "1,\n2\n")
    assert make_sampler(cfg)._row_count == limit + 2
    assert not opened

    rows += "1,extra\n"
    path.write_text(rows)
    sampler = make_sampler(cfg)
    assert sampler._row_count == limit + 1
    assert len(opened) == 1
    with pytest.raises(sqlite3.ProgrammingError, match="closed"):
        len(opened[0])
    assert sampler.propose_next().uuid == "p0"
    assert len(opened) == 1

    for uid in ("p0", "extra"):
        path.write_text(rows + f"\n2, {uid} \n")
        with pytest.raises(ValueError, match=f"Duplicate CSV uuid found at row {limit + 2}: {uid}"):
            make_sampler(cfg)
        with pytest.raises(sqlite3.ProgrammingError, match="closed"):
            len(opened[-1])
    assert len(opened) == 3


def test_no_uuid_csv_does_not_parse_records_at_startup(tmp_path, monkeypatch):
    from jarvishep2.sampling.csv_sampler import CSVSampler
    cfg = config(tmp_path, "CSV")
    (tmp_path / "points.csv").write_text("x,y\n1,2\n3,4\n")
    monkeypatch.setattr(CSVSampler, "_source_rows", lambda *a, **kw: pytest.fail("extra pass"))
    assert make_sampler(cfg)._row_count is None
