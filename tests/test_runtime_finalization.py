"""Shutdown failure boundaries and Archiver configuration."""
from __future__ import annotations

from pathlib import Path
import signal
from types import SimpleNamespace
from unittest import mock

import pytest

from jarvishep2.io import database
from jarvishep2.io.archiver import ArchiverProcess, SimpleArchiver
from jarvishep2.redis_queue import make_fakeredis_queue
from jarvishep2.runtime._runtime_supervisor import _RuntimeSupervisor
from jarvishep2.runtime.factory import TaskFactory


def _rows(path: Path, indices, *, tag="new"):
    database.SimpleHDF5Writer(str(path)).add_records([
        {"sample_index": index, "uuid": f"{tag}-{index}", "value": tag} for index in indices
    ])


def _records(root):
    return [row for path in database.discover_samples_hdf5_shards(str(root))
            for row in database.SimpleHDF5Writer(path).read_records()]


def _core():
    return SimpleNamespace(
        _shutdown_done=False, _interrupt_requested=False, _scan_completed=True,
        config={"Sampling": {"Method": "Grid"}},
        sampler=mock.Mock(uses_indexed_resume=True, _accepted_index=3),
        archiver=None, factory=mock.Mock(), redis=mock.Mock(), _logger=mock.Mock(),
        _finalize_sample_buckets=mock.Mock(), _archiver_records_written=mock.Mock(return_value=3),
        _resolve_database_dir=mock.Mock(return_value="unused"), write_run_summary=mock.Mock(),
        _release_redis_control_lock=mock.Mock(), _stop_managed_redis=mock.Mock(),
    )


def test_ctrl_c_during_shutdown_skips_only_compression(tmp_path):
    core = _core()
    core._signal_handlers_installed = False
    core._previous_signal_handlers = {}
    core._shutdown_in_progress = True
    core._user_interrupt = False
    core.archiver = ArchiverProcess({}, db_path=str(tmp_path / "db"), sample_root=str(tmp_path))
    runtime = _RuntimeSupervisor(core)
    with mock.patch("signal.signal") as install:
        runtime._install_control_signal_handlers()
        handler = next(c.args[1] for c in install.call_args_list if c.args[0] == signal.SIGINT)
        handler(signal.SIGINT, None)
        handler(signal.SIGINT, None)
    assert core.archiver.skip_final_packing.value
    assert not core.archiver._cancel_packing.is_set()
    assert not core._interrupt_requested


def test_summary_failure_still_releases_lock_and_stops_workers():
    core = _core()
    factory, redis = core.factory, core.redis
    core.write_run_summary.side_effect = OSError("disk full")
    with pytest.raises(RuntimeError, match="run_summary write.*disk full"):
        _RuntimeSupervisor(core).shutdown(write_run_summary=True)
    core._release_redis_control_lock.assert_called_once()
    redis.clear_runtime_metadata_path.assert_called_once()
    factory.shutdown.assert_called_once_with(wait=True)
    core._stop_managed_redis.assert_called_once()
    assert core._shutdown_done is False
    _RuntimeSupervisor(core).shutdown()
    assert core._shutdown_done is True


def test_slow_interrupt_waits_once_and_keeps_writer_evidence():
    core = _core()
    core._user_interrupt = core._interrupt_requested = True
    core._scan_completed = False
    core.factory = factory = TaskFactory()
    factory.manager = mock.Mock()
    factory.manager.state.phase = "running"
    factory.guard = mock.Mock()
    factory.redis = core.redis
    factory.request_worker_shutdown = mock.Mock()
    worker = mock.Mock(management_pools={"Echo": 1, "Next": 2}, _writer_pids=[999, 123, -1])
    worker.is_alive.return_value = True
    factory.workers = [worker]
    factory._force_stop_worker = mock.Mock(side_effect=lambda w: setattr(w.is_alive, "return_value", False))
    with mock.patch.object(factory, "quiesce_workers", wraps=factory.quiesce_workers) as stop:
        _RuntimeSupervisor(core).shutdown()
    stop.assert_called_once_with(interrupted=True, timeout=5.0)
    factory._force_stop_worker.assert_called_once_with(worker)
    factory.guard.finish.assert_not_called()
    assert not factory.drained and not factory.closed
    assert worker._writer_pids == [999, 123, -1]
    assert "Echo PGID 123" in core._interrupt_warning and "Next PGID unknown" in core._interrupt_warning
    assert "999" not in core._interrupt_warning
    core._logger.warning.assert_called_once()
    core._release_redis_control_lock.assert_called_once()
    core._stop_managed_redis.assert_called_once()
    core._finalize_sample_buckets.assert_not_called()


def test_resume_without_new_points_keeps_the_existing_run_summary(tmp_path, subtests):
    from jarvishep2.runtime.core import Jarvis2Core
    cases = (
        # policy, restored points, points counted now, summary exists, summary kept
        ("resume", 0, 0, True, True),    # nested and MCMC restore no point count
        ("resume", 16, 16, True, True),  # Grid, Random, Bridson and CSV restore it
        ("resume", 16, 20, True, False),
        ("resume", 0, 0, False, False),
        ("fresh", 0, 0, True, False),
    )
    for number, (policy, restored, counted, exists, kept) in enumerate(cases):
        with subtests.test(policy=policy, restored=restored, counted=counted, exists=exists):
            output = tmp_path / str(number)
            output.mkdir()
            files = {kind: output / f"run_summary.{kind}" for kind in ("json", "csv", "txt")}
            if exists:
                for path in files.values():
                    path.write_text("previous")
            core = Jarvis2Core({"Sampling": {"Method": "Grid"}, "task_result_dir": str(output)})
            core._resume_policy, core._persisted_records_count = policy, restored
            core.factory = mock.Mock(workers=[])
            core.factory.get_run_metrics.return_value = {"submitted": counted, "ok": counted, "failed": 0}
            paths = core.write_run_summary()
            assert paths == {kind: str(path) for kind, path in files.items()}
            assert all((path.read_text() == "previous") == kept for path in files.values())


def test_archiver_timeout_forces_cleanup_and_reports_unclean_exit_on_retry():
    core = _core()
    factory = core.factory
    archiver = mock.Mock(spec=ArchiverProcess)
    archiver.stop.return_value = False
    archiver.is_alive.side_effect = [True, True, False, False]
    core.archiver = archiver
    with pytest.raises(RuntimeError, match="Archiver did not stop"):
        _RuntimeSupervisor(core).shutdown(write_run_summary=True)
    with pytest.raises(RuntimeError, match="previous Archiver exit was unclean"):
        _RuntimeSupervisor(core).shutdown()
    archiver.terminate.assert_called_once()
    factory.shutdown.assert_called_once()
    core.write_run_summary.assert_called_once()
    assert core._stop_managed_redis.call_count == 2


def test_stop_exception_still_finishes_other_cleanup():
    core = _core()
    core.factory = factory = mock.Mock(spec=TaskFactory)
    factory.quiesce_workers.return_value = True
    core.archiver = mock.Mock()
    core.archiver.stop.side_effect = OSError("writer close error")
    with pytest.raises(RuntimeError, match="writer close error"):
        _RuntimeSupervisor(core).shutdown(write_run_summary=True)
    factory.quiesce_workers.assert_called_once_with()
    core.archiver.stop.assert_called_once_with(wait=True, drain=True, producers_stopped=True)
    factory.shutdown.assert_called_once()
    core._release_redis_control_lock.assert_called_once()
    core.write_run_summary.assert_called_once()


def test_thread_stop_retains_live_thread_and_does_not_close_its_writer():
    archiver = object.__new__(SimpleArchiver)
    thread = mock.Mock()
    thread.is_alive.return_value = True
    archiver._thread = thread
    archiver._stop_event = mock.Mock()
    archiver.processor = mock.Mock()
    with mock.patch.object(archiver, "drain") as drain:
        assert archiver.stop(wait=True) is False
    drain.assert_not_called()
    archiver.processor.writer.close.assert_not_called()
    assert archiver._thread is thread and archiver.is_alive()


def test_archiver_stop_drains_queued_tail_without_blocking_after_workers_stop(tmp_path):
    redis = make_fakeredis_queue()
    db_path = tmp_path / "DATABASE" / "samples.hdf5"
    archiver = SimpleArchiver(
        redis, str(db_path), sample_root=str(tmp_path / "SAMPLE"),
        archiver_config={"batch_size": 200, "pack_buckets": False},
    )
    redis.submit_result({"uuid": "tail", "observables": {"x": 1}})
    try:
        with mock.patch.object(redis, "_blpop", side_effect=AssertionError("blocking drain")):
            assert archiver.stop(producers_stopped=True)
        assert [row["uuid"] for row in _records(db_path.parent)] == ["tail"]
        assert db_path.with_suffix(".csv").is_file()
    finally:
        redis.close()


def test_original_run_failure_is_not_masked_by_shutdown_error():
    from jarvishep2.runtime.core import Jarvis2Core
    core = Jarvis2Core({"Sampling": {"Method": "Grid"}})
    with mock.patch.object(core, "prepare_resume"), \
         mock.patch.object(core, "_install_control_signal_handlers"), \
         mock.patch.object(core, "_restore_control_signal_handlers"), \
         mock.patch.object(core, "bootstrap_distributed_runtime", side_effect=ValueError("original")), \
         mock.patch.object(core, "shutdown", side_effect=RuntimeError("cleanup")) as shutdown:
        with pytest.raises(ValueError, match="original"):
            core._run_configured()
    shutdown.assert_called_once()


def test_completed_scan_emits_plots_after_archiver_publishes_csv():
    from jarvishep2.runtime.core import Jarvis2Core
    from jarvishep2.run_outcome import RunOutcome
    core = Jarvis2Core({"Sampling": {"Method": "Grid"}})
    calls = []
    with mock.patch.object(core, "prepare_resume"), \
         mock.patch.object(core, "_install_control_signal_handlers"), \
         mock.patch.object(core, "_restore_control_signal_handlers"), \
         mock.patch.object(core, "bootstrap_distributed_runtime"), \
         mock.patch.object(core, "run_distributed_scan", return_value=1), \
         mock.patch.object(core, "_wait_for_archive_caught_up"), \
         mock.patch.object(core, "_capture_run_outcome", return_value=RunOutcome(completed=1)), \
         mock.patch.object(core, "_finalize_nested_result_csv"), \
         mock.patch.object(core, "_emit_plot_scenes", side_effect=lambda: calls.append("plots")), \
         mock.patch.object(core, "shutdown", side_effect=lambda **_kw: calls.append("cleanup")):
        core._run_configured()
    assert calls == ["cleanup", "plots"]


@pytest.mark.parametrize("failure", ["thread-alive", "drain", "close", None])
def test_archiver_child_reports_unclean_finalization_and_closes_redis(failure):
    from jarvishep2.io import archiver as module
    process = ArchiverProcess({}, db_path="unused", sample_root="unused", scan_name="test")
    process._stop_event.set()
    child = mock.Mock(records_written=3, buckets_packed=0)
    child.stop.return_value = failure != "thread-alive"
    if failure in {"drain", "close"}:
        child.stop.side_effect = OSError(f"{failure} failed")
    queue = mock.Mock()
    with mock.patch.object(module.signal, "signal"), \
         mock.patch.object(module, "SimpleArchiver", return_value=child), \
         mock.patch.object(module, "RedisQueue", return_value=queue), \
         mock.patch("jarvishep2.proc_title.set_process_title"), \
         mock.patch("jarvishep2.logging.setup_jarvis_logging"), \
         mock.patch("jarvishep2.logging.get_jarvis_logger", return_value=mock.Mock()):
        if failure is not None:
            with pytest.raises(RuntimeError, match="Archiver finalization failed"):
                ArchiverProcess.run(process)
        else:
            ArchiverProcess.run(process)
    child.stop.assert_called_once_with(
        wait=True, producers_stopped=False, interrupted=False,
    )
    queue.close.assert_called_once()
    assert process.records_written.value == 3


def _archiver_config_for(sampler, method, tmp_path, policy="fresh"):
    core = SimpleNamespace(
        config={"Sampling": {"Method": method}, "EnvReqs": {"V2": {"archiver": {"mode": "thread"}}}},
        sampler=sampler, redis=mock.Mock(), _logger=mock.Mock(), info={},
        _resume_policy=policy, _resume_checkpoint_payload=None, _control_lock_owner=None,
        _resolve_database_dir=mock.Mock(return_value=str(tmp_path / "DATABASE")),
        _resolve_sample_root=mock.Mock(return_value=str(tmp_path / "SAMPLE")),
    )
    core.redis.connection_config.return_value = {}
    module = "jarvishep2.runtime._runtime_supervisor"
    with mock.patch(f"{module}.SimpleArchiver") as archiver:
        _RuntimeSupervisor(core).init_archiver()
    return archiver.call_args.kwargs["archiver_config"]


@pytest.mark.parametrize("policy", ["fresh", "resume"])
@pytest.mark.parametrize("method", ["Random", "Grid", "Dynesty", "MultiNest"])
def test_archiver_config_carries_no_resume_state(method, policy, tmp_path):
    # The Archiver only appends; it never learns the sampler or resume policy.
    sampler = SimpleNamespace(method=method)
    config = _archiver_config_for(sampler, method, tmp_path, policy)
    assert "replace_duplicates" not in config
    assert "initial_persisted_prefix" not in config
