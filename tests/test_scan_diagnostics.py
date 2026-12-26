"""User-facing diagnostics, from ROOT preflight to the final run summary."""

import io
import logging
import os
from subprocess import CompletedProcess
from unittest.mock import Mock

import h5py
import pytest

from jarvishep2 import environment_requirements as env
from jarvishep2.cli.agent_results import result_report
from jarvishep2.logging.toplevel import _ConsoleHandler
from jarvishep2.monitoring import timing
from jarvishep2.monitoring.run_summary import (
    ProgressRate,
    build_run_summary,
    format_percent,
    format_scan_progress,
)


@pytest.mark.parametrize("code, expected", [(0, True), (42, False), (1, None)])
def test_minuit2_runtime_probe_uses_the_matching_root(monkeypatch, code, expected):
    config = Mock(side_effect=[
        CompletedProcess([], 1, "", "Unknown feature minuit2"),
        CompletedProcess([], 0, "/path with spaces/bin\n", ""),
    ])
    run = Mock(return_value=CompletedProcess([], code))
    monkeypatch.setattr(env, "_run_command", config)
    monkeypatch.setattr(env.subprocess, "run", run)
    assert env._root_feature("root-config --has-minuit2", "yes") is expected
    assert run.call_args.args[0][0] == "/path with spaces/bin/root"
    assert "CreateMinimizer" in run.call_args.args[0][-1]
    assert run.call_args.kwargs["timeout"] > 0


@pytest.mark.parametrize("command, code, expected", [
    ("root-config --has-minuit2", 0, False),
    ("custom-config --has-minuit2", 1, None),
])
def test_minuit2_negative_or_custom_probe(monkeypatch, command, code, expected):
    config = Mock(return_value=CompletedProcess([], code, "no", "unknown feature"))
    monkeypatch.setattr(env, "_run_command", config)
    assert env._root_feature(command, "yes") is expected
    config.assert_called_once_with(command)


def test_bounded_auto_quality_check_leaves_manual_mode_unrestricted(tmp_path, monkeypatch):
    root = tmp_path / "DATABASE"
    root.mkdir()
    cfg = dict(task_result_dir=str(tmp_path), scan_name="results")
    filename = root / "samples.hdf5"
    with h5py.File(filename, "w") as db:
        db["records"] = [b'{"uuid":"one"}']
    with filename.open("r+b") as f:
        f.truncate(46 * 1024**2)
    monkeypatch.delenv("JARVIS_AUTO_QUALITY_MIB", raising=False)
    assert result_report(cfg, auto=True)["archived"] == 1
    for limit in ("32", "0"):
        monkeypatch.setenv("JARVIS_AUTO_QUALITY_MIB", limit)
        assert result_report(cfg, auto=True) is None
    monkeypatch.setenv("JARVIS_AUTO_QUALITY_MIB", "oops")
    with pytest.raises(ValueError, match="non-negative"):
        result_report(cfg, auto=True)
    assert result_report(cfg)["archived"] == 1


def test_command_overlap_success_distribution_and_worker_utilization(monkeypatch):
    with monkeypatch.context() as clock:
        clock.setattr(timing.time, "monotonic", Mock(side_effect=[1.0, 11.0]))
        timer = timing.EvaluationTimer()
        timer.command(4, 6)
        timer.command(2, 5)
        elapsed, commands, covered, bucket = timing.timing_args(timer.finish())
    assert (elapsed, commands, covered) == (10_000_000, 11_000_000, 8_000_000)
    metrics = timing.timing_metrics({
        "peak": 1, "count": 2, "eval_us": elapsed + 1_000_000, "ok_us": elapsed,
        "commands_us": commands, "covered_us": covered, f"bin/{bucket}": 1,
    })
    metrics.update(ok=34824, failed=1, submitted=34825, peak_alive_workers=4)
    report = build_run_summary(factory_metrics=metrics, configured_workers=4, start_epoch=0, end_epoch=20)
    assert report["peak_active_workers"] == 1 and report["peak_alive_workers"] == 4
    assert report["worker_utilization"] == pytest.approx(11 / 80)
    assert report["time_in_external_tools_sec"] == 11
    assert report["time_in_framework_sec"] == 3
    assert report["avg_point_eval_sec"] == 10
    for key in ("median_point_eval_sec", "p95_point_eval_sec", "p99_point_eval_sec"):
        assert report[key] == pytest.approx(10, rel=0.006)
    assert format_percent(report["success_rate"]) == "99.99713%"
    assert format_percent(1) == "100.00%"
    assert build_run_summary()["time_in_external_tools_sec"] is None


def test_progress_warms_up_stalls_and_finishes():
    rate = ProgressRate()
    assert rate.observe(0, 0) is None
    assert rate.observe(60, 2) is None
    assert rate.observe(74, 16) is None
    assert rate.observe(75, 17) == 1
    assert rate.observe(135, 17) is None
    cfg = {"Sampling": {"Method": "Random", "Bounds": {"point_number": 100}}}
    stats = dict(completed=40, failed=1, running=4)
    assert "ETA=n/a" in format_scan_progress(cfg, None, stats, elapsed=10, warming=True)
    assert "ETA=~00:00:59" in format_scan_progress(cfg, None, stats, elapsed=75, restored=24, rate=1)
    final = format_scan_progress(cfg, None, dict(completed=99, failed=1), elapsed=134, final=True)
    assert "100.00%" in final and "ETA=00:00:00" in final


@pytest.mark.parametrize("tty", [False, True])
def test_console_progress_redraw_and_final_newline(monkeypatch, tty):
    stream = io.StringIO()
    stream.isatty = lambda: tty
    monkeypatch.setattr("shutil.get_terminal_size", lambda: os.terminal_size((80, 24)))
    handler = _ConsoleHandler(logging.WARNING)
    handler.setStream(stream)
    for done in (False, True):
        record = logging.makeLogRecord(dict(msg="Scan progress", levelno=logging.INFO,
                                            screen=True, progress_line="compact", progress_done=done))
        handler.handle(record)
    if tty:
        assert stream.getvalue() == "compact\r\x1b[2Kcompact\n"
    else:
        assert stream.getvalue() == "Scan progress\nScan progress\n"
