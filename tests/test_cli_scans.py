"""CLI execution and results without starting any processes or services."""
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import h5py
import pytest
import yaml

from jarvishep2.cli.client import main
from jarvishep2.run_outcome import RunOutcome


@pytest.fixture
def task(tmp_path, monkeypatch):
    monkeypatch.setattr("jarvishep2.redis_notice.emit_first_run_redis_notice", lambda: None)
    card = yaml.safe_load((Path(__file__).parents[1] / "jarvishep2" / "project_template"
                           / "bin" / "quickstart_random_operas.yaml").read_text())
    card["EnvReqs"] = {}
    card["Scan"]["name"] = "cli-probe"
    card["Sampling"]["Bounds"]["point_number"] = 4
    (tmp_path / ".jarvis-project.json").write_text("{}")
    path = tmp_path / "my card.yaml"
    path.write_text(yaml.safe_dump(card))
    return str(path)


def archive(tmp_path, count, *, check=False, failed=False, shard="samples.hdf5", start=0):
    base = tmp_path / "outputs" / "cli-probe" / "DATABASE"
    root = base / "test" if check else base
    root.mkdir(parents=True, exist_ok=True)
    with h5py.File(root / shard, "w") as handle:
        handle["records"] = [json.dumps(dict(uuid=f"p{start + i}", z=1.0, LogL=0.0,
                                status="Failed" if failed else "Completed")).encode() for i in range(count)]
    return root


def invoke(capsys, status, *args):
    assert main([*args, "--json"]) == status
    out = capsys.readouterr()
    assert "\x1b[" not in out.out
    result = json.loads(out.out)
    assert result["ok"] == (status == 0)
    return result


def test_managed_redis_failure_stops_before_connect_or_cleanup_queries(task, capsys):
    from jarvishep2.logging import shutdown_jarvis_logging

    try:
        with (patch("jarvishep2.process_cleanup.ensure_scan_name_available"),
              patch("jarvishep2.core.redis_port_open", return_value=False),
              patch("jarvishep2.core.ManagedRedisServer.from_redis_config") as create,
              patch("jarvishep2.core.RedisQueue") as queue):
            server = create.return_value
            server.ensure.side_effect = RuntimeError("managed server exited early (code=7)")
            assert main(["run", task]) == 1
            shutdown_jarvis_logging()
            output = capsys.readouterr().err
            assert output.count("managed server exited early (code=7)") == 1
            assert "Traceback" not in output and "metadata clear" not in output
            assert server.stop.call_count == 1
            result = invoke(capsys, 1, "run", task)
            assert "code=7" in result["error"]["message"]
            queue.assert_not_called()
    finally:
        shutdown_jarvis_logging()


def test_cli_usage_errors(task, capsys):
    assert main([task]) == 2
    assert f"Jarvis run '{task}'" in capsys.readouterr().err
    for args in (["run"], ["check", task, "--timeout", "nan"], ["ps", "--bad"],
                 ["run", task, "--bad"], ["check", task, "--plot"]):
        result = invoke(capsys, 2, *args)
        assert result["error"]["message"] and result["exit_code"] == 2
    result = invoke(capsys, 1, "run", task + ".missing")
    assert result["error"]["type"] == "FileNotFoundError"
    assert main(["--refs"]) == 0
    assert "\x1b[" not in capsys.readouterr().out


@pytest.mark.parametrize(("command", "step"), [
    ("run", "run_distributed_scan"), ("check", "run_check_modules"),
])
def test_runtime_value_error_is_not_usage(task, capsys, command, step):
    from jarvishep2.core import Jarvis2Core

    with (patch.object(Jarvis2Core, "bootstrap_distributed_runtime"),
          patch.object(Jarvis2Core, "shutdown"),
          patch.object(Jarvis2Core, step, side_effect=ValueError("injected scan fault"))):
        data = invoke(capsys, 1, command, task)
        assert data["exit_code"] == 1 and data["status"] == "error"
        assert data["error"] == {"type": "ValueError", "message": "injected scan fault"}
        assert data["finished_normally"] is False
        assert main([command, task]) == 1
        stderr = capsys.readouterr().err
        assert "Traceback" in stderr and "ValueError: injected scan fault" in stderr


def test_refused_resume_is_still_usage(task, capsys):
    with patch("jarvishep2.core.Jarvis2Core.prepare_resume",
               side_effect=ValueError("checkpoint scan or evaluation workflow differs")):
        result = invoke(capsys, 2, "run", task, "--resume")
        assert result["exit_code"] == 2 and "checkpoint" in result["error"]["message"]


def test_no_fresh_append_but_keep_check_and_resume(task, tmp_path, capsys):
    root = archive(tmp_path, 2, shard="samples.0001.hdf5")
    old = (root / "samples.0001.hdf5").read_bytes()
    with patch("jarvishep2.core.Jarvis2Core.run") as run:
        report = invoke(capsys, 2, "run", task)
        assert "already has results" in report["error"]["message"]
        assert "Scan.name" in report["error"]["message"]
        run.assert_not_called()
        assert (root / "samples.0001.hdf5").read_bytes() == old
        assert not (root / "run_outcome.json").exists()
        checkpoint = tmp_path / "checkpoints" / "cli-probe" / "Random" / "checkpoint.sqlite"
        checkpoint.parent.mkdir(parents=True)
        checkpoint.touch()
        run.return_value = RunOutcome(submitted=2, completed=2, archived=2)
        invoke(capsys, 0, "run", task)
        run.assert_called_once_with(resume=False)
        invoke(capsys, 0, "run", task, "--resume")
        run.assert_called_with(resume=True)


@pytest.mark.parametrize("reported", [1, 4])
def test_resumed_execution_matches_all_shards(task, tmp_path, capsys, reported):
    root = archive(tmp_path, 3, shard="samples.0001.hdf5")

    def resume_run(core, *, resume):
        assert resume
        core._resume_policy = "resume"
        core._persisted_records_count = 3
        core._final_archived_records = 1
        archive(tmp_path, 1, start=3)
        return RunOutcome(submitted=4, completed=4, archived=reported, run_id="resumed")

    with patch("jarvishep2.core.Jarvis2Core.run", autospec=True, side_effect=resume_run):
        data = invoke(capsys, 0, "run", task, "--resume")
    marker = root / "run_outcome.json"
    record = json.loads(marker.read_text())
    assert data["archived"] == record["archived"] == reported
    assert data["archived_total"] == record["archived_total"] == 4
    report = invoke(capsys, 0, "agent", "results", task)
    assert report["execution_status"] == "success" and report["finished_normally"] is True
    assert report["result_quality"] == "passed" and report["archived"] == 4

    marker.write_text(json.dumps({**record, "archived_total": 5}))
    assert invoke(capsys, 0, "agent", "results", task)["execution_status"] == "unknown"


def test_completion_is_separate_from_check_and_rejection_counts(task, tmp_path, capsys):
    def execute(**kwargs):
        print("unexpected operator output")
        archive(tmp_path, 2)
        return RunOutcome(submitted=2, completed=2, archived=2, run_id="r1")

    card = yaml.safe_load(Path(task).read_text())
    card["Sampling"]["selection"] = "x > 2"
    Path(task).write_text(yaml.safe_dump(card))
    with patch("jarvishep2.core.Jarvis2Core.run", side_effect=execute):
        data = invoke(capsys, 0, "run", task, "--skip-render-plots")
        assert data["planned_points"] == 4 and data["archived"] == 2
    archive(tmp_path, 5, check=True)
    with patch("jarvishep2.core.Jarvis2Core.check_modules",
               return_value=RunOutcome(submitted=3, completed=3, archived=3, run_id="c1")):
        assert invoke(capsys, 0, "check", task)["planned_points"] == 3
    normal = invoke(capsys, 0, "agent", "results", task)
    assert normal["run_id"] == "r1" and normal["finished_normally"] is True
    assert normal["result_quality"] == "passed"
    smoke = invoke(capsys, 0, "agent", "results", task, "--check")
    assert smoke["run_id"] == "c1" and smoke["planned_points"] == 3 and smoke["archived"] == 5


def test_interrupted_and_stale_outcomes(task, tmp_path, capsys):
    def interrupt(**kwargs):
        archive(tmp_path, 2)
        return RunOutcome(submitted=4, archived=2, status="interrupted", run_id="r2")

    with patch("jarvishep2.core.Jarvis2Core.run", side_effect=interrupt):
        data = invoke(capsys, 130, "run", task)
        assert data["exit_code"] == 130 and data["finished_normally"] is False
        assert data["resume_command"] is None
    partial = invoke(capsys, 1, "agent", "results", task)
    assert partial["planned_points"] == 4 and partial["execution_status"] == "interrupted"
    assert partial["error"]["type"] == "incomplete"
    archive(tmp_path, 3)
    stale = invoke(capsys, 1, "agent", "results", task)
    assert stale["execution_status"] == "incomplete" and not stale["run_id"]


def test_interrupt_only_offers_resume_when_checkpoint_exists(task, tmp_path, capsys):
    import shlex

    path = tmp_path / "snapshot"
    result = RunOutcome(status="interrupted", error="interrupted", error_type="KeyboardInterrupt")
    with (patch("jarvishep2.core.Jarvis2Core.run", return_value=result),
          patch("jarvishep2.core.Jarvis2Core.checkpoint_file", return_value=str(path))):
        assert main(["run", task]) == 130
        output = capsys.readouterr().err
        assert "No saved checkpoint" in output and "--resume" not in output
        path.touch()
        cmd = shlex.join(["Jarvis", "run", task, "--resume"])
        assert invoke(capsys, 130, "run", task)["resume_command"] == cmd
        assert main(["run", task]) == 130
        output = capsys.readouterr().err
        assert cmd in output and "Traceback" not in output and "KeyboardInterrupt" not in output


def test_command_failure_summary_and_result_paths(task, tmp_path, capsys):
    from jarvishep2.calculators.calculator import CalculatorModule

    root = archive(tmp_path, 4, failed=True)
    (root / "samples.csv").touch()
    worker = tmp_path / "logs" / "cli-probe" / "worker-00.log"
    worker.parent.mkdir(parents=True)
    module = SimpleNamespace(name="Higgs", PackID="001")
    result = SimpleNamespace(returncode=3, stderr_tail="x" * 600 + "\ntachyonic Higgs at a=191.73\n")
    with worker.open("w") as output:
        for index in range(4):
            error = CalculatorModule._format_command_failure(
                module, stage="execution", command_index=index, cmd_text="./run", cwd="/tmp", result=result,
            )
            print("sample failed ->", error, sep="\n", file=output)
    report = invoke(capsys, 1, "agent", "results", task)
    example, = report["failure_examples"]
    assert example["occurrences"] == 4
    assert example["message"] == "Command failed module=Higgs rc=3 stderr=tachyonic Higgs at a=191.73"
    from jarvishep2.cli.agent_results import show_result_hint
    show_result_hint({"task_root": str(tmp_path), "scan_name": "cli-probe",
                      "task_result_dir": str(root.parent)}, task, check=False)
    output = capsys.readouterr().err
    assert f"Results -> {root / 'samples.csv'}" in output and f"Logs -> {worker.parent}" in output


def test_failure_examples_and_read_only_reports(task, tmp_path, capsys):
    root = archive(tmp_path, 4, failed=True)
    worker = tmp_path / "logs" / "cli-probe" / "worker-00.log"
    worker.parent.mkdir(parents=True)
    worker.write_text("sample failed ->\nold reason\n" + " " * 140000
                      + "\nsample failed ->\nmissing zz\n" * 3 + "sample failed ->\nother reason\n")
    report = invoke(capsys, 1, "agent", "results", task)
    assert report["result_quality"] == "failed"
    assert report["failure_examples"][0] == dict(message="missing zz", occurrences=3, log_path=str(worker))
    assert len(report["failure_examples"]) == 2
    assert not (root / "run_outcome.json").exists()


def test_archive_alone_does_not_prove_normal_exit(task, tmp_path, capsys):
    archive(tmp_path, 4)
    report = invoke(capsys, 0, "agent", "results", task)
    assert report["finished_normally"] is None and report["result_quality"] == "review"


def test_expression_source_warning_and_strict_validation(task, capsys):
    card = yaml.safe_load(Path(task).read_text())
    card["Sampling"]["LogLikelihood"][0]["expression"] = "-zz"
    Path(task).write_text(yaml.safe_dump(card))
    for cmd in (["validate"], ["agent", "inspect"]):
        data = invoke(capsys, 0, *cmd, task)
        warning = next(i for i in data["issues"] if i["code"] == "JV2-EXP-002")
        assert warning["level"] == "warning" and "zz" in warning["message"]
        assert warning["path"] == "Sampling.LogLikelihood[0].expression"
        assert warning["manual_argv"][1:4] == ["man", "--code", "JV2-EXP-002"]
    strict = invoke(capsys, 2, "validate", task, "--strict")
    assert any(i["code"] == "JV2-EXP-002" and i["level"] == "error" for i in strict["issues"])


def test_energy_constant_is_not_a_sample_name(task, tmp_path, capsys):
    card = yaml.safe_load(Path(task).read_text())
    card["Sampling"]["Variables"][0]["name"] = "E"
    card["Operas"]["Modules"][0]["input"][0]["expression"] = "E"
    card["Sampling"]["LogLikelihood"][0]["expression"] = "-E/100"
    Path(task).write_text(yaml.safe_dump(card))
    error = invoke(capsys, 2, "validate", task)["issues"][0]
    assert error["code"] == "JV2-VAR-014" and error["path"] == "Sampling.Variables[0].name"
    assert "'E'" in error["message"] and "rename" in error["suggestion"].lower()
    with patch("jarvishep2.core.Jarvis2Core.bootstrap_distributed_runtime") as start:
        for cmd in ("run", "check"):
            data = invoke(capsys, 2, cmd, task)
            assert "JV2-VAR-014" in data["error"]["message"]
            assert data["issues"][0] == error
        start.assert_not_called()
    assert not (tmp_path / "outputs").exists()


def test_reserved_names_report_all_definitions_at_once(task, capsys):
    card = yaml.safe_load(Path(task).read_text())
    card["Sampling"]["Variables"][0]["name"] = "class"
    card["Operas"]["Modules"][0]["output"][0]["name"] = "status"
    Path(task).write_text(yaml.safe_dump(card))
    assert main(["run", task]) == 2
    output = capsys.readouterr()
    assert not output.out
    assert "Sampling.Variables[0].name" in output.err and "Python keyword" in output.err
    assert "Operas.Modules[0].output[0].name" in output.err and "Archiver" in output.err
    assert "class_value" in output.err and "status_value" in output.err
    assert "Traceback" not in output.err


def test_csv_only_reserves_selected_parameters(task, tmp_path, capsys):
    card = yaml.safe_load(Path(task).read_text())
    bounds = {"path": "energy.csv"}
    card["Sampling"] = {"Method": "CSV", "Bounds": bounds}
    (tmp_path / "energy.csv").write_text("E,x,y\n125,1,2\n")
    for controls, expected in [({}, 2), ({"variables": ["E", "x", "y"]}, 2),
                               ({"variables": ["x", "y"]}, 0), ({"uuid_column": "E"}, 0)]:
        card["Sampling"]["Bounds"] = {**bounds, **controls}
        Path(task).write_text(yaml.safe_dump(card))
        result = invoke(capsys, expected, "validate", task)
        if expected:
            assert result["issues"][0]["code"] == "JV2-VAR-014"


def test_declared_expression_bindings_and_csv_headers(task, tmp_path, capsys):
    card = yaml.safe_load(Path(task).read_text())
    card["Sampling"]["Mapper"] = [{"name": "phase", "expression": "Pi * x"}]
    card["Sampling"]["LogLikelihood"][0]["expression"] = "-(z + phase + sin(y))"
    Path(task).write_text(yaml.safe_dump(card))
    data = invoke(capsys, 0, "validate", task)
    assert not any(i["code"] == "JV2-EXP-002" for i in data["issues"])
    card["Sampling"] = {"Method": "CSV", "Bounds": {"path": "data.csv"},
                        "LogLikelihood": [{"name": "LogL", "expression": "z + unexpected"}]}
    (tmp_path / "data.csv").write_text("x,y\n1,2\n")
    Path(task).write_text(yaml.safe_dump(card))
    data = invoke(capsys, 0, "validate", task)
    problems = [i for i in data["issues"] if i["code"] == "JV2-EXP-002"]
    assert len(problems) == 1 and "unexpected" in problems[0]["message"]


def test_agent_documents_runtime_and_searches_without_stopping(capsys):
    with patch("jarvishep2.process_cleanup.kill_jarvis_processes") as stop:
        entry = invoke(capsys, 0, "agent", "search", "stop a running scan")["results"][0]
        assert entry["next_argv"] == ["Jarvis", "kill", "--help"]
        assert entry["effect"] == "terminate"
        contract = invoke(capsys, 0, "agent")
        steps = contract["workflows"]["run_scan"]
        commands = [step["argv"][1] for step in steps]
        assert all(command in commands for command in ("run", "check", "ps", "monitor", "kill"))
        assert "--resume" in steps[-1]["argv"]
        assert "finished_normally" in str(contract["workflows"]["verify_results"])
        catalog = {r["command"]: r for r in contract["command_catalog"]}
        for name in ("run", "check", "ps", "agent results"):
            assert "json" in catalog[name]["output_formats"]
            assert any("--json" in a["flags"] for a in catalog[name]["arguments"])
        stop.assert_not_called()


def test_candidate_counts_use_existing_sampler_state():
    from jarvishep2.cli.scan_result import planned_points

    cfg = {"Sampling": {"Method": "CSV"}}
    assert planned_points(cfg, SimpleNamespace(_row_count=123)) == 123
    assert planned_points(cfg, SimpleNamespace(_row_count=None)) is None
    cfg["Sampling"] = {"Method": "Grid", "Variables": [
        {"distribution": {"parameters": {"num": n}}} for n in (3, 4)]}
    assert planned_points(cfg) == 12
    cfg["Sampling"] = {"Method": "MCMC", "Bounds": {"num_iters": 1000}}
    assert planned_points(cfg) is None
