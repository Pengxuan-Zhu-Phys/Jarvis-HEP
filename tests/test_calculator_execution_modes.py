"""Calculator file pairs, persistent Python, and native output cleanup."""

import json
from pathlib import Path
import shlex
import sys

import numpy as np
import pytest

from jarvishep2.calculators.calculator import CalculatorModule
from jarvishep2.calculators.file_execution import clean_outputs, validate_execution
from jarvishep2.runtime.factory import TaskFactory
from jarvishep2.sample import Sample
from jarvishep2.workflow import build_execution_plan
from scan_redis import start_scan_redis
from test_worker_calculator import _worker_config


def module_config(tmp_path):
    return dict(name="Test", path=str(tmp_path), execution={
        "input": [dict(name="data", type="JSON", path="@Sdir/input.json", actions=[
            dict(type="Dump", variables=[dict(name="x", entry="x")])])],
        "output": [dict(name="out", type="JSON", path="@Sdir/output.json",
                        variables=[dict(name="z", entry="z")])],
    })


def test_invalid_batch_and_python_settings(tmp_path):
    module = module_config(tmp_path)
    for bad in [dict(batch_size=3), dict(batch_size=7, commands=["wrong"]),
                dict(python_callable="foo"), dict(python_callable="x:y", commands=["echo"])]:
        with pytest.raises(ValueError):
            validate_execution({**module["execution"], **bad}, module)


def test_clean_outputs_only_touches_local_files(tmp_path):
    package = tmp_path / "pack"
    package.mkdir()
    target = package / "result"
    target.write_text("stale")
    other = tmp_path / "keep"
    other.write_text("keep")
    module = CalculatorModule("test", {"path": str(package)})
    module.output_specs = [{"path": str(target)}]
    clean_outputs(module)
    clean_outputs(module)
    assert not target.exists()
    module.output_specs = [{"path": str(other)}]
    with pytest.raises(ValueError, match="outside"):
        clean_outputs(module)
    assert other.read_text() == "keep"


@pytest.mark.slow
@pytest.mark.parametrize("mode", ["batch", "python"])
def test_distributed_calculator_execution(tmp_path, mode):
    server, connection = start_scan_redis()
    factory = TaskFactory(connection)
    try:
        queue = factory.init_redis()
        config = _worker_config(str(tmp_path))
        module = module_config(tmp_path)
        runner = tmp_path / "compute point.py"
        counter = tmp_path / "invocations"
        runner.write_text(f"""
import json
import sys
from pathlib import Path

def calculate(data):
    x = data["x"]
    if x == 2:
        raise ValueError("reject point")
    return dict(z=x * x)

with open({str(counter)!r}, "a") as f:
    f.write(str((len(sys.argv)-1)//2) + "\\n")
if __name__ == "__main__":
    for i in range(1, len(sys.argv), 2):
        source, target = map(Path, sys.argv[i:i+2])
        target.write_text(json.dumps(calculate(json.loads(source.read_text()))))
""")
        if mode == "batch":
            module["execution"].update(batch_size=3, commands=[
                shlex.join([sys.executable, str(runner)]) + " @BatchFiles"])
        else:
            module["execution"]["python_callable"] = f"{runner}:calculate"
        config["calculator_modules"] = [module]
        config["likelihood_expressions"] = [{"name": "logz", "expression": "-z"}]
        config["completion_feedback"] = True
        plan = build_execution_plan(calculator_modules=[module], include_likelihood=True)
        points = [Sample(uuid=f"point-{i}", sample_index=i, u_coords=np.array([i, 0]), execution_plan=plan)
                  for i in range(7)]
        queue.push_many_tasks([s.to_task_dict() for s in points])
        factory.start_workers(1, **config)
        rows = [queue.pull_result(timeout=8) for _ in points]
        assert all(rows), rows
        assert [r["uuid"] for r in rows] == [s.uuid for s in points]
        for i, row in enumerate(rows):
            feedback = queue.pull_feedback(timeout=2)
            assert feedback["uuid"] == row["uuid"]
            if i == 2:
                assert row["status"] == "Failed"
            else:
                assert row["status"] == "Completed", row
                obs = row["observables"]
                assert obs["LogL"] == -(i*i)
                assert json.loads(Path(obs["out"]).read_text()) == {"z": i*i}
        counts = counter.read_text().splitlines()
        metrics = factory.get_run_metrics()
        assert metrics["peak_active_workers"] == 1
        assert metrics["total_point_eval_sec"] > 0
        assert metrics["ok"] == 6 and metrics["failed"] == 1
        if mode == "batch":
            assert counts == ["3", "1", "1", "1", "3", "1"]
            assert metrics["external_tool_time_sec"] > 0
        else:
            assert len(counts) == 1
            assert metrics["external_tool_time_sec"] == 0
    finally:
        factory.shutdown()
        server.shutdown()
        server.server_close()


def test_cleanup_checks_all_paths_before_unlinking(tmp_path):
    package = tmp_path / "pack"
    package.mkdir()
    target = package / "first"
    target.write_text("keep")
    (package / "link").symlink_to(tmp_path, target_is_directory=True)
    module = CalculatorModule("test", {"path": str(package)})
    module.output_specs = [{"path": str(target)}, {"path": str(package / "link" / "other")}]
    with pytest.raises(ValueError, match="outside"):
        clean_outputs(module)
    assert target.exists()
    module.output_specs = [{"path": str(target)}]
    module.input_specs = [{"path": str(target)}]
    with pytest.raises(ValueError, match="separate"):
        clean_outputs(module)
    assert target.exists()


def test_timeout_does_not_retry_individual_pairs(tmp_path):
    from unittest.mock import Mock

    from jarvishep2.calculators.calculator import CalculatorTimeout
    from jarvishep2.calculators.file_execution import _run_pairs

    module = Mock(commands_template=["calc @BatchFiles"])
    module._preparer.stage_command.return_value = {"cmd": "calc @BatchFiles"}
    module._run_command.side_effect = CalculatorTimeout("timed out")
    errors = _run_pairs(module, [(i, (tmp_path / str(i), tmp_path / f"{i}.out")) for i in range(3)], None)
    assert set(errors) == {0, 1, 2}
    module._run_command.assert_called_once()
