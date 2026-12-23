"""Read-only checks of declared outputs and UUIDs across HDF5 shards."""

import json
import sqlite3

import h5py
import pytest
import yaml

from jarvishep2.cli.agent_results import dispatch_results, result_report
from jarvishep2.io import resume_index
from jarvishep2.task_config import load_task_yaml


@pytest.mark.parametrize("complete", [False, True])
def test_result_checks_each_calculator_mode(tmp_path, capsys, complete):
    from test_calculator_modes import _mode_card

    card = _mode_card()
    parent, analysis, _ = card["Calculators"]["Modules"]
    for mode in parent["modes"]:
        output = mode["execution"]["output"][0]
        output["variables"] = [{"name": "value_" + mode["name"], "entry": "x"}]
    analysis["execution"]["output"] = [{
        "name": "analysis", "path": "analysis.json", "type": "JSON",
        "variables": [{"name": "other", "entry": "y"}],
    }]
    (tmp_path / ".jarvis-project.json").write_text("{}")
    task = tmp_path / "task.yaml"
    task.write_text(yaml.safe_dump(card))
    root = tmp_path / "outputs" / card["Scan"]["name"] / "DATABASE"
    root.mkdir(parents=True)
    row = dict(uuid="p0", status="Completed", value_fast=1, other=2)
    if complete:
        row["value_full"] = 3
    with h5py.File(root / "samples.hdf5", "w") as db:
        db["records"] = [json.dumps(row).encode()]
    (root / "run_outcome.json").write_text(json.dumps({
        "scan_name": card["Scan"]["name"], "method": "Random", "mode": "run",
        "archived": 1, "planned_points": 1, "status": "success", "finished_normally": True,
    }))

    assert dispatch_results([str(task), "--json"]) == (0 if complete else 1)
    report = json.loads(capsys.readouterr().out)
    assert set(report["observables"]) == {"value_fast", "value_full", "other"}
    assert report["missing_observables"] == ({} if complete else {"value_full": 1})
    assert report["result_quality"] == ("passed" if complete else "failed")
    assert result_report(load_task_yaml(str(task)), auto=True)["result_quality"] == report["result_quality"]


def test_result_uuid_spill_and_cleanup(tmp_path, monkeypatch):
    opened = []

    class TrackedDiskSet(resume_index.DiskSet):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            opened.append(self)

    monkeypatch.setattr(resume_index, "DiskSet", TrackedDiskSet)
    cfg = dict(task_result_dir=str(tmp_path), scan_name="results")
    root = tmp_path / "DATABASE"
    root.mkdir()
    limit = resume_index.RAM_LIMIT
    with h5py.File(root / "samples.0001.hdf5", "w") as db:
        db["records"] = [json.dumps({"uuid": f"p{i}"}).encode() for i in range(limit)]
    assert result_report(cfg)["archived"] == limit
    assert not opened
    with h5py.File(root / "samples.hdf5", "w") as db:
        db["records"] = [b'{"uuid":"new"}', b'{"uuid":"p0"}', b'{"uuid":"new"}', b'{}']
    report = result_report(cfg)
    assert report["duplicate_uuids"] == 2 and report["missing_uuids"] == 1
    with h5py.File(root / "samples.hdf5", "r+") as db:
        db["records"][3] = b"bad"
    with pytest.raises(json.JSONDecodeError):
        result_report(cfg)
    assert len(opened) == 2
    for index in opened:
        with pytest.raises(sqlite3.ProgrammingError, match="closed"):
            len(index)
