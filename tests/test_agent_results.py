"""Bounded UUID checks across archived HDF5 shards."""

import json
import sqlite3

import h5py
import pytest

from jarvishep2.cli.agent_results import result_report
from jarvishep2.io import resume_index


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
