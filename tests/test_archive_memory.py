"""Long-scan retention invariants with real archive writes and private Redis."""
from types import SimpleNamespace

import pytest

from jarvishep2.sampling.archive_receipts import needs_archive_receipts
from jarvishep2.sampling.bridson import Bridson
from jarvishep2.sampling.csv_sampler import CSVSampler
from jarvishep2.sampling.grid import Grid
from jarvishep2.sampling.randoms import RandomS
from test_management import server, rig  # noqa: F401


def test_only_known_completion_samplers_skip_point_receipts():
    class Custom(Grid):
        pass

    for kind in (Bridson, CSVSampler, Grid, RandomS):
        assert not needs_archive_receipts(kind())
    for sampler in (Custom(), None, object()):
        assert needs_archive_receipts(sampler)


@pytest.mark.slow
@pytest.mark.parametrize("managed", [False, True])
def test_only_barrier_survives_drain(rig, tmp_path, managed):
    from jarvishep2.io.archiver import SimpleArchiver
    from jarvishep2.management.archive import ArchiveManager
    from jarvishep2.management.seal import verify

    q, m = rig
    cfg = dict(store_samples=False, batch_size=7,
               publish_uuid_receipts=needs_archive_receipts(Bridson()))
    db = str(tmp_path / "samples.hdf5")
    if managed:
        a = ArchiveManager(SimpleNamespace(manager=m, redis=q))
        a.epoch = m.epoch
        a.configure(cfg, db)
    w = SimpleArchiver(q, db, sample_root=str(tmp_path / "SAMPLE"), archiver_config=cfg)
    for i in range(50):
        q.submit_result(dict(uuid=str(i), status="Failed" if i % 2 else "Completed"))
    q.push_archive_marker("end")
    assert w.stop(producers_stopped=True)
    metrics = q.archive_memory_snapshot("scan", m.epoch if managed else "")
    assert metrics["queue_count"] == 0
    assert metrics["public_count"] == 1 and metrics["public_bytes"] > 0
    assert not q.missing_archived_uuids("scan", ["end"])
    if managed:
        assert verify(a) == 50 and not metrics["pending_count"]


@pytest.mark.slow
@pytest.mark.parametrize("changed", ["other", "a"])
def test_reconciliation_checks_identity_not_counts(rig, tmp_path, monkeypatch, changed):
    import h5py
    import json
    from test_archive_delivery import setup_writer
    from jarvishep2.management.seal import verify

    q, a, w = setup_writer(rig, tmp_path)
    w.stop(producers_stopped=True)
    monkeypatch.setattr(q.r, "smembers", lambda *_: pytest.fail("full set read"))
    assert verify(a) == 2
    with h5py.File(a.database, "r+") as h:
        h["records"][1] = json.dumps({"uuid": changed})
    with pytest.raises(RuntimeError, match="reconciliation"):
        verify(a)


def test_index_rejects_duplicate_historical_ids(tmp_path, monkeypatch):
    from jarvishep2.management import archive_index
    monkeypatch.setattr(archive_index, "rows", lambda _: iter(["a", "b", "a"]))
    with pytest.raises(RuntimeError, match="duplicate"):
        archive_index.create(str(tmp_path / "samples.hdf5"))
    assert not list(tmp_path.iterdir())
