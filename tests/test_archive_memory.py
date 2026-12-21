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
