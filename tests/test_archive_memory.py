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


@pytest.mark.slow
@pytest.mark.parametrize("managed", [False, True])
def test_archive_capacity_survives_pull_and_releases_after_commit(rig, tmp_path, managed):
    from concurrent.futures import ThreadPoolExecutor
    from test_worker_failure import _wait_until
    from jarvishep2.io.archiver import SimpleArchiver
    from jarvishep2.management.archive import ArchiveManager

    q, m = rig
    q.init_archive_budget("run", rows=1, capacity=512)
    cfg = dict(store_samples=False, batch_size=2, control_lock_owner="run", _archive_budget=True)
    db = str(tmp_path / "samples.hdf5")
    if managed:
        a = ArchiveManager(SimpleNamespace(manager=m, redis=q))
        a.epoch = m.epoch
        a.configure(cfg, db)
    w = SimpleArchiver(q, db, sample_root=str(tmp_path), archiver_config=cfg)
    with pytest.raises(ValueError, match="byte budget"):
        q.submit_result(dict(uuid="big", payload="x" * 600))
    q.submit_result(dict(uuid="α"))
    w._ingest_result(w._pull(0, block=False))
    assert q.archive_memory_snapshot("scan")["reserved_count"] == 1
    q.push_task(dict(uuid="b", u_coords=[0.1]))
    task = q.pull_task_to_inflight("0")
    with ThreadPoolExecutor(1) as pool:
        f = pool.submit(q.commit_inflight_result, "0", task, dict(uuid="b"), None)
        _wait_until(lambda: q.archive_memory_snapshot("scan")["paused"], timeout=2)
        assert q.get_inflight_task("0") and not f.done()
        w._flush_and_note(force=True)
        assert f.result(timeout=3)
    q.push_archive_marker("end")
    assert w.stop(producers_stopped=True)
    metrics = q.archive_memory_snapshot("scan")
    assert metrics["reserved_count"] == metrics["reserved_bytes"] == metrics["paused"] == 0


def test_receipt_window_hole_and_oversized_batch(monkeypatch):
    from jarvishep2.sampling import archive_receipts as ar
    monkeypatch.setattr(ar, "_MAX_PENDING", 3)
    monkeypatch.setattr(ar, "_CONFIRM_CHUNK", 1)
    q = SimpleNamespace(missing_archived_uuids=lambda _, ids: ["0"] if "0" in ids else [],
                        remove_archived_uuids=lambda _, ids: None)
    window = ar.ArchiveReceipts(q, "scan")
    samples = [SimpleNamespace(uuid=str(i), sample_index=i) for i in range(4)]
    with pytest.raises(ValueError, match="window"):
        window.add(samples)
    assert not window.pending_count()
    window.add(samples[:3])
    window.add(samples[3:])
    assert window.confirm() == 0 and window.pending_count() == 1


@pytest.mark.slow
@pytest.mark.parametrize("stage", ["before", "fsync", "durable", "changed"])
def test_joined_repair_requires_exact_tail(rig, tmp_path, monkeypatch, stage):
    from test_archive_delivery import setup_writer
    from jarvishep2.management import archive_index
    from jarvishep2.management.delivery import recover_joined, keys
    from jarvishep2.queue.redis_queue import ARCHIVE_QUEUE
    from jarvishep2.management.seal import reconcile

    q, a, w = setup_writer(rig, tmp_path)

    def die(*args, **kwargs):
        raise OSError("interrupt")

    with monkeypatch.context() as patch:
        if stage == "before":
            patch.setattr(w.processor.writer._writer, "commit_batch", die)
        elif stage == "fsync":
            patch.setattr(archive_index, "durable", die)
        else:
            patch.setattr(w._delivery, "ack", die)
        with pytest.raises(OSError, match="interrupt"):
            w.stop(producers_stopped=True)
    pending, committed = keys(a.epoch)
    if stage == "changed":
        q.r.lset(pending, 0, "changed")
        with pytest.raises(RuntimeError, match="ambiguous"):
            recover_joined(a)
        assert q.r.llen(pending) == 3
        return
    recover_joined(a)
    expected = 0 if stage == "before" else 2
    assert reconcile(a, committed) == expected
    assert not q.r.exists(committed) and not q.r.llen(pending)
    assert q.r.llen(ARCHIVE_QUEUE) == 3 - expected
    assert len(q.missing_archived_uuids("scan", ["a", "b"])) == 2 - expected
    assert a.can_restart()


@pytest.mark.slow
def test_duplicate_across_flushes_is_rejected_before_write(rig, tmp_path):
    from test_archive_delivery import setup_writer
    from jarvishep2.management.archive_index import rows

    q, a, w = setup_writer(rig, tmp_path)
    q.submit_result(dict(uuid="a"))
    with pytest.raises(RuntimeError, match="duplicate archive"):
        w.stop(producers_stopped=True)
    assert list(rows(a.database)) == ["a", "b"]
