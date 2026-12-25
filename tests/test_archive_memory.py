"""Long-scan retention invariants with real archive writes and private Redis."""

from types import SimpleNamespace

import pytest

from jarvishep2.sampling.archive_receipts import needs_archive_receipts
from jarvishep2.sampling.bridson import Bridson
from jarvishep2.sampling.csv_sampler import CSVSampler
from jarvishep2.sampling.grid import Grid
from jarvishep2.sampling.randoms import RandomS
import test_management as fixtures

server = fixtures.server
rig = fixtures.rig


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
    cfg = dict(
        store_samples=False,
        batch_size=7,
        publish_uuid_receipts=needs_archive_receipts(Bridson()),
    )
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


def test_resume_replays_history_but_rejects_a_second_current_write(tmp_path, monkeypatch):
    from jarvishep2.management import archive_index

    monkeypatch.setattr(archive_index, "rows", lambda database, observe=None: iter(["a", "b", "a"]))
    path = archive_index.create(str(tmp_path / "samples.hdf5"), resume=True)
    args = (path, "token", "writer", [{"uuid": "a"}], ["wire"], "scan", False)
    archive_index.prepare(*args)
    with pytest.raises(RuntimeError, match="duplicate archive UUID"):
        archive_index.prepare(*args)
    with archive_index.connect(path) as db:
        assert db.execute("SELECT count(*) FROM expected").fetchone() == (4,)


def test_index_rejects_duplicate_historical_ids(tmp_path, monkeypatch):
    from jarvishep2.management import archive_index

    monkeypatch.setattr(archive_index, "rows", lambda database, observe=None: iter(["a", "b", "a"]))
    with pytest.raises(RuntimeError, match="duplicate"):
        archive_index.create(str(tmp_path / "samples.hdf5"))
    assert not list(tmp_path.iterdir())


@pytest.mark.slow
@pytest.mark.parametrize("managed", [False, True])
def test_archive_capacity_survives_pull_and_releases_after_commit(
    rig, tmp_path, managed
):
    from concurrent.futures import ThreadPoolExecutor
    from test_worker_failure import _wait_until
    from jarvishep2.io.archiver import SimpleArchiver
    from jarvishep2.management.archive import ArchiveManager

    q, m = rig
    q.init_archive_budget("run", rows=1, capacity=512)
    cfg = dict(
        store_samples=False,
        batch_size=2,
        control_lock_owner="run",
        _archive_budget=True,
    )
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
    assert (
        metrics["reserved_count"] == metrics["reserved_bytes"] == metrics["paused"] == 0
    )


def test_receipt_window_hole_and_oversized_batch(monkeypatch):
    from jarvishep2.sampling import archive_receipts as ar

    monkeypatch.setattr(ar, "_MAX_PENDING", 3)
    monkeypatch.setattr(ar, "_CONFIRM_CHUNK", 1)
    q = SimpleNamespace(
        missing_archived_uuids=lambda _, ids: ["0"] if "0" in ids else [],
        remove_archived_uuids=lambda _, ids: None,
    )
    window = ar.ArchiveReceipts(q, "scan")
    samples = [SimpleNamespace(uuid=str(i), sample_index=i) for i in range(4)]
    with pytest.raises(ValueError, match="window"):
        window.add(samples)
    assert not window.pending_count()
    window.add(samples[:3])
    window.add(samples[3:])
    assert window.confirm() == 0 and window.pending_count() == 1


@pytest.mark.slow
@pytest.mark.parametrize("stage", ["before", "fsync", "durable", "changed", "partial"])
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
        elif stage in ("fsync", "partial"):
            patch.setattr(archive_index, "durable", die)
        else:
            patch.setattr(w._delivery, "ack", die)
        with pytest.raises(OSError, match="interrupt"):
            w.stop(producers_stopped=True)
    pending, committed = keys(a.epoch)
    if stage == "partial":
        import h5py

        with h5py.File(a.database, "r+") as handle:
            handle["records"].resize((1,))
        with pytest.raises(RuntimeError, match="incomplete"):
            recover_joined(a)
        assert q.r.llen(pending) == 3 and q.r.llen(ARCHIVE_QUEUE) == 0
        assert q.missing_archived_uuids("scan", ["a", "b"]) == ["a", "b"]
        return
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


def test_streaming_csv_and_sparse_resume(tmp_path, monkeypatch):
    import csv
    from jarvishep2.io import database as db, resume_index

    monkeypatch.setattr(resume_index, "RAM_LIMIT", 4)
    path = tmp_path / "samples.hdf5"
    writer = db.SimpleHDF5Writer(str(path))
    items = [dict(uuid=str(i), sample_index=i, x=i) for i in range(520, 0, -1)]
    items.extend(dict(uuid="old" + str(i), late=i) for i in range(8))
    writer.add_records(items)
    monkeypatch.setattr(
        writer.__class__, "read_records", lambda *_: pytest.fail("full load")
    )
    assert db.convert_hdf5_to_csv(str(path))["rows"] == 528
    with path.with_suffix(".csv").open() as stream:
        data = csv.DictReader(stream)
        assert data.fieldnames == ["x", "LogL", "uuid", "sample_index", "late"]
        assert [row["uuid"] for row in data] == [r["uuid"] for r in items]
    prefix, gaps, old = db.read_persisted_sample_index_state(str(tmp_path))
    assert prefix == 0 and isinstance(gaps, resume_index.DiskSet)
    assert isinstance(old, resume_index.DiskSet) and "old7" in old
    assert gaps == set(range(1, 521))
    writer.add_records([dict(uuid="0", sample_index=0)])
    prefix, gaps, old = db.read_persisted_sample_index_state(str(tmp_path))
    assert prefix == 521 and not gaps and len(old) == 8


@pytest.mark.slow
@pytest.mark.parametrize("pack", [False, True, "skip"])
@pytest.mark.parametrize("managed", [False, True])
def test_bucket_retirement_and_product_proof(rig, tmp_path, managed, pack, monkeypatch):
    from jarvishep2.io import bucket_journal
    from jarvishep2.io.archiver import SimpleArchiver
    from jarvishep2.management.archive import ArchiveManager
    from jarvishep2.management.general import BOARD
    from jarvishep2.management.seal import verify

    skip = pack == "skip"
    pack = bool(pack)
    q, m = rig
    if not managed:
        q.r.delete(BOARD)
    root = tmp_path / "SAMPLE"
    q.init_sample_buckets(sample_root=str(root), limit=2, pack=pack, observe=pack)
    cfg = dict(
        store_samples=True,
        batch_size=3,
        control_lock_owner="run",
        pack_buckets=pack,
        archive_backpressure=pack,
    )
    db = str(tmp_path / "DATABASE" / "samples.hdf5")
    if managed:
        a = ArchiveManager(SimpleNamespace(manager=m, redis=q))
        a.epoch = m.epoch
        a.configure(cfg, db)
    else:
        bucket_journal.configure(q, cfg, db)
    w = SimpleArchiver(q, db, sample_root=str(root), archiver_config=cfg)
    if skip:
        # Keep one real tar, then interrupt a running pack with more queued.
        from jarvishep2.io.sample_bucket import pack_bucket_dir

        def partial(path, **kwargs):
            if not w.buckets_packed:
                return pack_bucket_dir(path, **kwargs)
            assert w._pack_finish.wait(5)
            w.skip_final_packing.value = True
            assert kwargs["cancelled"]()
            raise InterruptedError

        monkeypatch.setattr("jarvishep2.io.archiver._PACK_WORKERS", 1)
        monkeypatch.setattr("jarvishep2.io.archiver.pack_bucket_dir", partial)
    w.start()
    try:
        for i in range(11):
            allocation = q.allocate_sample_bucket()
            bid = allocation["bucket_id"]
            q.finish_sample_bucket(bid)
            q.submit_result(dict(uuid=str(i), bucket_id=bid, store_samples=False))
        q.seal_current_sample_bucket()
    finally:
        assert w.stop(producers_stopped=True)
    assert not any(q.get_bucket_state(i) for i in range(1, 7))
    q.finish_sample_bucket(1)
    assert not q.get_bucket_state(1)
    assert not list(q.r.hscan_iter(BOARD, match="bucket/*"))
    if managed:
        assert verify(a) == 11
        if skip:
            assert len(list(root.glob("*.tar.gz"))) == 1
            next(p for p in root.iterdir() if p.is_dir()).rename(tmp_path / "missing")
        elif pack:
            from jarvishep2.queue.redis_queue import BUCKET_META

            q.r.hset(BUCKET_META, "failed_buckets", 1)
            with pytest.raises(RuntimeError, match="unfinished SAMPLE packing"):
                verify(a)
            q.r.hset(BUCKET_META, "failed_buckets", 0)
            next(root.glob("*.tar.gz")).rename(tmp_path / "missing")
        else:
            (root / "000001").rename(tmp_path / "missing")
        with pytest.raises(RuntimeError, match="missing SAMPLE"):
            verify(a)


@pytest.mark.slow
def test_fresh_reset_scans_actual_bucket_keys_and_fences_owner(rig, monkeypatch):
    from jarvishep2.management.general import BOARD
    from jarvishep2.queue.redis_queue import BUCKET_META, BUCKET_STATE, CONTROL_LOCK

    q, _ = rig
    q.r.delete(BOARD)
    q.r.hset(BUCKET_META, "current", 100000000)
    key = BUCKET_STATE.format(id=99999999)
    q.r.hset(key, "assigned", 1)
    scan = q.r.scan_iter

    def takeover(*args, **kwargs):
        if kwargs.get("match") == BUCKET_STATE.format(id="*"):
            q.r.set(CONTROL_LOCK, "successor")
        yield from scan(*args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(q.r, "scan_iter", takeover)
        with pytest.raises(RuntimeError, match="refusing queue reset"):
            q.reset_run_ephemeral_keys()
    assert q.r.exists(key)
    q.reset_run_ephemeral_keys()
    assert not q.r.exists(key)


def test_registered_feedback_samplers_use_only_their_own_barriers():
    from jarvishep2.distributor import Distributor
    from jarvishep2.sampling.mcmc import MCMCSampler

    class ThirdParty(MCMCSampler):
        pass

    assert needs_archive_receipts(ThirdParty())
    for name in (
        "Grid",
        "CSV",
        "Bridson",
        "Random",
        "AdaptiveBridson",
        "MCMC",
        "ToyMCMC",
        "AMMCMC",
        "DRAM",
        "EnsembleMCMC",
        "DEMCMC",
        "PTMCMC",
        "PTEnsemble",
    ):
        assert not needs_archive_receipts(Distributor.set_method(name)), name
    for name in ("Dynesty", "MultiNest"):
        assert needs_archive_receipts(Distributor.set_method(name)), name
