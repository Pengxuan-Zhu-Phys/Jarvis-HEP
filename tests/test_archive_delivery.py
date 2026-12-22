"""Fault injection at the writer/receipt boundary, against a private Redis."""

from types import SimpleNamespace
import pytest

from jarvishep2.io.archiver import SimpleArchiver
from jarvishep2.management.archive import ArchiveManager
from jarvishep2.management.delivery import bind, keys
from jarvishep2.management.seal import persisted, verify
import test_management as fixtures

server = fixtures.server
archive_rig = fixtures.rig

pytestmark = pytest.mark.slow


def setup_writer(rig, tmp_path, **options):
    q, m = rig
    a = ArchiveManager(SimpleNamespace(manager=m, redis=q))
    a.epoch = m.epoch
    cfg = dict(store_samples=False, batch_size=2, **options)
    path = str(tmp_path / "samples.hdf5")
    a.configure(cfg, path)
    writer = SimpleArchiver(
        q, path, sample_root=str(tmp_path / "SAMPLE"), archiver_config=cfg
    )
    a.writer = writer
    for uid in ("a", "b"):
        q.submit_result(dict(uuid=uid, status="Completed", observables={"x": 1}))
    q.push_archive_marker("barrier")
    return q, a, writer


def test_interrupt_before_worker_readiness_can_seal_writer(archive_rig, tmp_path):
    queue, manager = archive_rig
    archive = ArchiveManager(SimpleNamespace(manager=manager, redis=queue, _archive_admission=None))
    cfg = dict(store_samples=False)
    path = str(tmp_path / "samples.hdf5")
    archive.configure(cfg, path)
    writer = SimpleArchiver(queue, path, sample_root=str(tmp_path / "SAMPLE"), archiver_config=cfg)
    archive.attach(SimpleNamespace(archiver=writer))
    archive.stop()
    assert writer.stop(producers_stopped=True)
    assert archive.seal() == 0


@pytest.mark.parametrize("publish", [True, False])
def test_reply_loss_does_not_double_count(archive_rig, tmp_path, publish):
    q, a, w = setup_writer(archive_rig, tmp_path, publish_uuid_receipts=publish)
    commit = w._delivery.ack

    def lost(**kw):
        assert commit(**kw)
        raise TimeoutError("lost")

    w._delivery.ack = lost
    assert w.stop(producers_stopped=True)
    assert verify(a) == 2
    assert not q.missing_archived_uuids("scan", ["barrier"])
    assert bool(q.missing_archived_uuids("scan", ["a", "b"])) is not publish
    assert a.can_restart()


@pytest.mark.parametrize("failure", ["write", "receipt"])
def test_ambiguous_batch_is_not_replayed(archive_rig, tmp_path, monkeypatch, failure):
    q, a, w = setup_writer(archive_rig, tmp_path)

    def fail(*args, **kw):
        raise OSError(failure)

    if failure == "write":
        monkeypatch.setattr(w.processor.writer, "commit_batch", fail)
    else:
        w._delivery.ack = fail
    with pytest.raises(OSError, match=failure):
        w.stop(producers_stopped=True)
    assert q.r.llen(keys(a.epoch)[0]) == 3
    assert len(q.missing_archived_uuids("scan", ["a", "b", "barrier"])) == 3
    assert not a.can_restart()
    assert persisted(a.database) == ({"a", "b"} if failure == "receipt" else set())
    with pytest.raises(RuntimeError, match="handoff"):
        bind(q, archive_rig[1], a.token)
    with pytest.raises(RuntimeError, match="unconfirmed"):
        verify(a)


def test_old_writer_cannot_pop_successor_queue(archive_rig, tmp_path):
    from redis.exceptions import ResponseError

    q, a, w = setup_writer(archive_rig, tmp_path)
    bind(q, archive_rig[1], a.token)
    with pytest.raises(ResponseError, match="stale"):
        w._delivery.pull(0, block=False)
    assert q.get_queue_lengths()["archive_queue_length"] == 3
    w.stop(drain=False)


def test_closed_shards_are_verified(archive_rig, tmp_path):
    q, a, w = setup_writer(archive_rig, tmp_path)
    w.processor.writer.max_bytes = 1
    w.stop(producers_stopped=True)
    assert verify(a) == 2
    shard = next(tmp_path.glob("samples.*.hdf5"))
    shard.rename(tmp_path / "missing")
    with pytest.raises(RuntimeError, match="reconciliation"):
        verify(a)


def test_missing_attachment_or_failed_packer_refuses_seal(archive_rig, tmp_path):
    from collections import Counter
    from jarvishep2.management.seal import verify_buckets
    from jarvishep2.queue.redis_queue import BUCKET_META

    q, _ = archive_rig
    q.init_sample_buckets(sample_root=str(tmp_path), pack=True)
    q.allocate_sample_bucket()
    q.finish_sample_bucket(1)
    q.note_sample_archived(1)
    q.seal_current_sample_bucket()
    q.pull_ready_bucket()
    q.mark_bucket_packed(1)
    with pytest.raises(RuntimeError, match="missing SAMPLE"):
        verify_buckets(q, 1, Counter({1: 1}))
    q.r.hset(BUCKET_META, "failed_buckets", 1)
    with pytest.raises(RuntimeError, match="unfinished"):
        verify_buckets(q, 1, Counter({1: 1}))


def test_process_replacement_after_confirmed_batch(tmp_path):
    from jarvishep2.archiver import ArchiverProcess
    from jarvishep2.management.general import GeneralManager
    from jarvishep2.queue.redis_queue import RedisQueue
    from scripts.benchmark_manager import private_redis
    from test_worker_failure import _wait_until

    with private_redis() as (client, root):
        q = RedisQueue(client=client)
        assert q.claim_control_lock("test", ttl_sec=120)
        manager = GeneralManager(client, "test")
        manager.tick()
        manager.command(0, "running")
        factory = SimpleNamespace(manager=manager, redis=q, _archive_admission=None)
        a = ArchiveManager(factory)
        core = SimpleNamespace(_interrupt_requested=False)

        def launch(path):
            config = dict(store_samples=False, batch_size=1, control_lock_owner="test")
            a.configure(config, path)
            core.archiver = ArchiverProcess(
                {"url": f"unix://{root}/redis.sock"},
                db_path=path,
                sample_root=str(tmp_path / "SAMPLE"),
                archiver_config=config,
                scan_name="scan",
            )
            core.archiver.start()

        core.init_archiver = launch
        launch(str(tmp_path / "samples.hdf5"))
        a.start(core)
        try:
            q.submit_result({"uuid": "before"})
            _wait_until(
                lambda: not q.missing_archived_uuids("scan", ["before"]), timeout=12
            )
            old = core.archiver
            old.kill()
            old.join(timeout=4)
            a.notify()
            _wait_until(lambda: a.restarts == 1 or a.error, timeout=12)
            assert not a.error and a.writer is not old
            q.submit_result({"uuid": "after"})
            _wait_until(
                lambda: not q.missing_archived_uuids("scan", ["after"]), timeout=12
            )
        finally:
            try:
                a.stop()
            finally:
                if core.archiver.is_alive():
                    core.archiver.stop(producers_stopped=True, timeout=8)
        assert a.seal() == 2
        assert persisted(a.database) == {"before", "after"}


def test_local_packing_does_not_prefetch_extra_results(archive_rig, tmp_path):
    q, m = archive_rig
    a = ArchiveManager(SimpleNamespace(manager=m, redis=q))
    cfg = dict(mode="thread", store_samples=True, pack_buckets=True)
    path = str(tmp_path / "samples.hdf5")
    a.configure(cfg, path)
    writer = SimpleArchiver(
        q, path, sample_root=str(tmp_path / "SAMPLE"), archiver_config=cfg
    )
    try:
        for uid in ("first", "second"):
            q.submit_result(dict(uuid=uid))
        assert writer._delivery.pull(0, block=False)["uuid"] == "first"
        assert q.r.llen(keys(m.epoch)[0]) == 1
        assert q.get_queue_lengths()["archive_queue_length"] == 1
    finally:
        writer.stop(drain=False)


def test_large_receipt_is_bounded_and_exact(archive_rig):
    from jarvishep2.management.delivery import Delivery

    q, m = archive_rig
    w = Delivery(q, "scan", m.owner, m.epoch, bind(q, m))
    ids = [f"uid-{idx}" for idx in range(1025)]
    from jarvishep2.queue.redis_queue import ARCHIVE_QUEUE
    import json

    q.r.rpush(ARCHIVE_QUEUE, *(json.dumps(dict(uuid=uid)) for uid in ids))
    batch = [w.pull(0, block=False) for _ in ids]
    w.commit(batch)
    assert not q.missing_archived_uuids("scan", ids)
    pending, committed = keys(m.epoch)
    assert not q.r.llen(pending) and q.r.scard(committed) == len(ids)


def test_checkpoint_cut_survives_later_results(archive_rig, tmp_path):
    import os
    from jarvishep2.runtime import checkpoint_store as store

    q, a, w = setup_writer(archive_rig, tmp_path)
    sampler = SimpleNamespace(config={"Runtime": {"store_samples": True}})
    core = SimpleNamespace(redis=q, sampler=sampler,
                           factory=SimpleNamespace(manager=archive_rig[1], archive_manager=a))
    path = tmp_path / "checkpoint.sqlite"
    q.publish_feedback(dict(uuid="b", sample_index=1, terminal_status="Completed"))
    payload = dict(sampler_state=dict(completed_count=1, failed_count=0,
                                       unfinished={1: dict(uuid="b"), 2: dict(uuid="c")}))
    store.capture(core, payload, 1)
    q.submit_result(dict(uuid="c", status="Completed", observables={"x": 2}))
    assert w.stop(producers_stopped=True)
    store.commit_cut(path, payload, q, "run", os.getppid())
    loaded = store.load(path)
    assert loaded["sampler_state"]["unfinished"] == {2: dict(uuid="c")}
    boundary = loaded["_archive_boundary"]
    assert len(boundary["shards"][0]["products"]) == 64
    store.verify_prefix(tmp_path, boundary)
    assert persisted(a.database) == {"a", "b", "c"}
    store.isolate_tail(tmp_path, boundary)
    store.isolate_tail(tmp_path, boundary)
    assert persisted(a.database) == {"a", "b"}
    (tmp_path / "samples.0001.hdf5").write_bytes(b"damaged")
    with pytest.raises(ValueError, match="shard changed"):
        store.verify_prefix(tmp_path, boundary)
