from unittest.mock import Mock

import pytest

from jarvishep2.runtime.checkpoint_policy import CheckpointPolicy


@pytest.mark.parametrize("done,total,enabled", [(499,1000,True),(500,1000,False),
    (2,5,True),(3,5,False),(0,None,True),(0,0,False)])
def test_decide_once_after_ten_minutes(done, total, enabled):
    now = [0]
    create = Mock()
    policy = CheckpointPolicy(create, Mock(), clock=lambda: now[0])
    policy.begin()
    policy.observe(done, total)
    now[0] = 600
    policy.tick()
    assert policy.enabled is None and not policy.requested()
    create.assert_not_called()
    now[0] += .01
    policy.observe(1000, 1000)
    assert policy.enabled is enabled
    assert policy.requested() is enabled
    assert create.call_count == int(enabled)
    policy.finish()


def test_pause_and_recovered_task():
    now = [0]
    policy = CheckpointPolicy(Mock(), Mock(), clock=lambda: now[0])
    policy.begin()
    now[0] = 100
    policy.tick(True)
    now[0] = 1000
    policy.tick(False)
    assert not policy.requested()
    now[0] += 501
    policy.tick()
    assert policy.requested()
    again = CheckpointPolicy(Mock(), Mock(), resumed=True)
    assert not again.requested()
    again.begin()
    assert again.requested()
    again.writer.available.return_value = False
    assert not again.submit({})
    again.writer.submit.assert_not_called()


def test_sqlite_rollback_and_retention(tmp_path):
    import sqlite3
    from jarvishep2.runtime.checkpoint_store import load, publish

    path = tmp_path / "checkpoint.sqlite"
    def fail():
        raise RuntimeError("lost lease")
    with pytest.raises(RuntimeError):
        publish(path, {}, {}, validate=fail)
    assert not path.exists()
    for n in range(5):
        publish(path, {"n": n}, {"rows": n})
    with pytest.raises(RuntimeError):
        publish(path, {"n": 9}, {}, validate=fail)
    assert load(path)["n"] == 4
    with sqlite3.connect(path) as db:
        assert db.execute("SELECT count(*) FROM snapshots").fetchone()[0] == 3


def test_chain_history_prefix(tmp_path):
    from jarvishep2.runtime.checkpoint_store import history_digest, isolate_tail, verify_prefix
    history = tmp_path / "chain_history.csv"
    history.write_bytes(b"first-second-tail")
    boundary = dict(rows=0, shards=[], history=[(6, history_digest(tmp_path, 0, 6)),
                                               (13, history_digest(tmp_path, 6, 13))])
    verify_prefix(tmp_path, boundary)
    isolate_tail(tmp_path, boundary)
    isolate_tail(tmp_path, boundary)
    assert history.read_bytes() == b"first-second-"
    history.write_bytes(b"wrong-second-")
    with pytest.raises(ValueError):
        verify_prefix(tmp_path, boundary)


def test_checkpoint_products_survive_packing_and_reject_missing_files(tmp_path):
    import json
    from jarvishep2.io.sample_bucket import pack_bucket_dir
    from jarvishep2.runtime.checkpoint_store import check_products
    bucket = tmp_path / "000001"
    folder = bucket / "abc"
    folder.mkdir(parents=True)
    source = folder / "out"
    handle = {"records": [json.dumps(dict(uuid="abc", bucket_dir=str(bucket), product_list=["out"]))]}
    with pytest.raises(FileNotFoundError):
        check_products(handle, tmp_path)
    source.write_text("complete")
    check_products(handle, tmp_path, sync=True)
    pack_bucket_dir(str(bucket))
    check_products(handle, tmp_path)
    handle["records"].append(json.dumps(dict(uuid="xyz", bucket_dir=str(bucket), product_list=["out"])))
    with pytest.raises(ValueError, match="missing packed"):
        check_products(handle, tmp_path)


@pytest.mark.parametrize("damage", ["none", "duplicate", "missing", "wrong", "ahead"])
def test_legacy_migration_only_replays_missing_work(tmp_path, damage):
    from jarvishep2.runtime.checkpoint_legacy import reconcile_legacy
    from jarvishep2.io.database import SimpleHDF5Writer
    import copy

    state = dict(next_sample_index=3, completed_count=1, failed_count=0,
                 unfinished={1: {"uuid": "b"}, 2: {"uuid": "c"}})
    payload = {"sampler_state": copy.deepcopy(state)}
    rows = [dict(uuid="a", sample_index=0), dict(uuid="b", sample_index=1, status="Failed")]
    if damage == "duplicate":
        rows.append(rows[0])
    if damage == "missing":
        rows.pop(0)
    if damage == "wrong":
        rows[1]["uuid"] = "bad"
    if damage == "ahead":
        rows.append(dict(uuid="z", sample_index=3))
    path = tmp_path / "samples.hdf5"
    SimpleHDF5Writer(str(path)).add_records(rows)
    before = path.read_bytes()
    if damage == "none":
        reconcile_legacy(tmp_path, payload, "random", expected=["a", "b", "c"])
        assert payload["_legacy_counts"] == {"rows": 2, "failed": 1}
        assert payload["sampler_state"]["unfinished"] == {2: {"uuid": "c"}}
        assert payload["sampler_state"]["failed_count"] == 1
    else:
        with pytest.raises(ValueError, match="legacy"):
            reconcile_legacy(tmp_path, payload, "random", expected=["a", "b", "c"])
        assert payload == {"sampler_state": state}
    assert path.read_bytes() == before


def test_legacy_mcmc_counts_only_evaluations(tmp_path):
    from jarvishep2.runtime.checkpoint_legacy import reconcile_legacy
    from jarvishep2.io.database import SimpleHDF5Writer

    payload = {"sampler_state": {"progress": {"total_proposed": 3,
                "log_counters": {"prior_rejected": 2}}, "pending": {}}}
    SimpleHDF5Writer(str(tmp_path / "samples.hdf5")).add_record({"uuid": "a"})
    reconcile_legacy(tmp_path, payload, "toymcmc")
    assert payload["_legacy_counts"] == {"rows": 1, "failed": 0}
    payload["sampler_state"]["pending"] = {"a": {}}
    with pytest.raises(ValueError, match="pending"):
        reconcile_legacy(tmp_path, payload, "toymcmc")


def test_packed_products_resolve_numbered_collisions(tmp_path):
    import json
    from pathlib import Path
    from jarvishep2.io.sample_bucket import pack_bucket_dir
    from jarvishep2.runtime.checkpoint_store import check_products

    bucket = tmp_path / "000001"
    records = []
    for uid in ("a", "b"):
        (bucket / uid).mkdir(parents=True)
        (bucket / uid / "out").write_text(uid)
        records.append(json.dumps(dict(uuid=uid, bucket_dir=str(bucket), product_list=["out"])))
        archive = pack_bucket_dir(str(bucket))
    assert archive.endswith("__0001.tar.gz")
    check_products({"records": records}, tmp_path, sync=True)
    Path(archive).unlink()
    with pytest.raises(ValueError, match="missing packed"):
        check_products({"records": records}, tmp_path)


def test_packed_checkpoint_keeps_directory_products(tmp_path):
    import json
    from jarvishep2.archive_handoff import list_product_names
    from jarvishep2.io.sample_bucket import pack_bucket_dir
    from jarvishep2.runtime.checkpoint_store import check_products
    bucket = tmp_path / "000001"
    folder = bucket / "abc"
    (folder / "plots").mkdir(parents=True)
    (folder / "plots" / "mass.pdf").write_bytes(b"ok")
    (folder / "empty").mkdir()
    row = dict(uuid="abc", bucket_dir=str(bucket), product_list=list_product_names(str(folder)))
    records = {"records": [json.dumps(row)]}
    check_products(records, tmp_path, sync=True)
    pack_bucket_dir(str(bucket))
    check_products(records, tmp_path, sync=True)
    row["product_list"].append("absent")
    with pytest.raises(ValueError, match="missing packed"):
        check_products({"records": [json.dumps(row)]}, tmp_path)


def test_archive_completion_protects_against_stale_final_snapshot(tmp_path):
    from types import SimpleNamespace
    from jarvishep2.runtime.checkpoint_store import record_completion, completed_outcome

    path = tmp_path / "checkpoint.sqlite"
    path.touch()
    core = Mock(config={"Sampling": {"Method": "Random"}}, _scan_completed=True,
                _interrupt_requested=False, _control_lock_owner="owner", _checkpoint_task_id="task")
    core.redis.get_control_lock_owner.return_value = "owner"
    core.checkpoint_file.return_value = str(path)
    core._resolve_database_dir.return_value = str(tmp_path)
    core.sampler = SimpleNamespace(_management_draining=True)
    boundary = dict(rows=0, failed=0, scan_id="id", shards=[])
    core._resume_checkpoint_payload = {"_archive_boundary": boundary}
    archive = Mock(initial_results=3, records=29, manager=Mock(scan_id="id"))
    record_completion(core, archive)
    assert completed_outcome(core) is None
    core.sampler._management_draining = False
    record_completion(core, archive)
    with pytest.raises(ValueError, match="already completed"):
        completed_outcome(core)
    assert path.exists()


def test_mcmc_repeated_cut_only_accepts_verified_pending_history(tmp_path):
    from jarvishep2.runtime.checkpoint_store import check_window
    from jarvishep2.management.archive_index import create, connect
    from jarvishep2.io.database import SimpleHDF5Writer

    path = tmp_path / "samples.hdf5"
    SimpleHDF5Writer(str(path)).add_record({"uuid": "old"})
    cut = dict(rows=2, feedback=[("q", {"uuid": "old"}), ("q", {"uuid": "new"})])
    payload = dict(method="toymcmc", sampler_state=dict(pending={"old": {}, "new": {}}))
    with connect(create(str(path))) as db:
        db.execute("INSERT INTO expected VALUES ('new', X'01')")
        with pytest.raises(ValueError, match="disagreement"):
            check_window(payload, cut, db)
        cut["replay"] = {"old"}
        check_window(payload, cut, db)
        assert payload["replay_feedback"] == cut["feedback"]
        db.execute("DELETE FROM expected WHERE uid='old'")
        with pytest.raises(ValueError, match="disagreement"):
            check_window(payload, cut, db)


@pytest.mark.parametrize("damage", [None, "foreign", "index", "duplicate", "missing"])
def test_adaptive_legacy_accepts_only_exact_unordered_uuid_set(tmp_path, damage):
    from jarvishep2.runtime.checkpoint_legacy import reconcile_legacy
    from jarvishep2.io.database import SimpleHDF5Writer
    from jarvishep2.sampling.stateless_batch import deterministic_sampler_uuid

    payload = dict(sampler_state=dict(accepted_index=3, next_sample_index=3, seed=11))
    ids = [deterministic_sampler_uuid(prefix="abridson", seed=11, sample_index=i)
           for i in range(3)]
    rows = [dict(uuid=ids[2]), dict(uuid=ids[0], sample_index=None, status="Failed"),
            dict(uuid=ids[1], sample_index=1)]
    if damage == "foreign":
        rows[0]["uuid"] = "foreign"
    if damage == "index":
        rows[0]["sample_index"] = 0
    if damage == "duplicate":
        rows[0]["uuid"] = ids[1]
    if damage == "missing":
        rows.pop()
    writer = SimpleHDF5Writer(str(tmp_path / "samples.hdf5"))
    for record in rows:
        writer.add_record(record)
    if damage:
        with pytest.raises(ValueError, match="identity|duplicate|count"):
            reconcile_legacy(tmp_path, payload, "adaptivebridson")
    else:
        reconcile_legacy(tmp_path, payload, "adaptivebridson")
        assert payload["_legacy_counts"] == {"rows": 3, "failed": 1}


@pytest.mark.parametrize("source_name", ["runtime.pickle", "state.pkl"])
def test_completed_legacy_without_sqlite_binds_source_and_final_files(tmp_path, source_name):
    from types import SimpleNamespace
    from jarvishep2.io.database import SimpleHDF5Writer
    from jarvishep2.runtime.checkpoint_store import record_completion, completed_outcome

    source = tmp_path / source_name
    source.write_bytes(b"old checkpoint")
    core = Mock(config={"Sampling": {"Method": "Random"}}, _scan_completed=True,
                _interrupt_requested=False, _control_lock_owner="owner", _checkpoint_task_id="task",
                _resume_checkpoint_source=str(source), _resume_checkpoint_payload={"sampler_state": {}},
                sampler=SimpleNamespace())
    core.redis.get_control_lock_owner.return_value = "owner"
    core.checkpoint_file.return_value = str(tmp_path / "runtime.pickle")
    core._resolve_database_dir.return_value = str(tmp_path)
    writer = SimpleHDF5Writer(str(tmp_path / "samples.hdf5"))
    writer.add_record(dict(uuid="first"))
    writer.add_record(dict(uuid="last", status="Failed"))
    archive = Mock(initial_results=1, records=1, manager=Mock(scan_id="id"))
    record_completion(core, archive)
    outcome = completed_outcome(core)
    assert (outcome.archived, outcome.completed, outcome.failed) == (2, 1, 1)
    assert outcome.extras["already_completed"]
    source.write_bytes(b"other checkpoint")
    with pytest.raises(ValueError, match="evidence changed"):
        completed_outcome(core)
    source.write_bytes(b"old checkpoint")
    writer.add_record(dict(uuid="extra"))
    with pytest.raises(ValueError, match="evidence changed"):
        completed_outcome(core)


@pytest.mark.parametrize("packed", [False, True])
@pytest.mark.parametrize("damage", ["missing", "truncated", "empty_dir"])
def test_checkpoint_shard_detects_nested_product_loss(tmp_path, packed, damage):
    from jarvishep2.io.database import SimpleHDF5Writer, _open_hdf5_readonly
    from jarvishep2.io.sample_bucket import pack_bucket_dir
    from jarvishep2.runtime.checkpoint_store import check_products, verify_prefix, file_fingerprint

    database = tmp_path / "DATABASE"
    database.mkdir()
    shard = database / "samples.0001.hdf5"
    root = tmp_path / "SAMPLE"
    bucket = root / "000001"
    folder = bucket / "abc" / "plots"
    (folder / "empty").mkdir(parents=True)
    file = folder / "mass.pdf"
    file.write_bytes(b"123")
    (folder / "other").write_bytes(b"ok")
    SimpleHDF5Writer(str(shard)).add_record(dict(uuid="abc", bucket_dir=str(bucket),
                                                  product_list=["plots"]))
    with _open_hdf5_readonly(str(shard)) as handle:
        digest = check_products(handle, root, sync=True)
    boundary = dict(rows=1, shards=[dict(count=1, samples=True, products=digest,
                                        **file_fingerprint(str(shard)))])
    verify_prefix(database, boundary)
    if packed:
        from pathlib import Path
        archive = Path(pack_bucket_dir(str(bucket), prune=False))
        verify_prefix(database, boundary)
        archive.unlink()
    if damage == "missing":
        file.unlink()
    elif damage == "truncated":
        file.write_bytes(b"x")
    else:
        (folder / "empty").rmdir()
    if packed:
        pack_bucket_dir(str(bucket))
    with pytest.raises(ValueError, match="product tree changed"):
        verify_prefix(database, boundary)


@pytest.mark.parametrize("race", ["newer", "replaced", "completed", "lost", "none"])
def test_isolation_only_for_current_snapshot(tmp_path, race):
    from jarvishep2.runtime.checkpoint_store import publish, load, isolate_current_tail
    path = tmp_path / "checkpoint.sqlite"
    core = Mock(_control_lock_owner="owner")
    core.redis.get_control_lock_owner.return_value = "other" if race == "lost" else "owner"
    core.checkpoint_file.return_value = str(path)
    core._resolve_database_dir.return_value = str(tmp_path)
    boundary = dict(rows=0, shards=[], scan_id="id")
    publish(path, {"n": 0}, boundary)
    loaded = load(path)["_archive_boundary"]
    tail = tmp_path / "samples.0001.hdf5"
    tail.write_bytes(b"newer")
    if race == "newer":
        publish(path, {"n": 1}, dict(boundary, rows=1, shards=[{"count": 1}]))
    elif race == "replaced":
        path.unlink()
        publish(path, {"n": 1}, boundary)
    elif race == "completed":
        (tmp_path / "completed.json").write_text("{}")
    elif race == "none":
        isolate_current_tail(core, loaded)
        assert not tail.exists()
        return
    with pytest.raises(RuntimeError, match="checkpoint changed|lost control"):
        isolate_current_tail(core, loaded)
    assert tail.read_bytes() == b"newer"
    assert not list(tmp_path.glob(".after-checkpoint-*"))
