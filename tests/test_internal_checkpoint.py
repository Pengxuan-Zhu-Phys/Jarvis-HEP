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
