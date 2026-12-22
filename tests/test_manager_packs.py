"""Fault injection on the same epoch-bound PackID claims used by real Workers."""

from concurrent.futures import ThreadPoolExecutor
import threading

import pytest
from redis.exceptions import TimeoutError as RedisTimeout

from test_management import callers, rig as rig, server as server


@pytest.mark.parametrize("shared", [False, True])
@pytest.mark.parametrize("fault", ["none", "lost_reply", "old_heartbeat"])
def test_single_directory(rig, tmp_path, shared, fault, monkeypatch):
    cm, (a, b, c) = callers(rig, tmp_path, shared)
    mode = "a" if shared else ""
    path = tmp_path / "001"
    path.mkdir()
    output = path / "output"
    history, observed = [], []
    writing, done = threading.Event(), threading.Event()

    def invoke(client, number, seq):
        claim = client.acquire(seq, mode=mode, timeout=0, affinity_wait_sec=0)
        assert claim.pack == "001"
        history.append(number)
        output.write_text(str(number))
        if number == 2:
            writing.set()
            assert done.wait(5)
            observed.append(output.read_text())
        return claim

    first = invoke(a, 1, 1)
    if fault == "lost_reply":
        original = a._script
        def drop(**kwargs):
            original(**kwargs)
            raise RedisTimeout("post-commit timeout")
        with monkeypatch.context() as patches:
            patches.setattr(a, "_script", drop)
            with pytest.raises(RedisTimeout):
                a.finish(first, ready=mode)
    else:
        assert a.finish(first, ready=mode) == "released"
    with ThreadPoolExecutor(1) as pool:
        second = pool.submit(invoke, b, 2, 1)
        try:
            assert writing.wait(5)
            if fault == "lost_reply":
                assert a.finish(first, ready=mode) == "done"
            elif fault == "old_heartbeat":
                q, _ = rig
                q.sweep_held_calc_slots({"X": "001"})
                assert b.finish(first, ready=mode) == "stale"
            assert cm.snapshot("X")["001"]["instance"] == b.identity.instance
            with pytest.raises(TimeoutError, match="acquiring calculator slot"):
                invoke(c, 3, 1)
        finally:
            done.set()
        assert b.finish(second.result(), ready=mode) == "released"
    assert (history, observed) == ([1, 2], ["2"])
    assert c.finish(invoke(c, 3, 2), ready=mode) == "released"
    assert history == [1, 2, 3]


@pytest.mark.parametrize("shared", [False, True])
def test_loss_after_pop(rig, tmp_path, shared, monkeypatch):
    cm, (a, b, _) = callers(rig, tmp_path, shared)
    mode = "a" if shared else ""
    original = a._script
    def drop(**kwargs):
        original(**kwargs)
        raise RedisTimeout("after pop")

    with monkeypatch.context() as patches:
        patches.setattr(a, "_script", drop)
        with pytest.raises(RedisTimeout):
            a.acquire(1, mode=mode, timeout=0)
    assert cm.snapshot("X")["001"]["instance"] == a.identity.instance
    assert b.change("claim", 1, mode) == "waiting"
    recovered = a.acquire(1, mode=mode, timeout=0)
    assert recovered.pack == "001"
    assert a.finish(recovered, ready=mode) == "released"
    assert cm.summary("X")["free"] == 1


def test_repeated_orphan_recovery_is_scoped_to_opera_scan(server, monkeypatch):
    import os
    from jarvishep2.management.general import BOARD, GeneralManager
    from jarvishep2.queue.redis_queue import CONTROL_LOCK, RedisQueue
    from jarvishep2.runtime.checkpoint_store import retire_orphan_board

    server.flushdb()
    queue = RedisQueue(client=server)
    old = f"{os.uname().nodename}:{os.getpid()}:old"
    server.set(CONTROL_LOCK, old)
    first = GeneralManager(server, old)
    boundary = {"marker": f"checkpoint:{first.epoch}:cut"}
    server.hdel(BOARD, "scan_id")  # old checkpoint and old board
    server.set(CONTROL_LOCK, "new")
    retire_orphan_board(queue, "new", boundary)
    assert server.exists(BOARD)  # owner still alive
    def dead(pid, sig):
        raise ProcessLookupError
    monkeypatch.setattr(os, "kill", dead)
    retire_orphan_board(queue, "new", boundary)
    assert not server.exists(BOARD)
    server.set(CONTROL_LOCK, old)
    second = GeneralManager(server, old, scan_id=first.epoch)
    assert second.epoch != first.epoch
    server.set(CONTROL_LOCK, "new")
    retire_orphan_board(queue, "new", dict(boundary, scan_id="other"))
    assert server.exists(BOARD)
    server.hset(BOARD, "pools", '["X"]')
    retire_orphan_board(queue, "new", boundary)
    assert server.exists(BOARD)
    server.hset(BOARD, "pools", "[]")
    retire_orphan_board(queue, "new", boundary)
    assert not server.exists(BOARD)
