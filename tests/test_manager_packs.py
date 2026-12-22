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
    boundary = {"scan_id": first.scan_id}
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


@pytest.mark.parametrize("redis_lost", [False, True])
@pytest.mark.parametrize("shadow", [False, True])
def test_resume_calculator_requires_quiescent_same_scan(tmp_path, server, redis_lost, shadow):
    import json
    import os
    import pickle
    import subprocess
    import sys
    from jarvishep2.management.general import BOARD
    from jarvishep2.management.writer_fence import WriterSlots
    from jarvishep2.queue.redis_queue import CONTROL_LOCK, RedisQueue
    from jarvishep2.runtime.factory import TaskFactory

    server.flushdb()
    old = subprocess.Popen([sys.executable, "-c", "pass"])
    old.wait(timeout=5)
    owner = f"{os.uname().nodename}:{old.pid}:run"
    directory = tmp_path / "writers"
    config = dict(control_lock_owner=owner, _calculator_fence=str(directory),
                  calculator_modules=[dict(name="X", path=str(tmp_path / "@PackID"), make_parallel=1)])
    from jarvishep2.calculators.runtime_preparer import install_stamp_path
    if shadow:
        config["calculator_modules"][0].update(clone_shadow=True, source=str(tmp_path / "src"))
    stamp = tmp_path / install_stamp_path(str(tmp_path / "001"))
    stamp.parent.mkdir()
    stamp.write_text("old")
    server.set(CONTROL_LOCK, owner)
    first = TaskFactory()
    first.redis = RedisQueue(client=server)
    first.reserve_calculators(config)
    manager, cm, guard = first._reservation
    manager.initialize()
    cm.register()
    key = cm.pools["X"].key
    server.hset(key, "slot/001", '{"state":"held","instance":"orphan"}')
    if shadow:
        server.hset(key, "slot/001", '{"state":"free","mode":"","rebuild":true}')
    marker = tmp_path / ".001.jarvis-owner"
    original = marker.read_bytes()
    if redis_lost:
        server.flushdb()
    server.set(CONTROL_LOCK, "next")
    config.update(control_lock_owner="next", _checkpoint_scan_id=manager.scan_id)
    second = TaskFactory()
    second.redis = first.redis
    with pytest.raises(RuntimeError, match="writer still active"):
        second.reserve_calculators(config)
    guard.fence.close()  # Simulate abrupt controller exit without finish().
    with pytest.raises(RuntimeError, match="unverified"):
        second.reserve_calculators(dict(config, _checkpoint_scan_id="foreign"))
    slots = WriterSlots(directory, "worker", 2)
    child = pickle.loads(pickle.dumps(slots))
    with pytest.raises(RuntimeError, match="writer still active"):
        second.reserve_calculators(config)
    child.stream.close()
    del child  # mmap also holds a duplicate of the locked descriptor.
    for pid, group in [(os.getpid(), 0), (0, os.getpgrp()), (0, -1)]:
        slots[0], slots[1] = pid, group
        with pytest.raises(RuntimeError, match="writer"):
            second.reserve_calculators(config)
        assert marker.read_bytes() == original
        assert bool(server.exists(BOARD)) != redis_lost
    slots[1] = 0
    assert stamp.exists()
    second.reserve_calculators(config)
    assert stamp.exists() == (not shadow)
    new, pools, new_guard = second._reservation
    assert new.epoch != manager.epoch and new.scan_id == manager.scan_id
    assert json.loads(marker.read_text())["epoch"] == new.epoch
    assert not server.exists(key, BOARD)
    new.initialize()
    pools.register()
    assert pools.summary("X")["free"] == 1
    new.command(0, "stopping")
    new.command(1, "stopped")
    new_guard.finish()
    assert not marker.exists()


def test_unindexed_writer_roster_cannot_prove_quiescence(tmp_path):
    from uuid import uuid4
    from jarvishep2.management.writer_fence import WriterFence

    old = str(uuid4())
    (tmp_path / "boot").write_text(old)
    fence = WriterFence(tmp_path)
    try:
        fence.acquire()
        with pytest.raises(RuntimeError, match="invalid Calculator writer roster"):
            fence.check_previous(required=True)
        assert (tmp_path / "boot").read_text() == old
    finally:
        fence.close()


def test_reboot_retires_unknown_spawn_only_after_worker_unlock(tmp_path, monkeypatch):
    from uuid import uuid4
    from jarvishep2.management import writer_fence as wf

    boot = str(uuid4())
    monkeypatch.setattr(wf, "_boot", lambda: boot)
    fence = wf.WriterFence(tmp_path)
    try:
        fence.acquire()
        fence.check_previous()
        slots = wf.WriterSlots(tmp_path, "old", 2)
        slots[1] = -1
        with pytest.raises(RuntimeError, match="writer unknown"):
            fence.check_previous()
        boot = str(uuid4())
        fence.check_previous()
        assert not slots.path.exists()
    finally:
        fence.close()


def test_missing_or_replaced_writer_blocks_takeover_even_after_redis_loss(tmp_path):
    import pickle
    from jarvishep2.management.writer_fence import WriterFence, WriterSlots

    fence = WriterFence(tmp_path)
    fence.acquire()
    fence.check_previous()
    slots = WriterSlots(tmp_path, "worker", 2)
    child = pickle.loads(pickle.dumps(slots))
    fence.close()
    moved = slots.path.rename(tmp_path / "moved")
    guard = WriterFence(tmp_path)
    try:
        guard.acquire()
        with pytest.raises(RuntimeError, match="missing Calculator writer"):
            guard.check_previous(required=True)
        slots.path.write_bytes(moved.read_bytes())
        with pytest.raises(RuntimeError, match="file changed"):
            guard.check_previous(required=True)
        moved.replace(slots.path)
        with pytest.raises(RuntimeError, match="still active"):
            guard.check_previous(required=True)
        child.stream.close()
        del child
        slots.retire()
        guard.check_previous(required=True)
        assert not slots.path.exists()
    finally:
        guard.close()
