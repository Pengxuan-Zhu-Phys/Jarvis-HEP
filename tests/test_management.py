"""Integration tests for the isolated candidate team, never the user's Redis."""

from types import SimpleNamespace
import shutil
import time
from unittest.mock import Mock

import pytest

from scripts.benchmark_manager import private_redis
from jarvishep2.management.general import GeneralManager, BOARD, PERMIT
from jarvishep2.queue.redis_queue import CONTROL_LOCK, RedisQueue
from jarvishep2.runtime.factory import TaskFactory

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def server():
    if not shutil.which("redis-server"):
        pytest.skip("needs redis-server")
    with private_redis() as (client, root):
        yield client


@pytest.fixture
def rig(server):
    server.flushdb()
    q = RedisQueue(client=server)
    assert q.claim_control_lock("run")
    manager = GeneralManager(server, "run")
    return q, manager


def test_pause_reasons_and_stale_commands(rig):
    q, m = rig
    assert m.command(0, "running").version == 1
    assert m.command(1, "pause", "user").mode == "paused"
    m.command(2, "pause", "archive")
    assert m.command(3, "resume", "archive").mode == "paused"
    with pytest.raises(ValueError):
        m.command(2, "resume", "user")
    with pytest.raises(ValueError):
        m.command(4, "draining")
    assert m.command(4, "resume", "user").mode == "running"
    m.command(5, "draining")
    m.command(6, "stopping")
    with pytest.raises(ValueError):
        m.command(7, "running")
    m.command(7, "stopped")
    assert q.r.hget(BOARD, "mode") == "stopped"


def test_lease_is_not_management_progress(rig):
    q, m = rig
    m.tick()
    assert q.r.get(PERMIT) == m.epoch
    q.r.pexpire(PERMIT, 1)
    time.sleep(0.01)
    assert q.refresh_control_lock("run")
    assert q.r.get(PERMIT) is None
    with pytest.raises(RuntimeError):
        m.tick()
    q.r.set(CONTROL_LOCK, "different")
    with pytest.raises(RuntimeError):
        m.command(0, "running")
    assert m.state.version == 0


def test_manager_failure_stops_refresh(rig):
    q, m = rig
    m.start(Mock(side_effect=OSError("simulated outage")), interval=0.02)
    assert m._stop.wait(2)
    m.stop()
    with pytest.raises(RuntimeError, match="lost progress"):
        m.check_progress()
    assert not q.r.get(PERMIT)


def test_candidate_watchdog_reports_only(rig):
    q, m = rig
    f = TaskFactory()
    f.redis = q
    f.workers = [
        SimpleNamespace(
            worker_id=0, management_instance="first", is_alive=lambda: False
        )
    ]
    f._handle_worker_failure = Mock(side_effect=AssertionError)
    f._fill_empty_slots = Mock(side_effect=AssertionError)
    for _ in range(2):
        f._watchdog.inspect_workers(report=m.report)
    (report,) = m.reports()
    assert report.instance == "first" and report.reason == "process_exit"
    f.workers[0].management_instance = "second"
    f._watchdog.inspect_workers(report=m.report)
    m.acknowledge(report)
    assert [r.instance for r in m.reports()] == ["second"]


def test_worker_registration_reuse_and_cooldown(rig, monkeypatch):
    from jarvishep2.management.workers import WorkerManager

    q, m = rig
    factory = TaskFactory()
    factory.redis = q
    workers = WorkerManager(factory, m, 1, {})

    def launch(worker):
        worker.is_alive = Mock(return_value=True)
        worker.startup_status = Mock(return_value=None)

    monkeypatch.setattr(factory, "_launch_worker", launch)
    old = workers.hire(0)
    identity = old.management_identity
    assert not workers.activate(old)
    assert q.r.hget(BOARD, "worker/0").startswith("starting/")
    old.startup_status.return_value = {"ready": True}
    assert workers.activate(old)
    with pytest.raises(ValueError):
        workers.hire(0)
    assert workers.revoke(identity)
    assert not workers.activate(old)
    assert not workers.retire(old)
    old.is_alive.return_value = False
    q.r.lpush(q._inflight_key("0"), "unfinished")
    assert not workers.retire(old)
    q.r.delete(q._inflight_key("0"))
    assert workers.retire(old)
    m.tick()
    m.command(0, "running")
    workers.replenish()
    assert not factory.workers
    workers._cooldowns.clear()
    m.command(1, "pause", "user")
    workers.replenish()
    assert not factory.workers
    m.command(2, "resume", "user")
    workers.replenish()
    (new,) = factory.workers
    new.startup_status.return_value = {"ready": True}
    assert workers.activate(new)
    assert not workers.revoke(identity)
    assert q.r.hget(BOARD, "worker/0") == new.management_instance != identity.instance


@pytest.mark.parametrize("failure", ["initialization", "activation"])
def test_failed_replacement_waits_for_exit_then_replenishes(rig, monkeypatch, failure):
    from jarvishep2.management.calculators import CalculatorManager
    from jarvishep2.management.recovery import Recovery
    from jarvishep2.management.tasks import ManagedQueue, TaskManager
    from jarvishep2.management.workers import WorkerManager

    q, m = rig
    factory = TaskFactory()
    factory.redis, factory.manager = q, m
    factory.guard = SimpleNamespace(fence=None)
    factory.staff = WorkerManager(factory, m, 1, {})
    factory.recovery = Recovery(factory.staff, TaskManager(q, {}, 1), CalculatorManager(q, m, {}))
    factory.observe = False
    factory.ready = True

    def launch(worker):
        worker.is_alive = Mock(return_value=True)
        worker._writer_pids = [0]
        worker._startup_status = {"ready": True}
        if not factory._respawn_count:
            if failure == "initialization":
                worker._startup_status = {"error": "temporary failure"}
            else:
                worker.confirm_activation = Mock(side_effect=BrokenPipeError)

    monkeypatch.setattr(factory, "_launch_worker", launch)
    m.tick()
    m.command(0, "running")
    factory._step()
    failed, = factory.workers
    factory._step()
    factory.raise_if_startup_failed()
    if failure == "initialization":
        assert q.r.hget(BOARD, "worker/0") == "starting/" + failed.management_instance
    assert not factory.staff.is_active(failed) and not factory._death_times
    failed.is_alive.return_value = False
    factory._step()
    factory._inspections[failed.management_identity][1].result(timeout=2)
    factory._step()
    assert not factory.workers and len(factory._death_times) == 1
    factory.staff._cooldowns.clear()
    factory._step()
    factory._step()
    replacement, = factory.workers
    assert factory.staff.is_active(replacement) and not factory._parked
    worker = ManagedQueue({}, replacement.management_identity, client=q.r)
    task = dict(uuid="after-replacement", u_coords=[0.25])
    q.push_task(task)
    assert worker.pull_task_to_inflight("0") == task
    assert worker.commit_inflight_result("0", task, dict(task, status="Completed"), None)
    assert q.pull_result(timeout=1)["status"] == "Completed"


def test_failed_launch_does_not_occupy_slot(rig, monkeypatch):
    from jarvishep2.management.workers import WorkerManager

    q, m = rig
    factory = TaskFactory()
    factory.redis = q
    workers = WorkerManager(factory, m, 1, {})
    monkeypatch.setattr(
        factory, "_launch_worker", Mock(side_effect=OSError("launch failed"))
    )
    with pytest.raises(OSError):
        workers.hire(0)
    assert not factory.workers and not q.r.hexists(BOARD, "worker/0")


def activate(q, m, gate=False, codec="json"):
    from jarvishep2.management.workers import Identity
    from jarvishep2.management.tasks import ManagedQueue

    identity = Identity(m.epoch, 0, "session")
    q.r.hset(BOARD, "worker/0", identity.instance)
    w = ManagedQueue({"codec": codec}, identity, client=q.r)
    q._codec = codec
    if gate:
        q.init_archive_admission("gate", 1)
        w._dispatch_epoch = "gate"
    m.tick()
    m.command(0, "running")
    return w


@pytest.mark.parametrize("gate", [False, True])
def test_managed_pause_claim_and_late_result(rig, gate):
    from jarvishep2.management.tasks import TaskManager

    q, m = rig
    w = activate(q, m, gate)
    task = dict(uuid="alpha", u_coords=[0.25])
    out = dict(uuid="alpha", status="Completed", observables={})
    q.push_task(task)
    m.command(1, "pause", "user")
    assert w.pull_task_to_inflight("0") is None
    assert w.occupy_inflight_task("0") is None
    assert int(q.fetch_sample_stats().get("running", 0)) == 0
    m.command(2, "resume", "user")
    assert w.pull_task_to_inflight("0") == task
    assert int(q.fetch_sample_stats()["running"]) == 1
    q.r.hset(BOARD, "worker/0", "revoked/session")
    assert not w.commit_inflight_result("0", task, out, None)
    tm = TaskManager(q, {}, 1)
    assert not tm.recover(w.identity, writers_stopped=False)
    assert tm.recover(w.identity, writers_stopped=True)
    assert tm.recover(w.identity, writers_stopped=True)
    q.r.hset(BOARD, "worker/0", "session")
    retry = w.pull_task_to_inflight("0")
    assert retry == dict(task, _retry_count=1)
    assert not w.commit_inflight_result("0", task, out, None)
    m.command(3, "pause", "user")
    assert w.commit_inflight_result("0", retry, out, None)
    assert not w.commit_inflight_result("0", retry, out, None)
    assert q.pull_result(timeout=1)["uuid"] == "alpha"
    assert q.inflight_tasks("0") == []


@pytest.mark.parametrize("gate", [False, True])
def test_permit_loss_denies_new_work_and_exhaustion_is_terminal(rig, gate):
    from jarvishep2.management.tasks import TaskManager

    q, m = rig
    w = activate(q, m, gate)
    task = dict(uuid="beta", u_coords=[0.3])
    q.push_task(task)
    q.r.delete(PERMIT)
    assert w.pull_task_to_inflight("0") is None
    assert w.occupy_inflight_task("0") is None
    q.r.set(PERMIT, m.epoch)
    assert w.pull_task_to_inflight("0") == task
    q.r.hset(BOARD, "worker/0", "revoked/session")
    tm = TaskManager(q, {}, 0)
    assert tm.recover(w.identity, writers_stopped=True)
    assert q.pull_result(timeout=1)["status"] == "Failed"


@pytest.mark.parametrize("method", ["wait_for_generation", "wait_for_any_feedback"])
def test_managed_feedback_survives_archive_pause(rig, method):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Event
    from unittest.mock import patch
    from jarvishep2.sampling.adaptive_bridson import AdaptiveBridsonSampler

    q, m = rig
    q._general_manager = m
    m.command(0, "running")
    m.restrict("archive", True, revision=1)
    q.publish_proc_board("core", scan_mode="paused", pause_reason="archive")
    sampler = AdaptiveBridsonSampler()
    sampler.set_redis(q)
    sampler._register_pending("ready")
    q.publish_feedback(dict(uuid="ready", logL=-1.0))
    paused = Event()
    with ThreadPoolExecutor(1) as pool, patch.object(m, "check_progress", side_effect=paused.set), \
            patch.object(q, "pull_feedback", wraps=q.pull_feedback) as pull:
        future = pool.submit(getattr(sampler, method), timeout=1)
        try:
            assert paused.wait(1)
            time.sleep(1.05)  # Longer than the feedback budget.
            assert not future.done() and not pull.called
        finally:
            # Leave the display board stale through the first resumed read.
            m.restrict("archive", False, revision=2)
        assert future.result(timeout=2)
        assert not sampler._pending_uuids
        assert pull.call_args.kwargs.get("block", True)


@pytest.mark.parametrize("nested", [False, True])
def test_pause_starts_during_blocking_feedback_read(rig, nested, monkeypatch):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Event
    from jarvishep2.sampling.adaptive_bridson import AdaptiveBridsonSampler
    from jarvishep2.sampling.redis_evaluation_pool import RedisEvaluationPool

    q, manager = rig
    q._general_manager = manager
    manager.command(0, "running")
    reading = Event()
    pull = q.pull_feedback

    def read(**kwargs):
        reading.set()
        return pull(**kwargs)

    monkeypatch.setattr(q, "pull_feedback", read)
    with ThreadPoolExecutor(1) as thread:
        if nested:
            pool = RedisEvaluationPool(q, build_sample=None, timeout=1)
            result = thread.submit(pool._wait_feedback, ["a"], pool._register_waiters(["a"]))
        else:
            sampler = AdaptiveBridsonSampler()
            sampler.set_redis(q)
            sampler._register_pending("a")
            result = thread.submit(sampler.wait_for_generation, timeout=1)
        assert reading.wait(2)
        manager.restrict("archive-writer", True, revision=1)
        time.sleep(1.25)
        manager.restrict("archive-writer", False, revision=2)
        time.sleep(.1)
        q.publish_feedback({"uuid": "a", "logL": -2.0})
        values = result.result(timeout=2)
        assert values == ([-2.0] if nested else [{"uuid": "a", "logL": -2.0}])
        if nested:
            pool.close()


def test_overlapping_restrictions_and_gate_count_once(rig, monkeypatch):
    from jarvishep2.management import general
    from jarvishep2.runtime import dispatch_wait

    q, manager = rig
    q._general_manager = manager
    manager.command(0, "running")
    clock = SimpleNamespace(monotonic=lambda: now)
    monkeypatch.setattr(general, "time", clock)
    monkeypatch.setattr(dispatch_wait, "time", clock)
    now = 10
    wait = dispatch_wait.DispatchWait(q, 1, ["a"])
    manager.restrict("archive", True, revision=1)
    now = 11
    manager.restrict("worker-crashes", True, revision=1)
    now = 12
    manager.restrict("archive", False, revision=2)
    now = 13
    manager.restrict("worker-crashes", False, revision=2)
    monkeypatch.setattr(wait, "_credits", lambda pending: {"a": 2})
    now = 14.5
    assert wait.remaining(["a"]) == pytest.approx(-.5)
    wait.restart(["a"])
    now = 16
    assert wait.remaining(["a"]) == pytest.approx(-.5)


def test_calculator_wait_before_and_during_manager_pause(rig, monkeypatch):
    import json
    from jarvishep2.management import general
    from jarvishep2.runtime import dispatch_wait

    q, manager = rig
    q._general_manager = manager
    manager.command(0, "running")
    clock = SimpleNamespace(monotonic=lambda: now)
    monkeypatch.setattr(general, "time", clock)
    monkeypatch.setattr(dispatch_wait, "time", clock)
    now = 0
    wait = dispatch_wait.DispatchWait(q, 2, ["a"])
    now = 4
    manager.restrict("archive-writer", True, revision=1)
    now = 10
    manager.restrict("archive-writer", False, revision=2)
    now = 11
    # Calculator unavailable for [0, 8], manager paused for [4, 10].
    # Only the last second was chargeable.
    seconds, micros = q.r.time()
    stamp = seconds + micros / 1e6
    q.r.hset(BOARD, "calc_wait/a", json.dumps({"spans": [[stamp - 11, stamp - 3]]}))
    assert wait.remaining(["a"]) == pytest.approx(1, abs=.05)
    assert wait.remaining(["a", "b"]) == pytest.approx(-3)


def test_managed_feedback_pause_honours_interrupt_and_stop(rig):
    from jarvishep2.sampling.adaptive_bridson import AdaptiveBridsonSampler

    q, m = rig
    q._general_manager = m
    m.command(0, "running")
    m.command(1, "pause", "user")
    sampler = AdaptiveBridsonSampler()
    sampler.set_redis(q)
    sampler._register_pending("ready")
    q.publish_feedback(dict(uuid="ready", logL=-1.0))
    sampler.set_interrupt_check(Mock(side_effect=[False, True]))
    with pytest.raises(KeyboardInterrupt):
        sampler.wait_for_generation(timeout=1)
    m.command(2, "stopping")
    sampler.set_interrupt_check(lambda: False)
    with pytest.raises(KeyboardInterrupt):
        sampler.wait_for_generation(timeout=1)
    assert q.pull_feedback(block=False)["uuid"] == "ready"


@pytest.mark.parametrize("kind", ["fixed", "completion"])
def test_sampler_pause_is_resumable(rig, kind):
    from jarvishep2.sampling.fixed_set_sampler import FixedSetSampler
    from jarvishep2.sampling.completion_sampler import CompletionSampler
    from concurrent.futures import ThreadPoolExecutor

    cls = FixedSetSampler if kind == "fixed" else CompletionSampler
    q, m = rig
    q._general_manager = m
    s = SimpleNamespace(redis=q, _interrupt_check=None)
    m.command(0, "running")
    m.command(1, "pause", "user")
    with ThreadPoolExecutor(1) as pool:
        f = pool.submit(cls.check_runtime_control, s)
        try:
            time.sleep(0.05)
            assert not f.done()
        finally:
            m.command(2, "resume", "user")
        f.result(timeout=1)
    m.command(3, "draining")
    cls.check_runtime_control(s)
    assert s._management_draining


def test_claim_commit_wire_round_trips(rig, monkeypatch):
    q, m = rig
    w = activate(q, m)

    def submit(i):
        task = dict(uuid=str(i), u_coords=[0.1])
        q.push_task(task)
        assert w.pull_task_to_inflight("0") == task
        assert w.commit_inflight_result(
            "0", task, dict(uuid=str(i), status="Completed", observables={}), None
        )

    submit(0)
    calls = []
    original = q.r.execute_command

    def trace(*args, **kwargs):
        calls.append(args[0])
        return original(*args, **kwargs)

    monkeypatch.setattr(q.r, "execute_command", trace)
    submit(1)
    assert calls == ["EVALSHA", "EVALSHA"]


def test_msgpack_worker_and_revoked_permission(rig):
    q, m = rig
    from redis import Redis

    with Redis(
        unix_socket_path=q.r.connection_pool.connection_kwargs["path"]
    ) as client:
        binary = RedisQueue({"codec": "msgpack"}, client=client)
        w = activate(binary, m, codec="msgpack")
        task = dict(uuid="a", u_coords=[0.1])
        binary.push_task(task)
        assert w.pull_task_to_inflight("0") == task
        assert w.commit_inflight_result(
            "0", task, dict(uuid="a", status="Completed", observables={}), None
        )


def test_pause_during_blocking_move(rig, monkeypatch):
    q, m = rig
    w = activate(q, m)
    task = dict(uuid="late", u_coords=[0.25])
    move = w._blmove_to_inflight

    def paused_move(key, timeout):
        q.push_task(task)
        raw = move(key, timeout)
        m.command(1, "pause", "user")
        return raw

    monkeypatch.setattr(w, "_blmove_to_inflight", paused_move)
    assert w.pull_task_to_inflight("0", timeout=1) is None
    assert q.inflight_tasks("0") == [task]
    assert int(q.fetch_sample_stats().get("running", 0)) == 0
    m.command(2, "resume", "user")
    assert w.pull_task_to_inflight("0") == task
    assert int(q.fetch_sample_stats()["running"]) == 1


def pools(rig, tmp_path, shared=False, n=1):
    from jarvishep2.management.calculators import CalculatorManager

    q, m = rig
    module = dict(name="X", path=str(tmp_path / "@PackID"), make_parallel=n)
    modules = [module]
    if shared:
        modules = [
            dict(
                module,
                name="X." + mode,
                _shared_mode_pack=True,
                _mode_parent="X",
                _mode_name=mode,
            )
            for mode in ("a", "b")
        ]
    cm = CalculatorManager(q, m, dict(calculator_modules=modules))
    cm.register()
    return cm


@pytest.mark.parametrize("shared", [False, True])
def test_inventory_rejects_reset_or_missing_slot(rig, tmp_path, shared):
    cm = pools(rig, tmp_path, shared, 2)
    assert set(cm.snapshot("X")) == {"001", "002"}
    with pytest.raises(RuntimeError):
        cm.register()
    cm.client.hdel(cm.pools["X"].key, "slot/001")
    with pytest.raises(RuntimeError):
        cm.snapshot("X")


def test_inventory_detects_aliases(tmp_path):
    from jarvishep2.management.calculators import inventory

    source = tmp_path / "source"
    source.mkdir()
    alias = tmp_path / "alias"
    alias.symlink_to(source, target_is_directory=True)
    for modules in (
        [dict(name="X", path=str(source), make_parallel=2)],
        [dict(name="X", path=str(source)), dict(name="Y", path=str(alias / "child"))],
    ):
        with pytest.raises(ValueError, match="overlapping"):
            inventory(dict(calculator_modules=modules), "run")


def callers(rig, tmp_path, shared=False, n=1):
    from jarvishep2.management.claims import Claims
    from jarvishep2.management.workers import Identity

    q, m = rig
    cm = pools(rig, tmp_path, shared, n)
    m.command(0, "running")
    m.tick()
    users = []
    for wid in range(3):
        identity = Identity(m.epoch, wid, f"user-{wid}")
        q.r.hset(BOARD, "worker/" + str(wid), identity.instance)
        users.append(Claims(q.r, cm.pools["X"], identity))
    return cm, users


def test_reply_loss_duplicate_and_stale_release(rig, tmp_path):
    from dataclasses import replace

    cm, (a, b, c) = callers(rig, tmp_path)
    first = a.acquire(1)
    assert a.acquire(1) == first
    assert a.change("claim", 2) == "unresolved"
    assert a.finish(replace(first, pack="002")) == "stale"
    assert a.finish(first) == "released"
    second = b.acquire(1)
    assert a.finish(first) == "done"
    assert b.finish(first) == "stale"
    assert c.change("claim", 1) == "waiting"
    assert cm.snapshot("X")["001"]["instance"] == b.identity.instance
    assert b.finish(second) == "released"
    assert c.acquire(1).pack == "001"


def test_claim_cancellation_and_replay(rig, tmp_path):
    cm, (a, b, c) = callers(rig, tmp_path)
    assert a.change("cancel", 1) == "done"
    assert a.change("claim", 1) == "done"
    old = a.acquire(2)
    assert a.change("cancel", 2) == old
    with pytest.raises(TimeoutError):
        b.acquire(1, timeout=0)
    assert a.finish(old) == "released"
    assert b.change("claim", 1) == "done"
    new = a.acquire(3)
    assert new.pack == old.pack
    assert a.finish(old) == "stale"
    assert a.finish(new, reason="unknown writers") == "quarantined"
    assert a.finish(new) == "quarantined"
    assert c.change("claim", 1) == "waiting"
    assert cm.snapshot("X")["001"]["state"] == "quarantined"


def test_no_ownership_gap_on_interrupted_claim(rig, tmp_path, monkeypatch):
    cm, (a, b, _) = callers(rig, tmp_path)
    script = a._script

    def drop(**kwargs):
        script(**kwargs)
        raise TimeoutError("lost response")

    with monkeypatch.context() as scoped:
        scoped.setattr(a, "_script", drop)
        with pytest.raises(TimeoutError):
            a.acquire(1)
    assert cm.snapshot("X")["001"]["state"] == "held"
    assert b.change("claim", 1) == "waiting"
    assert a.finish(a.acquire(1)) == "released"
    cm.client.hdel(cm.pools["X"].key, "slot/001")
    assert b.change("claim", 1) == "damaged"


def test_shared_modes_switch_only_when_allowed(rig, tmp_path):
    cm, (a, b, c) = callers(rig, tmp_path, True, 2)
    first = a.acquire(1, mode="a")
    other = b.acquire(1, mode="b")
    assert b.finish(other, ready="b") == "released"
    assert c.change("claim", 1, "a", borrow=False) == "waiting"
    assert a.finish(first, ready="a") == "released"
    warm = c.acquire(1, mode="a")
    assert warm.previous == "a" and warm.pack == first.pack
    assert a.finish(first, ready="a") == "done"
    borrowed = b.acquire(2, mode="a", affinity_wait_sec=0)
    assert borrowed.previous == "b"
    assert b.finish(borrowed) == "released"
    assert cm.snapshot("X")[borrowed.pack]["mode"] == ""


@pytest.mark.parametrize("shared", [False, True])
def test_rebuild_does_not_steal_live_pack(rig, tmp_path, shared):
    cm, (a, b, c) = callers(rig, tmp_path, shared, 2)
    mode = "a" if shared else ""
    first = a.acquire(1, mode=mode)
    free = cm.pools["X"].free()
    cm.client.delete(free)
    cm.client.rpush(free, first.pack, first.pack)
    assert b.change("claim", 1, mode) == "repair"
    assert cm.rebuild("X")
    assert b.acquire(1, mode=mode).pack != first.pack
    assert c.change("claim", 1, mode) == "waiting"
    assert a.finish(first) == "released"
    cm.client.delete(cm.pools["X"].key + ":wake")
    assert c.acquire(1, mode=mode).pack == first.pack


def test_summary_accounts_for_quarantine_without_monitor(rig, tmp_path):
    cm, (a, b, c) = callers(rig, tmp_path, True, 3)
    token = a.acquire(1, mode="a")
    assert a.finish(token, reason="unconfirmed command") == "quarantined"
    assert a.finish(token, reason="repeat") == "quarantined"
    assert int(cm.client.hget(cm.pools["X"].key + ":busy", "a")) == 0
    b.acquire(1, mode="b")
    assert cm.summary("X") == dict(free=1, held=1, quarantined=1)
    assert cm.monitor() == {"X:busy": 1, "X:free": 1, "X:quarantined": 1}
    q, _ = rig
    assert q.fetch_calculator_status() == cm.monitor()
    assert q.fetch_calc_occupancy(["X"])["X"] == dict(busy=1, free=1, slots=3, quarantined=1)
    busy = q.fetch_monitor_calc_busy("X")
    assert list(busy.values()) == [str(b.identity.worker_id)]
    assert q.fetch_calc_busy_pack_ids(["X"]) == {"X": (int(next(iter(busy))),)}

    from unittest.mock import patch
    from jarvishep2.management import calculators
    from jarvishep2.monitor.collector import Collector

    collector = Collector(q, pool_names=["X"], host_snapshotter=lambda: {"available": True})
    for page in ("overview", "workers", "factory", "sampler", "samples", "calculators"):
        with patch.object(calculators, "read_slots", wraps=calculators.read_slots) as read:
            frame = collector.tick(page)
            assert not frame.stale, frame.error
            read.assert_called_once()
        assert frame.occupancy["X"] == dict(busy=1, free=1, slots=3, quarantined=1)
        if page == "calculators":
            assert frame.calc_busy == busy
            assert frame.calc_quarantined == (token.pack,)
        else:
            assert frame.calculator_block.pools[0].busy_packs == (int(next(iter(busy))),)
            assert frame.calculator_block.pools[0].quarantined_packs == (int(token.pack),)
    collector.close()


@pytest.mark.parametrize("shared", [False, True])
@pytest.mark.parametrize("fault", ["reply", "heartbeat"])
def test_executor_cannot_release_next_owner(rig, tmp_path, shared, fault):
    from jarvishep2.runtime.worker import Worker
    from jarvishep2.management.execution import ManagedCalculator
    from jarvishep2.sample import Sample
    from redis.exceptions import TimeoutError as RedisTimeout
    from unittest.mock import patch

    cm, (a, b, c) = callers(rig, tmp_path, shared)
    q, _ = rig
    worker = Worker(0, {}, {})
    worker._redis = q
    worker.management_identity = a.identity
    worker._managed_calculators = {"X": ManagedCalculator(worker, a.pool)}
    config = (
        dict(_shared_mode_pack=True, _mode_parent="X", _mode_name="a") if shared else {}
    )
    module = Mock(config=config)
    module.should_run.return_value = True
    module.execute.return_value = {"result": 2}
    worker._calculators = {"X": module}
    managed = worker._managed_calculators["X"]
    mode = "a" if shared else ""
    claims = []

    def finish(claim, **kwargs):
        result = a.finish(claim, **kwargs)
        if not claims:
            assert result == "released"
            claims.append(b.acquire(1, mode=mode))
            (tmp_path / "001").write_text("B")
            if fault == "reply":
                raise RedisTimeout("post-commit timeout")
            q.sweep_held_calc_slots({"X": "001"})
        return result

    with patch.object(managed.claims, "finish", finish):
        worker._run_calculator_step("X", Sample(uuid="original"))
    assert cm.snapshot("X")["001"]["instance"] == b.identity.instance
    assert c.change("claim", 1, mode) == "waiting"
    assert (tmp_path / "001").read_text() == "B"
    assert b.finish(claims[0], ready=mode) == "released"
    assert c.acquire(1, mode=mode).pack == "001"


def test_executor_skips_selection_and_quarantines_prepare_error(rig, tmp_path):
    from jarvishep2.runtime.worker import Worker
    from jarvishep2.management.execution import ManagedCalculator
    from jarvishep2.sample import Sample

    cm, (a, b, c) = callers(rig, tmp_path)
    worker = Worker(0, {}, {})
    worker._redis = rig[0]
    worker.management_identity = a.identity
    worker._managed_calculators = {"X": ManagedCalculator(worker, a.pool)}
    module = Mock(config={})
    module.should_run.side_effect = [False, True]
    module.prepare_runtime.side_effect = RuntimeError("partial install")
    worker._calculators = {"X": module}
    worker._run_calculator_step("X", Sample(uuid="a"))
    assert cm.summary("X")["free"] == 1
    with pytest.raises(RuntimeError, match="quarantined"):
        worker._run_calculator_step("X", Sample(uuid="b"))
    assert cm.summary("X")["quarantined"] == 1
    assert worker._management_unresolved


@pytest.mark.parametrize("shared", [False, True])
def test_recovery_after_crash_is_guarded_and_repeatable(rig, tmp_path, shared):
    from jarvishep2.management.recovery import Recovery
    from jarvishep2.management.tasks import TaskManager
    from jarvishep2.management.workers import WorkerManager
    from dataclasses import replace

    cm, (a, b, c) = callers(rig, tmp_path, shared)
    q, m = rig
    first = a.acquire(1, mode="a" if shared else "")
    f = TaskFactory()
    f.redis = q
    worker = SimpleNamespace(
        worker_id=0,
        management_identity=a.identity,
        is_alive=Mock(return_value=True),
        close_startup_report=Mock(),
        _writer_pids=[0, 0],
    )
    f.workers = [worker]
    workers = WorkerManager(f, m, 1, {})
    tasks = TaskManager(q, {}, 1)
    task = dict(uuid="a", u_coords=[0.5])
    q.push_task(task)
    assert q.pull_task_to_inflight("0") == task
    r = Recovery(workers, tasks, cm)
    assert r.isolate(worker) is None
    worker.is_alive.return_value = False
    held = r.isolate(worker)
    (claim,) = held
    assert a.finish(first) == "stale"
    assert not r.retire_empty(worker)
    assert cm.summary("X")["quarantined"] == 1
    if shared:
        assert int(cm.client.hget(cm.pools["X"].key + ":busy", "a")) == 0
    assert q.inflight_tasks("0") == [task]
    parked = workers.park(worker)
    # Discard the coordinator's memory, retain the authoritative Redis state.
    r = Recovery(workers, tasks, cm)
    with pytest.raises(RuntimeError, match="ownership changed"):
        r.finish_parked(worker, parked, {replace(claim, seq=claim.seq + 1)})
    assert cm.summary("X")["quarantined"] == 1
    assert r.finish_parked(worker, parked, held)
    assert q.pull_task_to_inflight("1") == dict(task, _retry_count=1)
    assert b.acquire(1, mode="b" if shared else "").pack == first.pack
    with pytest.raises(RuntimeError, match="ownership changed"):
        r.finish_parked(worker, parked, {claim})
    assert cm.snapshot("X")[first.pack]["instance"] == b.identity.instance
    assert q.get_queue_lengths()["task_queue_length"] == 0


def test_resume_recounts_replayed_inflight_uuid(rig):
    from jarvishep2.queue.redis_queue import SAMPLE_STATS
    from jarvishep2.sampling.runtime_checkpoint import prepare_resume

    q, m = rig
    task = dict(uuid="replay", u_coords=[0.25])
    worker = activate(q, m)
    q.push_task(task)
    assert worker.pull_task_to_inflight("0") == task
    assert q.r.hget(SAMPLE_STATS, "running") == "1"

    # The old controller has retired, but Redis still holds its in-flight UUID.
    q.r.delete(BOARD, PERMIT)
    prepare_resume(q, worker_config={}, persisted_count=3, persisted_failed=1)
    assert q.r.hmget(SAMPLE_STATS, "running", "completed", "failed") == ["0", "2", "1"]
    worker = activate(q, GeneralManager(q.r, "run"))
    q.push_task(task)
    assert worker.pull_task_to_inflight("0") == task
    assert q.r.hget(SAMPLE_STATS, "running") == "1"
    result = dict(uuid="replay", status="Completed", observables={})
    assert worker.commit_inflight_result("0", task, result, None)
    assert q.r.hget(SAMPLE_STATS, "running") == "0"


def test_unclean_restart_preserves_markers_and_tasks(rig, tmp_path):
    from jarvishep2.management.lifetime import DirectoryGuard

    q, m = rig
    cm = pools(rig, tmp_path)
    guard = DirectoryGuard(cm)
    guard.acquire()
    q.push_task(dict(uuid="pending", u_coords=[0.2]))
    with pytest.raises(RuntimeError, match="refusing queue reset"):
        q.reset_run_ephemeral_keys()
    with pytest.raises(RuntimeError, match="refusing queue reset"):
        q.reconcile_resume_ephemeral(completed=10)
    assert q.get_queue_lengths()["task_queue_length"] == 1
    q.r.flushdb()
    with pytest.raises(FileExistsError):
        DirectoryGuard(cm).acquire()
    with pytest.raises(RuntimeError):
        guard.finish()


@pytest.mark.parametrize("fault", ["none", "formal", "writer", "owner", "worker", "permit", "supervisor"])
def test_failed_check_preserves_evidence_and_requires_verified_retirement(rig, tmp_path, fault):
    from jarvishep2.management.delivery import keys
    from jarvishep2.management.lifetime import DirectoryGuard
    from jarvishep2.management.writer_fence import WriterSlots
    from jarvishep2.queue.redis_queue import ARCHIVE_QUEUE

    q, m = rig
    factory = TaskFactory({})
    factory.redis, factory.manager = q, m
    q._general_manager = m
    factory.guard = guard = DirectoryGuard(pools(rig, tmp_path), tmp_path / "writers")
    guard.acquire()
    marker = next(iter(guard._owned))
    factory.drained = True
    factory.archive_manager.token = "writer"
    factory.archive_manager.stopped = fault != "supervisor"
    factory.archive_manager.error = RuntimeError("archive failure")
    m.command(0, "stopping")
    m.command(1, "stopped")
    q.r.rpush(ARCHIVE_QUEUE, "queued")
    pending, _ = keys(m.epoch)
    q.r.rpush(pending, "pending")
    if fault == "writer":
        WriterSlots(guard.fence.root, "worker", 2)[1] = -1
    if fault == "owner":
        q.r.set(CONTROL_LOCK, "successor")
    if fault == "worker":
        q.r.hset(BOARD, "worker/0", "active")
    if fault == "permit":
        q.r.set(PERMIT, "successor")
    try:
        with pytest.raises(RuntimeError):
            factory.finish_management(clean=False, check_archiver_stopped=fault != "formal")
        assert q.r.llen(pending) == 1
        if fault == "none":
            saved = f"{BOARD}:{m.epoch}:failed-check"
            assert factory.closed and not marker.exists() and not q.r.exists(BOARD)
            assert q.r.exists(saved) and q.r.llen(saved + ":queue") == 1
            assert not q.r.exists(ARCHIVE_QUEUE)
        else:
            assert not factory.closed and marker.exists() and q.r.exists(BOARD)
            assert q.r.llen(ARCHIVE_QUEUE) == 1
    finally:
        guard.fence.close()


def test_clean_stop_allows_reinitialization(rig, tmp_path):
    from jarvishep2.management.lifetime import DirectoryGuard

    q, m = rig
    cm = pools(rig, tmp_path)
    guard = DirectoryGuard(cm)
    guard.acquire()
    m.command(0, "stopping")
    m.command(1, "stopped")
    q.r.hset(BOARD, "worker/0", "active")
    with pytest.raises(RuntimeError):
        guard.finish()
    q.r.hdel(BOARD, "worker/0")
    guard.finish()
    q.reset_run_ephemeral_keys()
    assert not q.r.exists(BOARD)
    assert not list(tmp_path.glob("*.jarvis-owner"))


@pytest.mark.parametrize("phase", ["running", "degraded"])
def test_active_sampler_detects_stalled_management_without_redis(
    rig, phase, monkeypatch
):
    from jarvishep2.management.tasks import sampler_boundary

    q, manager = rig
    manager.command(0, "running")
    if phase == "degraded":
        manager.command(1, phase)
    monkeypatch.setattr(q.r, "execute_command", Mock(side_effect=AssertionError))
    sampler_boundary(None, manager)
    manager.progress -= manager.ttl_ms / 1000 + 1
    with pytest.raises(RuntimeError, match="lost progress"):
        sampler_boundary(None, manager)


@pytest.mark.parametrize("kind", ["fixed", "completion"])
def test_dynamic_queue_attributes_do_not_opt_into_management(kind):
    from jarvishep2.sampling.fixed_set_sampler import FixedSetSampler
    from jarvishep2.sampling.completion_sampler import CompletionSampler

    cls = FixedSetSampler if kind == "fixed" else CompletionSampler
    queue = Mock()
    queue.read_proc_board.return_value = {"scan_mode": "paused"}
    sampler = SimpleNamespace(redis=queue, _interrupt_check=None, _control_next_check=0)
    with pytest.raises(RuntimeError, match="scan_mode=paused"):
        cls.check_runtime_control(sampler)
    queue.read_proc_board.assert_called_once_with("core")


@pytest.mark.parametrize("codec", ["json", "msgpack"])
def test_managed_admission_credits_are_frozen_on_claim(rig, codec, request):
    from redis import Redis

    q, m = rig
    if codec == "msgpack":
        client = Redis(unix_socket_path=q.r.connection_pool.connection_kwargs["path"])
        request.addfinalizer(client.close)
        q = RedisQueue({"codec": codec}, client=client)
    worker = activate(q, m, True, codec)
    for uid in ("early", "late"):
        q.push_task(dict(uuid=uid, u_coords=[0.5]))
    first = worker.pull_task_to_inflight("0")
    assert q.set_archive_admission("close")
    time.sleep(0.035)
    assert q.set_archive_admission("open")
    assert q.dispatch_wait_credits(["early", "late"])["early"] == 0
    out = dict(uuid="early", status="Completed", observables={})
    assert worker.commit_inflight_result("0", first, out, dict(uuid="early"))
    assert not worker.commit_inflight_result("0", first, out, dict(uuid="early"))
    assert q.get_queue_lengths()["feedback_queue_length"] == 1
    assert q.get_queue_lengths()["archive_queue_length"] == 1
    assert worker.pull_task_to_inflight("0")["uuid"] == "late"
    frozen = q.dispatch_wait_credits(["late"])["late"]
    assert frozen >= 0.03
    q.set_archive_admission("close")
    time.sleep(0.01)
    assert q.dispatch_wait_credits(["late"])["late"] == frozen


def test_claim_reuses_exact_wire_and_rejects_changed_attempt(rig):
    from jarvishep2.queue.redis_queue import TASK_QUEUE

    q, m = rig
    w = activate(q, m)
    raw = '{"uuid": "external", "u_coords": [0.12]}'
    q.r.rpush(TASK_QUEUE, raw)
    task = w.pull_task_to_inflight("0")
    reply = dict(uuid="external", status="Completed", observables={})
    task["_retry_count"] = 1
    with pytest.raises(ValueError, match="attempt identity"):
        w.commit_inflight_result("0", task, reply, None)
    del task["_retry_count"]
    assert w.commit_inflight_result("0", task, reply, None)
    assert not w.commit_inflight_result("0", task, reply, None)


@pytest.mark.parametrize("outcome", ["space", "revoked", "stopped"])
def test_full_archive_preserves_completed_attempt(rig, monkeypatch, outcome):
    from jarvishep2.queue import archive_budget
    from jarvishep2.runtime.worker import Worker
    from jarvishep2.sample import Sample

    q, m = rig
    w = activate(q, m)
    q.init_archive_budget("run", rows=1)
    q.submit_result(dict(uuid="previous", status="Completed"))
    q.push_task(dict(uuid="slow", sample_index=0, u_coords=[0.5]))
    worker = Worker(0, {}, {"completion_feedback": True})
    worker._redis = w
    worker._claimed_task = w.pull_task_to_inflight("0")
    point = Sample(uuid="slow", sample_index=0, status="Completed", observables={"x": 42})
    clock = Mock()
    clock.monotonic.return_value = 0

    def wait(delay):
        clock.monotonic.return_value += 35
        assert clock.monotonic.return_value <= 105
        if clock.monotonic.return_value < 105:
            return
        assert q.inflight_tasks("0") == [worker._claimed_task]
        assert q.pull_feedback(block=False) is None
        if outcome == "revoked":
            q.r.hset(BOARD, "worker/0", "revoked/session")
        elif outcome == "stopped":
            m.command(m.state.version, "stopping")
        else:
            charges = []
            assert q.pull_result(block=False, charge=charges.append)["uuid"] == "previous"
            archive_budget.release_batch(q.r, "run", 1, charges[0])

    clock.sleep.side_effect = wait
    monkeypatch.setattr(archive_budget, "time", clock)
    if outcome != "space":
        with pytest.raises((RuntimeError, InterruptedError)):
            worker._stage_and_submit(point)
        assert not worker._inflight_acked and q.inflight_tasks("0") == [worker._claimed_task]
        assert q.pull_feedback(block=False) is None
        return
    worker._stage_and_submit(point)
    assert worker._inflight_acked and not q.inflight_tasks("0")
    result = q.pull_result(block=False)
    assert result["status"] == "Completed" and result["observables"]["x"] == 42
    assert q.pull_feedback(block=False)["terminal_status"] == "Completed"
    assert q.pull_result(block=False) is None and q.pull_feedback(block=False) is None


def test_full_archive_defers_exhausted_attempt_without_releasing_next_owner(rig, tmp_path, monkeypatch):
    from jarvishep2.logging import setup_jarvis_logging, shutdown_jarvis_logging
    from jarvishep2.management.recovery import Recovery
    from jarvishep2.management.tasks import TaskManager
    from jarvishep2.management.workers import WorkerManager
    from jarvishep2.queue import archive_budget

    q, m = rig
    setup_jarvis_logging(scan_logs_dir=str(tmp_path), role="core", console=False)
    cm, (a, b, _) = callers(rig, tmp_path)
    q.init_archive_budget("run", rows=1)
    q.submit_result(dict(uuid="previous", status="Completed"))
    task = dict(uuid="exhausted", u_coords=[.5], _retry_count=3)
    q.push_task(task)
    assert q.pull_task_to_inflight("0") == task
    first = a.acquire(1)
    worker = SimpleNamespace(worker_id=0, management_identity=a.identity, is_alive=lambda: False,
                             close_startup_report=Mock(), _writer_pids=[0, 0])
    factory = TaskFactory()
    factory.redis, factory.workers = q, [worker]
    factory.guard = SimpleNamespace(fence=None)
    staff = WorkerManager(factory, m, 1, {})
    tasks = TaskManager(q, {"publish_feedback": True}, 3)
    factory.recovery = Recovery(staff, tasks, cm)
    held = factory.recovery.isolate(worker)
    parked = staff.park(worker)
    factory._parked[a.identity] = worker, parked, held
    clock = Mock(wraps=time)
    clock.sleep.side_effect = AssertionError("manager waited for archive space")
    monkeypatch.setattr(archive_budget, "time", clock)
    factory._recover_parked()
    m.tick()
    assert q.inflight_tasks(parked.worker_id) == [task]
    assert q.pull_feedback(block=False) is None
    second = b.acquire(1, timeout=0)
    assert second.pack == first.pack
    factory._recover_parked()
    assert a.identity in factory._parked

    charges = []
    assert q.pull_result(block=False, charge=charges.append)["uuid"] == "previous"
    archive_budget.release_batch(q.r, "run", 1, charges[0])
    factory._recover_parked()
    factory._recover_parked()
    assert not factory._parked and not q.inflight_tasks(parked.worker_id)
    assert q.pull_result(block=False)["status"] == "Failed"
    assert q.pull_feedback(block=False)["uuid"] == "exhausted"
    assert q.pull_result(block=False) is None and q.pull_feedback(block=False) is None
    assert cm.snapshot("X")[first.pack]["instance"] == b.identity.instance
    assert b.finish(second) == "released"
    shutdown_jarvis_logging()
    log = (tmp_path / "factory.log").read_text()
    assert "·•· Jarvis-HEP.Factory.TaskManager" in log
    assert log.count("terminal submission deferred") == 1
    assert log.count("Sample retries exhausted -> uuid=exhausted") == 1
    assert log.count("recovered after writer exit") == 1


def test_exhausted_unregistered_attempt_commits_original_wire(rig):
    from jarvishep2.management.tasks import TaskManager
    from jarvishep2.queue.redis_queue import TASK_QUEUE

    q, m = rig
    w = activate(q, m, True)
    q.r.rpush(TASK_QUEUE, '{"uuid": "early-wire", "u_coords": [0.11]}')
    assert w.pull_task_to_inflight("0")["uuid"] == "early-wire"
    q.r.hset(BOARD, "worker/0", "revoked/session")
    tm = TaskManager(q, {}, 0)
    assert tm.recover(w.identity, writers_stopped=True)
    assert tm.recover(w.identity, writers_stopped=True)
    assert q.get_queue_lengths()["archive_queue_length"] == 1
    assert q.pull_result(timeout=1)["status"] == "Failed"


def test_restriction_reordering_and_drain(rig):
    q, m = rig
    assert m.restrict("archive", True, revision=3)
    assert m.command(m.state.version, "running").mode == "paused"
    m.command(m.state.version, "pause", "user")
    assert m.restrict("archive", False, revision=4)
    assert not m.restrict("archive", True, revision=3)
    assert m.state.reasons == {"user"}
    m.command(m.state.version, "resume", "user")
    m.command(m.state.version, "draining")
    m.restrict("archive", True, revision=5)
    assert q.r.hget(BOARD, "mode") == "paused"
    m.restrict("archive", False, revision=6)
    assert m.state.mode == "draining"
    m.command(m.state.version, "stopping")
    assert not m.restrict("archive", True, revision=7)
    assert q.r.hget(BOARD, "mode") == "stopping"


def test_loop_failure_revokes_only_own_permit_and_allows_delivery(rig):
    q, m = rig
    w = activate(q, m)
    task = dict(uuid="x", u_coords=[0.1])
    q.push_task(task)
    assert w.pull_task_to_inflight("0") == task
    m.fail(RuntimeError("archive writer lost"))
    m.fail(RuntimeError("late report"))
    assert not q.r.exists(PERMIT)
    assert q.r.hget(BOARD, "failure") == "archive writer lost"
    assert w.commit_inflight_result("0", task, dict(uuid="x", status="Completed"), None)
    q.push_task(dict(task, uuid="y"))
    assert w.pull_task_to_inflight("0") is None
    with pytest.raises(RuntimeError, match="archive writer lost"):
        m.check_progress()
    with pytest.raises(RuntimeError, match="management stopped"):
        m.command(m.state.version, "pause", "user")


def test_stale_controller_failure_cannot_revoke_successor(rig):
    q, m = rig
    m.tick()
    q.r.set(PERMIT, "next")
    m.fail(RuntimeError("late"))
    assert q.r.get(PERMIT) == "next"


def test_outer_supervision_does_not_renew_stalled_manager(rig):
    from jarvishep2.runtime._runtime_supervisor import _RuntimeSupervisor
    from jarvishep2.runtime.factory import TaskFactory

    q, m = rig
    activate(q, m)
    f = TaskFactory()
    f.manager = m
    f.ready = True
    m.progress -= m.ttl_ms / 1000 + 1
    core = SimpleNamespace(
        redis=q,
        factory=f,
        _shutdown_done=False,
        _interrupt_requested=False,
        _logger=Mock(),
    )
    sup = _RuntimeSupervisor(core)
    stop = Mock()
    stop.wait.side_effect = [False, True]
    before = q.r.pttl(PERMIT)
    sup._control_lease_loop(stop, "run")
    assert core._interrupt_requested and m._stop.is_set()
    assert q.r.pttl(PERMIT) <= before


def test_worker_storm_limit_does_not_clear_user_pause(rig, monkeypatch):
    from jarvishep2.management.workers import WorkerManager

    q, m = rig
    f = TaskFactory()
    f.redis = q
    f._workers_total = 1
    f._death_rate_abs_min = 2
    f._pause_grace_sec = 0
    staff = WorkerManager(f, m, 1, {})
    m.tick()
    m.command(0, "running")
    f._death_times.extend([time.monotonic()] * 2)
    staff.replenish()
    assert m.state.reasons == {"worker-crashes"}
    m.command(m.state.version, "pause", "user")
    f._death_times.clear()
    staff.replenish()
    assert m.state.reasons == {"user"}
    m.command(m.state.version, "resume", "user")
    monkeypatch.setattr(f, "_launch_worker", Mock())
    q.r.delete(PERMIT)
    staff.replenish()
    assert not f.workers and not q.r.hexists(BOARD, "worker/0")
    f._scan_mode = "stopping"
    q.r.set(PERMIT, m.epoch)
    staff.replenish()
    f._launch_worker.assert_not_called()


def test_worker_activation_requires_live_permit_and_generation(rig, monkeypatch):
    from jarvishep2.management.workers import WorkerManager

    q, m = rig
    f = TaskFactory()
    f.redis = q
    staff = WorkerManager(f, m, 1, {})
    monkeypatch.setattr(f, "_launch_worker", Mock())
    w = staff.hire(0)
    w.is_alive = Mock(return_value=True)
    w.startup_status = Mock(return_value={"ready": True})
    m.command(0, "running")
    assert not staff.activate(w)
    m.tick()
    assert staff.activate(w)
    f._consecutive_failures[0] = 3
    w._spawned_at = time.time() - 1000
    staff.healthy(w)
    assert not f._consecutive_failures[0]
    assert staff.revoke(w.management_identity)
    f._consecutive_failures[0] = 2
    staff.healthy(w)
    assert f._consecutive_failures[0] == 2


@pytest.mark.parametrize("failure", ["stale", "interrupted", "alias"])
def test_reserve_before_install(server, tmp_path, monkeypatch, failure):
    from jarvishep2.runtime.factory import TaskFactory
    from jarvishep2.runtime import _runtime_supervisor as runtime

    server.flushdb()
    q = RedisQueue(client=server)
    assert q.claim_control_lock("run")
    factory = TaskFactory({})
    core = Mock(
        factory=factory, redis=q, config={}, runtime={}, _control_lock_owner="run"
    )
    core._resolve_database_dir.return_value = str(tmp_path / "DATABASE")
    root = tmp_path / "runtime"
    root.mkdir()
    marker = root / ".001.jarvis-owner"
    control = root / "jarvis_install.json"
    control.write_text('{"reinstall_epoch":7}')
    mod = dict(
        name="X",
        path=str(root / "@PackID"),
        clone_shadow=True,
        source=str(tmp_path / "src"),
        make_parallel=1,
        reinstall=True,
        execution={"commands": ["true"]},
    )
    config = dict(calculator_modules=[mod], command_parser={})
    error = FileExistsError
    if failure == "stale":
        marker.write_text("previous")
    elif failure == "interrupted":

        def interrupt(*args, **kwargs):
            assert marker.exists()
            raise OSError("interrupted")

        monkeypatch.setattr(runtime, "prepare_install_controls", interrupt)
        error = OSError
    else:
        link = tmp_path / "alias"
        link.symlink_to(root, target_is_directory=True)
        config["calculator_modules"].append(
            dict(mod, name="Y", path=str(link / "@PackID"))
        )
        error = ValueError
    with pytest.raises(error):
        runtime._RuntimeSupervisor(core).init_factory(config)
    assert not server.exists(BOARD)
    assert control.read_text() == '{"reinstall_epoch":7}'
    if failure == "stale":
        assert marker.read_text() == "previous"
        assert not (root / ".jarvis_install.json.jarvis-owner").exists()
    if failure == "interrupted":
        assert not marker.exists()
        assert not (root / ".jarvis_install.json.jarvis-owner").exists()
        assert q.get_control_lock_owner() == "run"
        factory.reserve_calculators(dict(config, control_lock_owner="run"))
        assert marker.exists()
        factory.cancel_reservation()
        assert not marker.exists()


@pytest.mark.parametrize("shared", [False, True])
@pytest.mark.parametrize("command, error", [
    ("exit 42", "rc=42"), ("kill -TERM $$", "rc=-15"),
    ("exec sleep 30", "timeout=True"),
])
def test_rejected_point_releases_only_after_confirmed_exit(rig, tmp_path, shared, command, error):
    from jarvishep2.calculators.calculator import CalculatorModule, CalculatorPointError
    from jarvishep2.async_subprocess import AsyncSubprocessScheduler, SubprocessRuntimeConfig
    from jarvishep2.management.execution import ManagedCalculator
    from jarvishep2.runtime.worker import Worker
    from jarvishep2.sample import Sample

    cm, (a, b, _) = callers(rig, tmp_path, shared)
    worker = Worker(0, {}, {})
    worker._redis = rig[0]
    worker.management_identity = a.identity
    worker._managed_calculators = {"X": ManagedCalculator(worker, a.pool)}
    worker._scheduler = AsyncSubprocessScheduler(SubprocessRuntimeConfig(max_concurrency=1))
    config = dict(name="X", path=str(tmp_path), execution={"commands": [command]})
    if "sleep" in command:
        config["timeout"] = 0.2
    if shared:
        config.update(_shared_mode_pack=True, _mode_parent="X", _mode_name="a")
    module = CalculatorModule("X", config)
    worker._calculators = {"X": module}
    try:
        with pytest.raises(CalculatorPointError, match=error):
            worker._run_calculator_step("X", Sample(uuid="bad-point"))
        assert cm.summary("X")["free"] == 1
        assert not getattr(worker, "_management_unresolved", False)
        claim = b.acquire(1, mode="a" if shared else "")
        assert claim.pack == "001"
        assert b.finish(claim) == "released"
    finally:
        worker._scheduler.shutdown()


def test_expired_execution_budget_starts_no_command(tmp_path):
    from jarvishep2.calculators.calculator import CalculatorModule, CalculatorPointError

    module = CalculatorModule("X", dict(path=str(tmp_path), timeout=1, execution={"commands": ["true"]}))
    with pytest.raises(CalculatorPointError, match="timed out"):
        module.execute_commands(deadline=time.monotonic() - 1)


@pytest.mark.parametrize("crash", ["before_ack", "after_ack", "exhausted"])
def test_bucket_survives_worker_exit(rig, tmp_path, crash):
    from jarvishep2.management.tasks import TaskManager
    from jarvishep2.queue.redis_queue import BUCKET_META, BUCKET_STATE

    q, m = rig
    w = activate(q, m, gate=True)
    q.init_sample_buckets(sample_root=str(tmp_path), limit=1)
    q.push_task(dict(uuid="point", u_coords=[0.25]))
    task = w.pull_task_to_inflight("0")
    first = w.allocate_sample_bucket()
    bid = first["bucket_id"]
    out = dict(uuid="point", bucket_id=bid, status="Completed", observables={})
    if crash == "after_ack":
        assert w.commit_inflight_result("0", task, out, None)
    q.r.hset(BOARD, "worker/0", "revoked/session")
    with pytest.raises(RuntimeError):
        w.allocate_sample_bucket()
    tm = TaskManager(q, {}, int(crash != "exhausted"))
    assert tm.recover(w.identity, writers_stopped=True)
    if crash == "before_ack":
        q.r.hset(BOARD, "worker/0", "session")
        task = w.pull_task_to_inflight("0")
        assert w.allocate_sample_bucket()["bucket_id"] == bid
        assert w.commit_inflight_result("0", task, out, None)
        assert not w.commit_inflight_result("0", task, out, None)
    assert q.pull_result(timeout=1)["bucket_id"] == bid
    assert not q.r.hexists(BUCKET_META, "pending/point")
    q.note_sample_archived(bid)
    fields = ("assigned", "active", "completed", "archived")
    assert q.r.hmget(BUCKET_STATE.format(id=bid), fields) == ["1", "0", "1", "1"]


@pytest.mark.parametrize("stop", ["none", "interrupt", "sibling_failed"])
def test_resource_wait_keeps_worker_and_feedback_alive(rig, tmp_path, stop):
    from concurrent.futures import ThreadPoolExecutor
    from jarvishep2.management.execution import ManagedCalculator
    from jarvishep2.runtime.dispatch_wait import DispatchWait
    from jarvishep2.runtime.worker import Worker
    from jarvishep2.sample import Sample

    q, _ = rig
    cm, (a, b, _) = callers(rig, tmp_path)
    lock = b.acquire(1)
    worker = Worker(0, {}, {"calc_acquire_timeout": 0})
    worker._redis = q
    worker.management_identity = a.identity
    worker._managed_calculators = {"X": ManagedCalculator(worker, a.pool)}
    module = Mock(config={})
    module.execute.return_value = {}
    worker._calculators = {"X": module}
    with ThreadPoolExecutor(1) as pool:
        run = pool.submit(worker._run_calculator_step, "X", Sample(uuid="pending"))
        try:
            until = time.monotonic() + 2
            while not worker._calculator_waits and time.monotonic() < until:
                time.sleep(.005)
            assert "X" in worker._calculator_waits
            wait = DispatchWait(q, .05, ["pending"])
            time.sleep(.08)
            assert wait.remaining(["pending"]) > 0
            assert wait.remaining(["pending", "other"]) < 0
            assert not run.done()
            if stop == "interrupt":
                import signal
                worker._handle_signal(signal.SIGINT, None)
                assert not worker._is_running
                assert cm.snapshot("X")[lock.pack]["instance"] == b.identity.instance
            if stop == "sibling_failed":
                # The layer joins its siblings before the Worker can exit.
                worker._management_unresolved = True
                with pytest.raises(InterruptedError, match="Worker stopping"):
                    run.result(timeout=2)
                assert worker._is_running and not worker._calculator_waits
                module.prepare_runtime.assert_not_called()
                assert cm.snapshot("X")[lock.pack]["instance"] == b.identity.instance
                return
        finally:
            assert b.finish(lock) == "released"
        run.result(timeout=2)
    assert worker._is_running == (stop != "interrupt") and not worker._calculator_waits
    module.execute.assert_called_once()
    assert not getattr(worker, "_management_unresolved", False)
    assert cm.summary("X")["free"] == 1
    time.sleep(.08)
    assert wait.remaining(["pending"]) < 0


def test_queued_feedback_wins_when_calculator_wait_credit_is_removed(rig, tmp_path):
    from jarvishep2.management.tasks import ManagedQueue
    from jarvishep2.sampling.adaptive_bridson import AdaptiveBridsonSampler
    from jarvishep2.runtime.dispatch_wait import DispatchWait

    q, _ = rig
    cm, (a, b, owner) = callers(rig, tmp_path)
    pack = owner.acquire(1)
    tasks = {}
    for uid, caller in (("a", a), ("b", b)):
        client = ManagedQueue(q.config, caller.identity, client=q.r)
        q.push_task(dict(uuid=uid, u_coords=[.5]))
        wid = str(caller.identity.worker_id)
        tasks[uid] = client, wid, client.pull_task_to_inflight(wid)
        assert caller.change("claim", 1, uuid=uid) == "waiting"

    def finish(caller, uid):
        client, wid, task = tasks[uid]
        assert caller.finish(caller.acquire(1, uuid=uid)) == "released"
        assert client.commit_inflight_result(
            wid, task, dict(uuid=uid, status="Completed"), dict(uuid=uid, logL=0.0)
        )

    sampler = AdaptiveBridsonSampler()
    sampler.set_redis(q)
    sampler._pending_uuids = set(tasks)
    assert owner.finish(pack) == "released"
    finish(a, "a")
    def after_feedback(record):
        if record["uuid"] == "a":
            finish(b, "b")
            assert not q.r.hexists(BOARD, "calc_wait/b")

    sampler._on_feedback_record = after_feedback
    from unittest.mock import patch
    with patch.object(DispatchWait, "remaining", side_effect=[1.0, -0.1]):
        assert [r["uuid"] for r in sampler.wait_for_generation(timeout=1)] == ["a", "b"]
    assert cm.summary("X")["free"] == 1
    assert q.get_queue_lengths()["archive_queue_length"] == 2


def test_unknown_spawn_never_clears_quarantine():
    from jarvishep2.management.recovery import Recovery

    worker = SimpleNamespace(is_alive=lambda: False, _writer_pids=[0, -1])
    with pytest.raises(RuntimeError, match="writer unknown"):
        Recovery.writers_stopped(worker)


def test_shutdown_before_start_drops_only_own_reservation(server, tmp_path):
    server.flushdb()
    factory = TaskFactory({})
    factory.redis = RedisQueue(client=server)
    config = dict(calculator_modules=[dict(name="X", path=str(tmp_path / "001"))])
    factory.reserve_calculators(config)
    marker = tmp_path / ".001.jarvis-owner"
    assert marker.exists()
    factory.shutdown()
    assert not marker.exists()
    assert not server.exists(CONTROL_LOCK)


@pytest.mark.parametrize("change", ["owner", "marker", "board"])
def test_unpublished_reservation_requires_intact_ownership(server, tmp_path, change):
    server.flushdb()
    factory = TaskFactory({})
    factory.redis = RedisQueue(client=server)
    config = dict(calculator_modules=[dict(name="X", path=str(tmp_path / "001"))])
    factory.reserve_calculators(config)
    marker = tmp_path / ".001.jarvis-owner"
    if change == "owner":
        server.set(CONTROL_LOCK, "other")
    elif change == "marker":
        marker.write_text("other")
    else:
        server.hset(BOARD, "epoch", "other")
    expected = marker.read_bytes()
    with pytest.raises(RuntimeError):
        factory.cancel_reservation()
    assert marker.read_bytes() == expected


@pytest.mark.parametrize("failure", ["cwd", "executable", "unknown", "pipes", "late_fd", "late_path"])
def test_calculator_spawn_failure_tracks_only_uncertain_writers(tmp_path, monkeypatch, failure):
    import asyncio
    from jarvishep2.async_subprocess import (
        AsyncSubprocessScheduler, SubprocessJob, SubprocessExecutionError,
    )
    from jarvishep2.management.jobs import Invocation

    slots = [0, 0]
    scheduler = AsyncSubprocessScheduler(writer_pids=slots)
    inv = Invocation(scheduler)
    missing = str(tmp_path / "missing")
    job = SubprocessJob(cmd=missing if failure == "executable" else "true",
                        cwd=missing if failure == "cwd" else None,
                        shell=failure != "executable", invocation=inv)
    import errno
    import os
    uncertain_result = failure in {"unknown", "late_fd", "late_path"}
    if failure == "pipes":
        def exhausted():
            raise OSError(errno.EMFILE, "test pipe exhaustion")
        monkeypatch.setattr(os, "pipe", exhausted)
    elif uncertain_result:
        async def uncertain(*args, **kwargs):
            if failure == "late_fd":
                raise OSError(errno.EMFILE, "transport failed")
            if failure == "late_path":
                raise FileNotFoundError(errno.ENOENT, "transport failed", "/bin/sh")
            raise OSError("transport failed")
        monkeypatch.setattr(asyncio, "create_subprocess_shell", uncertain)
    with pytest.raises(SubprocessExecutionError):
        asyncio.run(scheduler._run_job(job))
    assert slots == [0, -1 if uncertain_result else 0]
    assert inv.close() == (not uncertain_result)


@pytest.mark.parametrize("failure", ["log", "slot", "command"])
def test_pre_spawn_setup_clears_only_its_own_invocation(tmp_path, monkeypatch, failure):
    import asyncio
    from jarvishep2.async_subprocess import (
        AsyncSubprocessScheduler, SubprocessJob, SubprocessExecutionError,
    )
    from jarvishep2.management.jobs import Invocation

    slots = [0, 123 if failure == "slot" else 0]
    original = slots.copy()
    scheduler = AsyncSubprocessScheduler(writer_pids=slots)
    invocation = Invocation(scheduler)
    invocation.begin("other")
    job = SubprocessJob(cmd=[] if failure == "command" else ["true"], shell=False,
                        task_id="test", invocation=invocation, log_policy="file",
                        log_dir=str(tmp_path))
    if failure == "log":
        (tmp_path / "stderr.log").mkdir()
    monkeypatch.setattr(asyncio, "create_subprocess_exec", lambda *a, **k: pytest.fail("spawned"))
    with pytest.raises(IsADirectoryError if failure == "log" else SubprocessExecutionError):
        asyncio.run(scheduler._run_job(job))
    assert slots == original
    assert not invocation.close()
    invocation.not_started("other")
    assert invocation.close()


def test_independent_pack_deadlines_and_file_operation_barrier(rig, tmp_path, monkeypatch):
    from jarvishep2.management.calculators import CalculatorManager
    from jarvishep2.management.claims import Claims
    from jarvishep2.management.recovery import Recovery
    from jarvishep2.management.tasks import TaskManager
    from jarvishep2.management.workers import Identity, WorkerManager
    from jarvishep2.management.writer_fence import WriterSlots

    q, m = rig
    mods = [dict(name=name, path=str(tmp_path / name)) for name in ("A", "B")]
    cm = CalculatorManager(q, m, dict(calculator_modules=mods))
    cm.register()
    m.command(0, "running")
    m.tick()
    ident = Identity(m.epoch, 0, "dead")
    q.r.hset(BOARD, "worker/0", ident.instance)
    for pool in cm.pools.values():
        Claims(q.r, pool, ident).acquire(1)
    factory = TaskFactory()
    factory.redis, factory.manager = q, m
    slots = WriterSlots(None, ident.instance, 3)
    slots[0], slots[1], slots[2] = 100, 101, 102
    slots.births[1], slots.births[2] = 1, 2
    worker = SimpleNamespace(worker_id=0, management_identity=ident, management_pools=cm.pools,
                             _writer_pids=slots, is_alive=lambda: False, close_startup_report=Mock())
    factory.workers = [worker]
    staff = WorkerManager(factory, m, 1, {})
    recovery = Recovery(staff, TaskManager(q, {}, 1), cm)
    held = recovery.isolate(worker)
    parked = staff.park(worker)
    cm.recovery_timeout = lambda name, pack: 60 if name == "A" else 990
    start = time.monotonic()
    groups = worker._orphan_groups = recovery.plan_orphans(worker, held, start)
    assert {c.pool: g.deadline - start for c, g in groups.items()} == {"A": 60, "B": 990}
    running = {100, 102}

    def probe(pid, sig):
        assert sig == 0
        if pid not in running:
            raise ProcessLookupError

    monkeypatch.setattr("os.kill", probe)
    monkeypatch.setattr("os.killpg", probe)
    assert not recovery.finish_parked(worker, parked, held)
    assert len(held) == 2  # FileOperation still active
    assert list(slots) == [100, 0, 102] and list(slots.births) == [0, 0, 2]
    running.remove(100)
    assert not recovery.finish_parked(worker, parked, held)
    assert slots[0] == 0
    assert cm.summary("A")["free"] == cm.summary("B")["quarantined"] == 1
    assert {slot.pool for slot in held} == {"B"}
    running.remove(102)
    running.update({100, 101})  # Reused FileOperation PID and A's old group ID.
    assert recovery.finish_parked(worker, parked, held)
    assert cm.summary("B")["free"] == 1


@pytest.mark.parametrize("fault", ["natural", "term", "kill", "owner", "pid_reused"])
def test_dead_worker_pack_timeout_preserves_exclusion(rig, tmp_path, fault):
    import signal
    import subprocess
    import sys
    import psutil
    from jarvishep2.management.recovery import Recovery, UnknownWriter
    from jarvishep2.management.tasks import TaskManager
    from jarvishep2.management.workers import WorkerManager
    from jarvishep2.management.writer_fence import WriterSlots

    q, m = rig
    cm, (caller, other, _) = callers(rig, tmp_path)
    factory = TaskFactory()
    factory.redis, factory.manager, factory.calculators = q, m, cm
    factory.guard = SimpleNamespace(fence=None)
    slots = WriterSlots(None, "worker", 2)
    worker = SimpleNamespace(worker_id=0, management_identity=caller.identity,
                             management_pools=cm.pools, _writer_pids=slots,
                             is_alive=Mock(return_value=False), close_startup_report=Mock())
    factory.workers = [worker]
    factory.staff = WorkerManager(factory, m, 1, {})
    factory.recovery = Recovery(factory.staff, TaskManager(q, {}, 1), cm)
    task = dict(uuid="orphan", u_coords=[0.2])
    q.push_task(task)
    assert q.pull_task_to_inflight("0") == task
    claim = caller.acquire(1)
    script = ("import signal,sys; "
              + ("signal.signal(signal.SIGTERM, signal.SIG_IGN); " if fault == "kill" else "")
              + "print('ready', flush=True); sys.stdin.read()")
    with subprocess.Popen([sys.executable, "-c", script], start_new_session=True,
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE) as child:
        try:
            assert child.stdout.readline() == b"ready\n"
            slots.births[1] = psutil.Process(child.pid).create_time()
            slots[1] = child.pid
            detected = time.monotonic()
            assert factory._recover_worker(worker) is None
            factory._inspections[caller.identity][1].result(timeout=2)
            assert factory._recover_worker(worker)
            _, parked, held = factory._parked[caller.identity]
            group, = worker._orphan_groups.values()
            assert detected + 60 <= group.deadline <= time.monotonic() + 60
            factory._recover_parked()
            assert not group.sent and child.poll() is None
            assert cm.snapshot("X")[claim.pack]["state"] == "quarantined"
            assert q.inflight_tasks(parked.worker_id) == [task]
            if fault == "natural":
                child.stdin.close()
                assert child.wait(timeout=3) == 0
            else:
                group.deadline = time.monotonic() - 1
                worker.is_alive.return_value = True
                assert not factory.recovery.finish_parked(worker, parked, held)
                worker.is_alive.return_value = False
                assert not group.sent
                if fault == "owner":
                    q.r.set(CONTROL_LOCK, "new-controller")
                    with pytest.raises(RuntimeError, match="ownership changed"):
                        factory._recover_parked()
                elif fault == "pid_reused":
                    group.birth -= 1
                    with pytest.raises(UnknownWriter):
                        factory.recovery.finish_parked(worker, parked, held)
                if fault in ("owner", "pid_reused"):
                    assert child.poll() is None and not group.sent
                    assert cm.snapshot("X")[claim.pack]["state"] == "quarantined"
                    return
                factory._recover_parked()
                assert group.sent == signal.SIGTERM
                assert cm.snapshot("X")[claim.pack]["state"] == "quarantined"
                if fault == "kill":
                    assert child.poll() is None
                    factory._recover_parked()
                    assert group.sent == signal.SIGTERM
                    group.deadline = time.monotonic() - 1
                    factory._recover_parked()
                    assert group.sent == signal.SIGKILL
                assert child.wait(timeout=3) == -group.sent
            factory._recover_parked()
            assert not factory._parked and not q.inflight_tasks(parked.worker_id)
            assert q.pull_task_to_inflight("1") == dict(task, _retry_count=1)
            new = other.acquire(1)
            assert new.pack == claim.pack and new.rebuild
            assert caller.finish(claim) == "stale"
        finally:
            if child.poll() is None:
                child.kill()
            child.wait(timeout=3)


def test_unknown_writer_with_task_stops_even_with_spare_pack(rig, tmp_path):
    from jarvishep2.management.recovery import Recovery
    from jarvishep2.management.tasks import TaskManager
    from jarvishep2.management.workers import WorkerManager

    q, manager = rig
    cm, (caller, _, _) = callers(rig, tmp_path, n=2)
    factory = TaskFactory()
    factory.redis, factory.manager, factory.calculators = q, manager, cm
    worker = SimpleNamespace(worker_id=0, management_identity=caller.identity,
                             is_alive=lambda: False, _writer_pids=[0, -1],
                             close_startup_report=Mock())
    factory.workers = [worker]
    factory.staff = WorkerManager(factory, manager, 2, {})
    factory.recovery = Recovery(factory.staff, TaskManager(q, {}, 1), cm)
    task = dict(uuid="test-pending", u_coords=[0.2])
    q.push_task(task)
    assert q.pull_task_to_inflight("0") == task
    claim = caller.acquire(1)
    held = factory.recovery.isolate(worker)
    parked = factory.staff.park(worker)
    factory._parked[caller.identity] = (worker, parked, held)

    manager.start(factory._recover_parked, interval=0.01)
    try:
        manager._thread.join(2)
        with pytest.raises(RuntimeError, match="unknown writer.*test-pending.*PackID"):
            manager.check_progress()
        assert not q.r.exists(PERMIT)
        assert q.inflight_tasks(parked.worker_id) == [task]
        assert q.get_queue_lengths()["task_queue_length"] == 0
        slots = cm.snapshot("X")
        assert slots[claim.pack]["state"] == "quarantined"
        assert sum(slot["state"] == "free" for slot in slots.values()) == 1
    finally:
        manager.stop()


def test_unknown_writer_does_not_block_unrelated_retirement():
    from unittest.mock import Mock
    from jarvishep2.management.recovery import UnknownWriter

    factory = TaskFactory({})
    factory.redis = Mock(inflight_tasks=Mock(return_value=[]))
    a, b = Mock(), Mock()
    factory._parked = {a: (Mock(), Mock(), set()), b: (Mock(), Mock(), set())}
    factory.guard = SimpleNamespace(fence=None)
    factory.recovery = Mock()
    factory.recovery.finish_parked.side_effect = [UnknownWriter(), True]
    factory._recover_parked()
    factory._recover_parked()
    assert list(factory._parked) == [a]
    assert factory.recovery.finish_parked.call_count == 2


def test_only_permanent_loss_of_whole_pool_stops_manager():
    from unittest.mock import Mock
    from jarvishep2.management.recovery import UnknownWriter

    factory = TaskFactory({})
    factory.redis = Mock(inflight_tasks=Mock(return_value=[]))
    factory.calculators = SimpleNamespace(pools={
        "X": SimpleNamespace(paths={"001": "p1", "002": "p2"}),
        "Y": SimpleNamespace(paths={"001": "p3"})})
    factory.recovery = Mock()
    factory.guard = SimpleNamespace(fence=None)
    a, b, c = Mock(), Mock(), Mock()
    factory._parked = {
        a: (Mock(), Mock(), {Mock(pool="X", pack="001")}),
        b: (Mock(), Mock(), {Mock(pool="X", pack="002")}),
        c: (Mock(), Mock(), {Mock(pool="Y", pack="001")}),
    }
    factory.recovery.finish_parked.side_effect = [UnknownWriter(), False, True, False, UnknownWriter()]
    factory._recover_parked()
    assert set(factory._parked) == {a, b}
    factory._recover_parked()
    assert factory._unknown_writers == {a}
    with pytest.raises(RuntimeError, match="X has no recoverable PackID"):
        factory._recover_parked()
    assert factory._unknown_writers == {a, b}
    assert set(factory._parked) == {a, b}
    for worker, _, _ in factory._parked.values():
        worker._writer_pids.retire.assert_not_called()


@pytest.mark.parametrize("gate", [True, False])
@pytest.mark.parametrize("codec", ["json", "msgpack"])
def test_batch_partial_commit_recovery_and_timing(rig, gate, codec, request):
    from redis import Redis

    from jarvishep2.management.tasks import TaskManager

    q, m = rig
    if codec == "msgpack":
        client = Redis(unix_socket_path=q.r.connection_pool.connection_kwargs["path"])
        request.addfinalizer(client.close)
        q = RedisQueue({"codec": codec}, client=client)
    w = activate(q, m, gate, codec)
    tasks = [dict(uuid=f"p{i}", u_coords=[0.1]) for i in range(4)]
    q.push_many_tasks(tasks)
    first = w.pull_task_to_inflight("0")
    m.command(1, "pause", "user")
    assert len(w.batch_attempts(first, 3)) == 1
    m.command(2, "resume", "user")
    attempts = w.batch_attempts(first, 3)
    assert [a[0] for a in attempts] == tasks[:3]
    assert q.fetch_run_timings()["peak_active_workers"] == 1
    assert q.fetch_sample_stats()["running"] == 3
    assert w.commit_inflight_result("0", first, first, None, timing=(500000, 300000, 300000))
    assert not w.commit_inflight_result("0", first, first, None, timing=(500000, 300000, 300000))
    assert q.fetch_run_timings()["total_point_eval_sec"] == .5
    q.r.hset(BOARD, "worker/0", "revoked/session")
    assert TaskManager(q, {}, 1).recover(w.identity, writers_stopped=True)
    q.r.hset(BOARD, "worker/0", "session")
    assert q.fetch_sample_stats()["running"] == 0
    for task in tasks[1:]:
        new = w.pull_task_to_inflight("0")
        assert new["uuid"] == task["uuid"]
        assert new.get("_retry_count", 0) == int(task["uuid"] != "p3")
        assert w.commit_inflight_result("0", new, new, None, timing=(100000, 0, 0))
    metrics = q.fetch_run_timings()
    assert metrics["external_tool_time_sec"] == .3
    assert metrics["avg_point_eval_sec"] == .2
    assert metrics["median_point_eval_sec"] == pytest.approx(.1, rel=.01)
    assert metrics["peak_active_workers"] == 1
