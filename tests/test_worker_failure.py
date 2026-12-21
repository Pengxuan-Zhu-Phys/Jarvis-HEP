#!/usr/bin/env python3
"""WP-D6.1 Worker failure recovery tests."""

from __future__ import annotations

import pytest

pytestmark = pytest.mark.slow

import os
import signal
import tempfile
import time
import unittest
from types import SimpleNamespace
from typing import Any
from unittest import mock


from jarvishep2.factory import TaskFactory
from jarvishep2.redis_queue import (
    INFLIGHT,
    RedisQueue,
    calc_status_busy_field,
    make_fakeredis_queue,
)

from test_layer_concurrency import _slow_calc_module
from test_worker_calculator import _start_tcp_fakeredis, _worker_config
from test_worker_mvp import (
    BENCHMARK_OPERA_MODULE,
    LIKELIHOOD_EXPRESSIONS,
    SAMPLING_VARIABLES,
)


def _opera_worker_config(tmpdir: str, *, delay_sec: float = 0.0) -> dict[str, Any]:
    config = {
        "sample_config": {
            "task_result_dir": tmpdir,
            "sample_dirs": os.path.join(tmpdir, "SAMPLE"),
            "sample_artifacts": "auto",
            "workflow_has_calculator": False,
            "workflow_references_sdir": False,
        },
        "mapper": {
            "type": "flat",
            "variables": SAMPLING_VARIABLES,
        },
        "opera_modules": [BENCHMARK_OPERA_MODULE],
        "likelihood_expressions": LIKELIHOOD_EXPRESSIONS,
        "pull_timeout": 1,
        "handoff_to_staging": False,
    }
    if delay_sec > 0:
        config["test_process_delay_sec"] = delay_sec
    return config


def _task(uuid: str, *, x: float, y: float, shift: float) -> dict[str, Any]:
    return {
        "uuid": uuid,
        "u_coords": [x, y, shift],
        "execution_plan": [
            {"name": "TrivialEggbox", "type": "opera", "layer": 0},
            {"name": "LogL_Z", "type": "likelihood", "layer": 1},
        ],
    }


def _wait_until(predicate, *, timeout: float = 30.0, poll: float = 0.05) -> None:
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if predicate():
            return
        time.sleep(poll)
    raise TimeoutError("condition not met before timeout")


def _worker_is_busy(factory: TaskFactory, worker_id: int = 0) -> bool:
    if factory.redis is None:
        return False
    heartbeat = factory.redis.fetch_worker_status([str(worker_id)]).get(str(worker_id), {})
    return str(heartbeat.get("status") or "").lower() == "busy"


def _worker_holds_calc_slot(
    factory: TaskFactory,
    calc_name: str,
    *,
    worker_id: int = 0,
) -> bool:
    if factory.redis is None or not _worker_is_busy(factory, worker_id=worker_id):
        return False
    return str(worker_id) in factory.redis.fetch_monitor_calc_busy(calc_name).values()


def _drain_archive_uuids(redis: RedisQueue, expected: int, *, timeout: float = 45.0) -> list[str]:
    seen: list[str] = []
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline and len(seen) < expected:
        result = redis.pull_result(timeout=1)
        if result is None:
            continue
        seen.append(str(result.get("uuid")))
    return seen


class WorkerFailureTests(unittest.TestCase):
    def setUp(self) -> None:
        TaskFactory.reset_instance()

    def tearDown(self) -> None:
        TaskFactory.reset_instance()

    def test_sigkill_worker_requeues_and_completes_scan(self) -> None:
        server, redis_config = _start_tcp_fakeredis()
        expected_uuids = [f"sample-{index}" for index in range(3)]
        try:
            with tempfile.TemporaryDirectory() as tmpdir:
                factory = TaskFactory.get_instance(redis_config)
                factory.init_redis()
                factory.start_workers(1, **_opera_worker_config(tmpdir, delay_sec=2.0))
                factory.start_watchdog(
                    stale_sec=30.0,
                    poll_interval_sec=0.1,
                    max_sample_retries=3,
                )
                assert factory.redis is not None
                for index, sample_uuid in enumerate(expected_uuids):
                    factory.redis.push_task(
                        _task(
                            sample_uuid,
                            x=0.1 * (index + 1),
                            y=0.2 * (index + 1),
                            shift=0.3 * (index + 1),
                        )
                    )

                _wait_until(lambda: _worker_is_busy(factory), timeout=15.0)
                worker = factory.workers[0]
                self.assertIsNotNone(worker.pid)
                os.kill(worker.pid, signal.SIGKILL)
                worker.join(timeout=5.0)

                _wait_until(lambda: any(item.is_alive() for item in factory.workers), timeout=10.0)
                self.assertGreaterEqual(factory._respawn_count, 1)

                completed = _drain_archive_uuids(factory.redis, len(expected_uuids))
                self.assertEqual(sorted(completed), sorted(expected_uuids))
                self.assertEqual(len(completed), len(set(completed)))
                factory.shutdown()
        finally:
            server.shutdown()
            server.server_close()

    def test_sigkill_worker_quarantines_unconfirmed_calc_slot(self) -> None:
        server, redis_config = _start_tcp_fakeredis()
        from pathlib import Path

        try:
            with tempfile.TemporaryDirectory() as tmpdir:
                root = Path(tmpdir)
                script = root / "wait.py"
                script.write_text(
                    "from pathlib import Path\nimport sys, time\n"
                    "root = Path(__file__).parent\n"
                    "(root / 'started').touch()\n"
                    "for i in range(400):\n"
                    "    if (root / 'release').exists(): break\n"
                    "    time.sleep(.05)\n"
                    """Path(sys.argv[1]).write_text('{"a": 1}')\n"""
                )
                slow_module = _slow_calc_module("SlowA", str(script), "a")
                slow_module["path"] = slow_module["execution"]["path"] = str(root / "work")
                slow_module["clone_shadow"] = True
                slow_module["installation"] = [
                    {"cmd": f"echo installed >> {root / 'installs'}", "cwd": tmpdir}
                ]
                worker_cfg = _worker_config(tmpdir)
                worker_cfg["calculator_modules"] = [slow_module]
                worker_cfg["calculator_pools"] = {"SlowA": 1}
                worker_cfg["likelihood_expressions"] = []
                worker_cfg["handoff_to_staging"] = False
                worker_cfg["pull_timeout"] = 1

                factory = TaskFactory.get_instance(redis_config)
                factory.init_redis()
                factory.start_workers(1, **worker_cfg)
                factory.start_watchdog(
                    stale_sec=30.0,
                    poll_interval_sec=0.1,
                    max_sample_retries=2,
                )
                assert factory.redis is not None
                factory.redis.push_task(
                    {
                        "uuid": "slow-sample-1",
                        "u_coords": [0.1, 0.2],
                        "execution_plan": [
                            {"name": "SlowA", "type": "calculator", "layer": 0},
                        ],
                    }
                )

                _wait_until(
                    lambda: (root / "started").exists() and _worker_holds_calc_slot(factory, "SlowA"),
                    timeout=15.0,
                )
                busy_worker = next(
                    worker
                    for worker in factory.workers
                    if worker.is_alive() and worker.pid is not None
                )
                factory._respawn_cooldown_sec_base = .1
                os.kill(busy_worker.pid, signal.SIGKILL)
                busy_worker.join(timeout=5.0)

                _wait_until(
                    lambda: factory.redis is not None
                    and int(
                        factory.redis.fetch_calculator_status().get(
                            calc_status_busy_field("SlowA"),
                            0,
                        )
                        or 0
                    )
                    == 0,
                    timeout=10.0,
                )
                status = factory.redis.fetch_calculator_status()
                self.assertEqual(int(status.get(calc_status_busy_field("SlowA"), 0) or 0), 0)
                self.assertEqual(status["SlowA:free"], 0)
                self.assertEqual(status["SlowA:quarantined"], 1)
                _wait_until(lambda: factory.manager.error or factory._respawn_count == 1, timeout=10)
                factory.manager.check_progress()
                self.assertNotEqual(factory.workers[0].management_instance, busy_worker.management_instance)
                self.assertEqual((root / "installs").read_text().splitlines(), ["installed"])
                self.assertEqual(factory.redis.fetch_calculator_status()["SlowA:quarantined"], 1)
                (root / "release").touch()
                result = factory.redis.pull_result(timeout=15)
                self.assertIsNotNone(result, str(factory.manager.error))
                self.assertEqual(result["status"], "Completed")
                self.assertEqual(result["uuid"], "slow-sample-1")
                self.assertEqual((root / "installs").read_text().splitlines(), ["installed"] * 2)
                self.assertEqual(factory.redis.fetch_calculator_status()["SlowA:free"], 1)
                factory.shutdown()
        finally:
            server.shutdown()
            server.server_close()


class IdleWatchdogTests(unittest.TestCase):
    def setUp(self) -> None:
        TaskFactory.reset_instance()

    def tearDown(self) -> None:
        TaskFactory.reset_instance()

    def _alive_stub(self, worker_id: int = 0, *, spawned_at: float | None = None):
        return SimpleNamespace(
            worker_id=worker_id,
            pid=4242,
            is_alive=lambda: True,
            _spawned_at=time.time() if spawned_at is None else spawned_at,
        )

    def _inspect(self, factory: TaskFactory) -> list[str]:
        reasons: list[str] = []

        def _record(worker, *, reason: str) -> None:
            reasons.append(reason)

        factory._watchdog.inspect_workers(report=_record)
        return reasons

    def test_idle_stale_heartbeat_is_recovered(self) -> None:
        factory = TaskFactory({})
        queue = make_fakeredis_queue()
        factory.redis = queue
        factory.workers = [self._alive_stub()]
        factory._watchdog.stale_sec = 1.0
        old = time.time() - 10.0
        queue.heartbeat("0", status="idle", last_heartbeat=old, ts=old)
        self.assertEqual(self._inspect(factory), ["stale_heartbeat"])

    def test_idle_fresh_empty_inflight_is_not_killed(self) -> None:
        factory = TaskFactory({})
        queue = make_fakeredis_queue()
        factory.redis = queue
        factory.workers = [self._alive_stub()]
        factory._watchdog.stale_sec = 1.0
        now = time.time()
        queue.heartbeat("0", status="idle", last_heartbeat=now, ts=now)
        self.assertEqual(self._inspect(factory), [])

    def test_idle_fresh_with_inflight_is_inflight_without_busy(self) -> None:
        factory = TaskFactory({})
        queue = make_fakeredis_queue()
        factory.redis = queue
        factory.workers = [self._alive_stub()]
        factory._watchdog.stale_sec = 30.0
        factory._watchdog.inflight_idle_grace_sec = 0.0
        now = time.time()
        queue.heartbeat("0", status="idle", last_heartbeat=now, ts=now)
        assert queue.r is not None
        queue.r.rpush(INFLIGHT.format(worker="0"), '{"uuid":"orphan-1"}')
        self.assertEqual(self._inspect(factory), ["inflight_without_busy"])

    def test_starting_fresh_with_inflight_is_inflight_without_busy(self) -> None:
        factory = TaskFactory({})
        queue = make_fakeredis_queue()
        factory.redis = queue
        factory.workers = [self._alive_stub()]
        factory._watchdog.inflight_idle_grace_sec = 0.0
        now = time.time()
        queue.heartbeat("0", status="starting", last_heartbeat=now, ts=now)
        assert queue.r is not None
        queue.r.rpush(INFLIGHT.format(worker="0"), '{"uuid":"orphan-2"}')
        self.assertEqual(self._inspect(factory), ["inflight_without_busy"])

    def test_idle_inflight_waits_for_grace_before_recovery(self) -> None:
        factory = TaskFactory({})
        queue = make_fakeredis_queue()
        factory.redis = queue
        factory.workers = [self._alive_stub()]
        factory._watchdog.stale_sec = 30.0
        factory._watchdog.inflight_idle_grace_sec = 2.0
        now = time.time()
        queue.heartbeat("0", status="idle", last_heartbeat=now, ts=now)
        assert queue.r is not None
        queue.r.rpush(INFLIGHT.format(worker="0"), '{"uuid":"race-1"}')
        self.assertEqual(self._inspect(factory), [])
        factory._watchdog._inflight_idle_since[0] = time.monotonic() - 3.0
        self.assertEqual(self._inspect(factory), ["inflight_without_busy"])

    def test_idle_inflight_clears_when_heartbeat_becomes_busy(self) -> None:
        factory = TaskFactory({})
        queue = make_fakeredis_queue()
        factory.redis = queue
        factory.workers = [self._alive_stub()]
        factory._watchdog.stale_sec = 30.0
        factory._watchdog.inflight_idle_grace_sec = 2.0
        now = time.time()
        queue.heartbeat("0", status="idle", last_heartbeat=now, ts=now)
        assert queue.r is not None
        queue.r.rpush(INFLIGHT.format(worker="0"), '{"uuid":"race-2"}')
        self.assertEqual(self._inspect(factory), [])
        self.assertIn(0, factory._watchdog._inflight_idle_since)
        queue.heartbeat("0", status="busy", last_heartbeat=now, ts=now)
        self.assertEqual(self._inspect(factory), [])
        self.assertNotIn(0, factory._watchdog._inflight_idle_since)

    def test_missing_heartbeat_past_spawned_at_is_stale(self) -> None:
        factory = TaskFactory({})
        queue = make_fakeredis_queue()
        factory.redis = queue
        factory.workers = [self._alive_stub(spawned_at=time.time() - 10.0)]
        factory._watchdog.stale_sec = 1.0
        self.assertEqual(self._inspect(factory), ["stale_heartbeat"])

    def test_missing_heartbeat_within_spawn_grace_is_not_killed(self) -> None:
        factory = TaskFactory({})
        queue = make_fakeredis_queue()
        factory.redis = queue
        factory.workers = [self._alive_stub(spawned_at=time.time())]
        factory._watchdog.stale_sec = 30.0
        self.assertEqual(self._inspect(factory), [])

    def test_busy_fresh_heartbeat_is_not_killed(self) -> None:
        factory = TaskFactory({})
        queue = make_fakeredis_queue()
        factory.redis = queue
        factory.workers = [self._alive_stub()]
        factory._watchdog.stale_sec = 1.0
        now = time.time()
        queue.heartbeat("0", status="busy", last_heartbeat=now, ts=now)
        self.assertEqual(self._inspect(factory), [])


class LongCalculatorHeartbeatTests(unittest.TestCase):
    def setUp(self) -> None:
        TaskFactory.reset_instance()

    def tearDown(self) -> None:
        TaskFactory.reset_instance()

    def test_long_calculator_survives_short_stale_threshold(self) -> None:
        """The periodic heartbeat thread must keep a Worker alive while
        module.execute() runs longer than Watchdog.stale_sec; a false
        recovery would hand its PackID directory to a second owner."""
        server, redis_config = _start_tcp_fakeredis()
        try:
            with tempfile.TemporaryDirectory() as tmpdir:
                script = os.path.join(tmpdir, "very_slow.py")
                with open(script, "w", encoding="utf-8") as handle:
                    handle.write(
                        "#!/usr/bin/env python3\n"
                        "import json, sys, time\n"
                        "time.sleep(3.0)\n"
                        "open(sys.argv[1], 'w').write(json.dumps({'a': 1}))\n"
                    )
                slow_module = _slow_calc_module("VerySlow", script, "a")
                slow_module["path"] = slow_module["execution"]["path"] = os.path.join(tmpdir, "work")
                os.makedirs(slow_module["path"])
                worker_cfg = _worker_config(tmpdir)
                worker_cfg["calculator_modules"] = [slow_module]
                worker_cfg["calculator_pools"] = {"VerySlow": 1}
                worker_cfg["likelihood_expressions"] = []
                worker_cfg["handoff_to_staging"] = False
                worker_cfg["pull_timeout"] = 1
                worker_cfg["heartbeat_interval_sec"] = 0.25

                factory = TaskFactory.get_instance(redis_config)
                factory.init_redis()
                factory.start_workers(1, **worker_cfg)
                try:
                    factory.wait_for_worker_startup(timeout=20)
                    factory.start_watchdog(
                        stale_sec=1.0,
                        poll_interval_sec=0.2,
                        max_sample_retries=2,
                    )
                    assert factory.redis is not None
                    factory.redis.push_task(
                        {
                            "uuid": "long-calc-1",
                            "u_coords": [0.1, 0.2],
                            "execution_plan": [
                                {"name": "VerySlow", "type": "calculator", "layer": 0},
                            ],
                        }
                    )

                    result = factory.redis.pull_result(timeout=30)
                    self.assertIsNotNone(result)
                    self.assertEqual(result["uuid"], "long-calc-1")
                    self.assertEqual(result["status"], "Completed")
                    self.assertEqual(result["observables"]["a"], 1)
                    self.assertEqual(
                        factory._respawn_count,
                        0,
                        "watchdog must not falsely recover a heartbeating Worker",
                    )
                finally:
                    factory.shutdown()
        finally:
            server.shutdown()
            server.server_close()


class CircuitBreakerTests(unittest.TestCase):
    def test_stale_heartbeat_with_child_pids_never_signals_live_writers(self):
        factory = TaskFactory()
        factory.redis = make_fakeredis_queue()
        worker = SimpleNamespace(worker_id=1, pid=4242, _spawned_at=1, is_alive=lambda: True)
        factory.workers = [worker]
        factory.redis.heartbeat("1", status="busy", pid=4242, ts=1, subprocess_pids=[4243])
        report = mock.Mock()
        with mock.patch("os.killpg") as group, mock.patch("os.kill") as kill:
            factory._watchdog.inspect_workers(report=report)
        report.assert_called_once_with(worker, reason="stale_heartbeat")
        group.assert_not_called()
        kill.assert_not_called()

    def test_stored_zero_fuse_values_are_not_replaced_by_defaults(self) -> None:
        factory = TaskFactory({})
        factory._respawn_cooldown_sec_base = 0.0
        factory._respawn_cooldown_sec_cap = 0.0
        factory._consecutive_failures = {0: 3}
        factory._scan_mode = "running"
        self.assertEqual(factory._respawn_delay(0), 0.0)
        factory._workers_total = 190
        factory._degraded_frac = 0.0
        factory._death_rate_frac = 0.0
        factory._death_rate_abs_min = 0
        factory._pause_grace_sec = 0.0
        factory._death_window_sec = 0.0
        total, degraded, pause = factory._fuse_thresholds()
        self.assertEqual(total, 190)
        self.assertEqual(degraded, 0.0)
        self.assertEqual(pause, 0.0)
        self.assertEqual(factory._float_attr("_pause_grace_sec", 60.0), 0.0)
        self.assertEqual(factory._float_attr("_death_window_sec", 60.0), 0.0)




if __name__ == "__main__":
    unittest.main()


def test_long_sample_diagnostics_are_rate_limited_and_observe_only():
    from jarvishep2.runtime.worker import Worker

    worker = Worker(1, {}, {})
    worker.management_instance = "first"
    worker._sample_started = 5
    worker._next_progress_log = 305
    worker._current_sample_uuid = "sample"
    worker._calculator_waits = {"X": 15}
    worker._managed_calculators = {"Y": SimpleNamespace(active_claim=SimpleNamespace(pack="003"))}
    worker._writer_pids = [100, 200]
    with mock.patch("jarvishep2.runtime.worker.get_jarvis_logger") as logger:
        for now in [10, 305, 306, 600, 605]:
            worker._log_long_sample(now)
        log = logger.return_value.info
        assert log.call_count == 2
        assert log.call_args.args[1:] == (1, "first", "sample", 600, {"X": 590}, {"Y": "003"}, 100, [200])
    assert worker._is_running and worker._calculator_waits == {"X": 15}
