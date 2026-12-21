#!/usr/bin/env python3
"""SampleExecutor ownership, bucket allocation and calculator release."""

from __future__ import annotations

import unittest

from jarvishep2.sample_executor import SampleExecutor, stamp_task_sample_bucket
from jarvishep2.worker import Worker


class SampleExecutorSplitTests(unittest.TestCase):
    def test_worker_lazily_holds_executor(self) -> None:
        worker = Worker(0, {"host": "127.0.0.1", "port": 6379, "db": 0}, {})
        self.assertFalse(hasattr(worker, "_executor"))
        executor = worker._get_executor()
        self.assertIsInstance(executor, SampleExecutor)
        self.assertIs(executor._worker, worker)
        self.assertIs(worker._get_executor(), executor)

    def test_stamp_helper_skips_when_disabled_or_already_allocated(self) -> None:
        payload = {"uuid": "u1", "bucket_dir": "/tmp/SAMPLE/000001"}
        self.assertIs(stamp_task_sample_bucket(object(), payload, enabled=True), payload)
        self.assertEqual(
            stamp_task_sample_bucket(object(), {"uuid": "u1"}, enabled=False),
            {"uuid": "u1"},
        )


class WorkerReleaseTests(unittest.TestCase):
    def test_missing_registration_refuses_startup(self):
        with self.assertRaisesRegex(RuntimeError, "TaskFactory registration"):
            Worker(0, {}, {})._init_redis()

    def test_missing_manager_never_acquires_a_bare_pack(self):
        from unittest.mock import Mock
        from jarvishep2.sample import Sample

        worker = Worker(0, {}, {})
        worker._redis = Mock()
        worker._calculators = {"DemoCalc": Mock(config={})}
        with self.assertRaisesRegex(RuntimeError, "no managed pool"):
            worker._run_calculator_step("DemoCalc", Sample(uuid="unregistered"))
        self.assertEqual(worker._redis.mock_calls, [])
        worker._calculators["DemoCalc"].execute.assert_not_called()
