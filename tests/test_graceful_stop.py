#!/usr/bin/env python3
"""Interrupt handling preserves the last committed checkpoint."""

from __future__ import annotations

import os
import tempfile
import unittest
from unittest import mock

from jarvishep2.core import Jarvis2Core
from jarvishep2.run_outcome import RunOutcome


class InterruptCheckpointTests(unittest.TestCase):
    def test_interrupt_keeps_last_snapshot_without_exporting_live_state(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            core = Jarvis2Core({"task_root": tmpdir, "Sampling": {"Method": "Random"}})
            core.sampler = mock.Mock()
            path = core.checkpoint_file()
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "wb") as stream:
                stream.write(b"previous")
            self.assertIsNone(core._save_interrupt_checkpoint())
            core.sampler.export_runtime_state.assert_not_called()
            core.sampler.save_checkpoint.assert_not_called()
            with open(path, "rb") as stream:
                self.assertEqual(stream.read(), b"previous")

    def test_keyboard_interrupt_triggers_checkpoint_before_shutdown(self) -> None:
        core = Jarvis2Core(
            {
                "task_result_dir": "/tmp",
                "Runtime": {"mode": "redis", "workers": 0},
            }
        )
        calls: list[str] = []

        def _bootstrap() -> None:
            calls.append("bootstrap")

        def _scan() -> int:
            calls.append("scan")
            raise KeyboardInterrupt("test interrupt")

        def _ckpt() -> str | None:
            calls.append("checkpoint")
            return "/tmp/fake.pkl"

        def _shutdown(*, wait: bool = True, write_run_summary: bool = False) -> None:
            calls.append(f"shutdown:summary={write_run_summary}")
            core._final_sample_counters = dict(ok=2, failed=1, running=0, queued=0, archive_q=0)
            core._final_archived_records = 3
            core._interrupt_warning = "Wait for external Calculators before resuming."

        core.bootstrap_distributed_runtime = _bootstrap  # type: ignore[method-assign]
        core.run_distributed_scan = _scan  # type: ignore[method-assign]
        core._save_interrupt_checkpoint = _ckpt  # type: ignore[method-assign]
        core.shutdown = _shutdown  # type: ignore[method-assign]
        core.prepare_resume = lambda **_k: None  # type: ignore[method-assign]
        core._install_control_signal_handlers = lambda: None  # type: ignore[method-assign]
        core._restore_control_signal_handlers = lambda: None  # type: ignore[method-assign]

        with mock.patch(
            "jarvishep2.core.sampling_method",
            return_value="Bridson",
        ), mock.patch(
            "jarvishep2.core.STATELESS_METHODS",
            frozenset({"Bridson"}),
        ):
            outcome = core.run(write_run_summary=True)

        self.assertEqual(outcome.status, "interrupted")
        self.assertEqual(outcome.to_dict()["extras"]["resume_warning"], core._interrupt_warning)
        self.assertEqual((outcome.completed, outcome.failed, outcome.archived), (2, 1, 3))
        self.assertEqual(
            calls,
            ["bootstrap", "scan", "checkpoint", "shutdown:summary=False"],
        )


class FinalArchiveVerificationTests(unittest.TestCase):
    def _make_core(self) -> Jarvis2Core:
        core = Jarvis2Core({"Runtime": {"mode": "redis", "workers": 0}})
        core.prepare_resume = lambda **_k: None  # type: ignore[method-assign]
        core._install_control_signal_handlers = lambda: None  # type: ignore[method-assign]
        core._restore_control_signal_handlers = lambda: None  # type: ignore[method-assign]
        core.bootstrap_distributed_runtime = lambda: None  # type: ignore[method-assign]
        core.shutdown = lambda **_k: None  # type: ignore[method-assign]
        return core

    def test_partial_failure_still_emits_plot_scenes(self) -> None:
        """D19.2: mixed completed/failed must emit plots, not silent-skip."""
        core = self._make_core()
        core.run_distributed_scan = mock.Mock(return_value=40)  # type: ignore[method-assign]
        core._wait_for_archive_caught_up = mock.Mock()  # type: ignore[method-assign]
        core._finalize_nested_result_csv = mock.Mock()  # type: ignore[method-assign]
        core._emit_plot_scenes = mock.Mock()  # type: ignore[method-assign]
        partial = RunOutcome(submitted=40, completed=20, failed=20, archived=40)
        core._capture_run_outcome = mock.Mock(return_value=partial)  # type: ignore[method-assign]

        with (
            mock.patch("jarvishep2.core.sampling_method", return_value="Bridson"),
            mock.patch("jarvishep2.core.STATELESS_METHODS", frozenset({"Bridson"})),
        ):
            outcome = core.run(write_run_summary=False)

        self.assertEqual(outcome.status, "partial_failure")
        core._finalize_nested_result_csv.assert_called_once()
        core._emit_plot_scenes.assert_called_once()

    def test_full_failure_skips_plot_scenes_with_reason(self) -> None:
        core = self._make_core()
        core.run_distributed_scan = mock.Mock(return_value=10)  # type: ignore[method-assign]
        core._wait_for_archive_caught_up = mock.Mock()  # type: ignore[method-assign]
        core._finalize_nested_result_csv = mock.Mock()  # type: ignore[method-assign]
        core._emit_plot_scenes = mock.Mock()  # type: ignore[method-assign]
        failed = RunOutcome(submitted=10, completed=0, failed=10, archived=10)
        core._capture_run_outcome = mock.Mock(return_value=failed)  # type: ignore[method-assign]

        with (
            mock.patch("jarvishep2.core.sampling_method", return_value="Bridson"),
            mock.patch("jarvishep2.core.STATELESS_METHODS", frozenset({"Bridson"})),
        ):
            outcome = core.run(write_run_summary=False)

        self.assertEqual(outcome.status, "failed")
        core._finalize_nested_result_csv.assert_not_called()
        core._emit_plot_scenes.assert_not_called()

    def test_normal_run_verifies_archive_and_recaptures_outcome(self) -> None:
        core = self._make_core()
        core.run_distributed_scan = mock.Mock(return_value=3)  # type: ignore[method-assign]
        core._wait_for_archive_caught_up = mock.Mock()  # type: ignore[method-assign]
        core._finalize_nested_result_csv = mock.Mock()  # type: ignore[method-assign]
        core._emit_plot_scenes = mock.Mock()  # type: ignore[method-assign]
        core._capture_run_outcome = mock.Mock(  # type: ignore[method-assign]
            side_effect=[
                RunOutcome(submitted=3, completed=3, archived=0),
                RunOutcome(submitted=3, completed=3, archived=3),
            ]
        )

        with (
            mock.patch("jarvishep2.core.sampling_method", return_value="Bridson"),
            mock.patch("jarvishep2.core.STATELESS_METHODS", frozenset({"Bridson"})),
        ):
            outcome = core.run()

        core._wait_for_archive_caught_up.assert_called_once_with(timeout=120.0)
        self.assertEqual(outcome.archived, 3)
        core._finalize_nested_result_csv.assert_called_once_with()
        core._emit_plot_scenes.assert_called_once_with()

    def test_check_run_uses_final_archiver_snapshot_after_shutdown(self) -> None:
        core = self._make_core()
        core._apply_check_modules_runtime_policy = mock.Mock()  # type: ignore[method-assign]
        core.run_check_modules = mock.Mock(return_value=1)  # type: ignore[method-assign]
        core._wait_for_archive_caught_up = mock.Mock()  # type: ignore[method-assign]
        core._capture_run_outcome = mock.Mock(  # type: ignore[method-assign]
            return_value=RunOutcome(submitted=1, completed=1, archived=57)
        )

        def _shutdown(**_kwargs):
            # Archiver flushes three remaining rows during shutdown.
            core._final_archived_records = 60

        core.shutdown = _shutdown  # type: ignore[method-assign]

        outcome = core.run(check_modules=True)

        self.assertTrue(outcome.ok)
        core._wait_for_archive_caught_up.assert_not_called()
        self.assertEqual(outcome.archived, 60)


if __name__ == "__main__":
    unittest.main()
