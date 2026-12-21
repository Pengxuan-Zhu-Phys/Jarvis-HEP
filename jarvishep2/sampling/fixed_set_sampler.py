#!/usr/bin/env python3
"""Shared base for finite, stateless batch samplers (D9.7)."""

from __future__ import annotations

import time
from collections.abc import Callable
from typing import Any, Mapping

from jarvishep2.sampling.checkpointed_sampler import CheckpointedSampler
from jarvishep2.sampling.stateless_batch import deterministic_sampler_uuid
from jarvishep2.sampling.variables import Variable, load_variables
from jarvishep2.log_kv import format_duration
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.runtime_config import get_checkpoint_config, get_runtime_block
from jarvishep2.sample import Sample

# Poll interval while waiting for in-flight slots (backpressure).
_INFLIGHT_POLL_SEC = 0.05
# How often to log a backpressure wait line (seconds).
_BACKPRESSURE_LOG_INTERVAL_SEC = 2.0
_CONTROL_POLL_SEC = 0.1


class FixedSetSampler(CheckpointedSampler):
    """Template base: index/accepted maps + batch flush + common set_config fields.

    Subclasses implement generation via ``propose_next`` and any sampler-specific
    initialize/export state. Shared batch submission lives here so modules no
    longer poke ``_submit`` private members from the outside.
    """

    uuid_prefix: str = "fixed"
    uses_indexed_resume = True
    _checkpoint_saved_attributes = frozenset(
        {"_index", "_accepted_index", "_selectionexp", "_seed"}
    )
    _checkpoint_excluded_attributes = frozenset(
        {
            "vars", "_batch_size", "_max_inflight", "_logger",
            "_backpressure_last_log", "_checkpoint_heartbeat_sec",
            "_mapper_pipeline",
            "_interrupt_check", "_control_next_check",
            "_persisted_pending_indices",
        }
    )

    def __init__(self) -> None:
        super().__init__()
        self.vars: list[Variable] = []
        self._mapper_pipeline = None
        self._index = 0
        self._accepted_index = 0
        # DATABASE-derived out-of-order terminal rows. Bounded by the former
        # in-flight window and reconstructed on resume, never checkpointed.
        self._persisted_pending_indices: set[int] = set()
        self._selectionexp: str | None = None
        self._seed = 0
        self._batch_size = 16
        # High-water mark for Redis in-flight tasks (submitted - finished).
        self._max_inflight = 16
        self._logger = get_jarvis_logger("sampler.fixed")
        self._backpressure_last_log = 0.0
        self._interrupt_check: Callable[[], bool] | None = None
        self._control_next_check = 0.0

    def set_interrupt_check(self, check: Callable[[], bool]) -> None:
        """Bind the control process's stop flag without checkpointing it."""
        self._interrupt_check = check

    def check_runtime_control(self) -> None:
        """Observe interruption each tick, and the shared scan mode at 10 Hz."""
        check = self._interrupt_check
        if bool(getattr(self, "_interrupt_requested", False)) or (check and check()):
            raise KeyboardInterrupt
        # Only an explicit Factory attachment opts in. Queue proxies can
        # synthesize values for arbitrary attribute names via __getattr__.
        manager = getattr(self.redis, "__dict__", {}).get("_general_manager")
        if manager is not None:
            from jarvishep2.management.tasks import sampler_boundary
            sampler_boundary(self, manager)
            return
        now = time.monotonic()
        if self.redis is None or now < self._control_next_check:
            return
        self._control_next_check = now + _CONTROL_POLL_SEC
        read = getattr(self.redis, "read_proc_board", None)
        if not callable(read):
            return
        board = read("core") or {}
        if not isinstance(board, Mapping):
            return
        mode = str(board.get("scan_mode") or "").strip().lower()
        if mode in {"paused", "stopping", "draining"}:
            raise RuntimeError(
                f"{getattr(self, 'method', type(self).__name__)} sampling aborted: "
                f"scan_mode={mode} pause_reason={board.get('pause_reason') or mode}"
            )

    def _sampling_tick(self) -> None:
        self.check_runtime_control()

    def set_config(self, config_info: Mapping[str, Any]) -> None:
        super().set_config(config_info)
        sampling = dict(self.config.get("Sampling") or {})
        bounds = sampling.get("Bounds") if isinstance(sampling.get("Bounds"), Mapping) else {}
        runtime = get_runtime_block(self.config)
        self.vars = load_variables(self.config)
        from jarvishep2.mapper import MapperPipeline

        self._mapper_pipeline = MapperPipeline.from_config(self.config)
        self._selectionexp = sampling.get("selection")
        # seed and max_worker are method knobs → Sampling.Bounds only.
        self._seed = int(bounds.get("seed", 0) or 0)
        workers = int(runtime.get("workers", 1) or 1)
        self._batch_size = max(1, int(runtime.get("batch_size", workers) or workers))
        self._checkpoint_heartbeat_sec = float(
            get_checkpoint_config(self.config)["heartbeat"]
        )
        # Default backpressure: keep the pipeline full but bounded.
        # Subclasses (e.g. Bridson) may override with Bounds.max_worker.
        explicit = runtime.get("max_inflight", bounds.get("max_worker"))
        if explicit is not None:
            self._max_inflight = max(1, int(explicit or 1))
        else:
            self._max_inflight = max(self._batch_size, workers * 4, 1)

    def _uuid_for_accepted_index(self, accepted_index: int) -> str:
        return deterministic_sampler_uuid(
            prefix=self.uuid_prefix,
            seed=self._seed,
            sample_index=accepted_index,
        )

    def set_persisted_pending_indices(self, indices: set[int] | frozenset[int]) -> None:
        """Install DATABASE-proven terminal rows beyond the contiguous prefix."""
        from jarvishep2.io.resume_index import DiskSet
        self._persisted_pending_indices = indices if isinstance(indices, DiskSet) else set(indices)

    def record_submitted_batch(self, uuids: list[str]) -> None:
        """Indexed cursors need no per-sample UUID history."""
        return

    def flush_batch(self, batch: list[Sample]) -> int:
        if not batch:
            return 0
        self.check_runtime_control()
        if self.uses_indexed_resume and self._resume_mode:
            # Replay still advances candidate/accepted cursors through holes.
            # A durable Failed row is terminal just like a Completed row.
            batch = [
                sample for sample in batch
                if sample.sample_index is None or (
                    sample.sample_index >= self._persisted_index_prefix
                    and sample.sample_index not in self._persisted_pending_indices
                )
            ]
        self.note_archive_submissions(batch)
        if len(batch) == 1:
            self._submit(batch[0])
        elif batch:
            self._submit_group(batch)
        # At most one boolean check per batch in the normal submission path.
        self.capture_checkpoint_at_batch_boundary()
        return len(batch)

    def _finished_count(self) -> int:
        """Completed + failed samples observed in Redis (worker results)."""
        if self.redis is None:
            return 0
        try:
            stats = self.redis.fetch_sample_stats()
        except Exception:
            return 0
        return int(stats.get("completed", 0) or 0) + int(stats.get("failed", 0) or 0)

    def _queue_depth(self) -> int:
        if self.redis is None:
            return 0
        try:
            lengths = self.redis.get_queue_lengths()
        except Exception:
            return 0
        return int(lengths.get("task_queue_length", 0) or 0)

    def _inflight(self, pushed: int, *, base_finished: int) -> int:
        finished = max(0, self._finished_count() - base_finished)
        return max(0, int(pushed) - finished)

    def _wait_for_inflight_room(
        self,
        pushed: int,
        *,
        base_finished: int,
        max_inflight: int,
    ) -> None:
        """Block until fewer than ``max_inflight`` samples are outstanding."""
        while self._inflight(pushed, base_finished=base_finished) >= max_inflight:
            self._sampling_tick()
            now = time.time()
            if now - self._backpressure_last_log >= _BACKPRESSURE_LOG_INTERVAL_SEC:
                self._backpressure_last_log = now
                finished = max(0, self._finished_count() - base_finished)
                inflight = self._inflight(pushed, base_finished=base_finished)
                self._logger.info(
                    "backpressure wait: inflight=%d/%d submitted=%d finished=%d queued=%d",
                    inflight,
                    max_inflight,
                    pushed,
                    finished,
                    self._queue_depth(),
                )
            time.sleep(_INFLIGHT_POLL_SEC)

    def run_distributed(self) -> int:
        """Propose → Redis with in-flight backpressure (V1-like pipeline bound)."""
        pushed = 0
        batch: list[Sample] = []
        max_inflight = max(1, int(self._max_inflight or self._batch_size or 1))
        base_finished = self._finished_count()
        self._backpressure_last_log = 0.0
        self._logger.info(
            "distributed submit start: max_inflight=%d batch_size=%d",
            max_inflight,
            self._batch_size,
        )
        t0 = time.time()

        while True:
            self._sampling_tick()
            self._wait_for_inflight_room(
                pushed, base_finished=base_finished, max_inflight=max_inflight
            )
            room = max_inflight - self._inflight(pushed, base_finished=base_finished)
            if room <= 0:
                continue
            target = min(self._batch_size, room)

            while len(batch) < target:
                self._sampling_tick()
                sample = None if getattr(self, "_management_draining", False) else self.propose_next()
                if sample is None:
                    if batch:
                        pushed += self.flush_batch(batch)
                        batch = []
                    self._logger.info(
                        "distributed submit done: pushed=%d in %s (max_inflight=%d)",
                        pushed,
                        format_duration(time.time() - t0),
                        max_inflight,
                    )
                    return pushed
                batch.append(sample)

            pushed += self.flush_batch(batch)
            batch = []

    def propose_next(self) -> Sample | None:
        raise NotImplementedError

    def _stream_exhausted(self) -> bool:
        """Return True when the sampler has no more candidates to propose."""
        raise NotImplementedError

    def at_safe_barrier(self) -> bool:
        return self._stream_exhausted()

    def advance_to_persisted_prefix(self, prefix: int) -> int:
        """Replay cheap proposals locally through the durable prefix.

        No worker task is submitted here.  This is a resume-only optimisation:
        DATABASE has proved ``[0, prefix)`` durable, so rebuilding the
        deterministic generator state locally avoids recalculating those
        physics points when the latest checkpoint is older than the watermark
        (or absent altogether).

        Bridson-style submit ‰ progress is suppressed for the replay so a
        resume does not look like it is re-submitting durable points (D21.14).
        """
        target = max(0, int(prefix or 0))
        previous = bool(getattr(self, "_suppress_submit_progress", False))
        self._suppress_submit_progress = True
        try:
            while self._accepted_index < target:
                self._sampling_tick()
                if self.propose_next() is None:
                    break
        finally:
            self._suppress_submit_progress = previous
            # Fresh bar after local replay so the first real submit is 0‰ again.
            if hasattr(self, "barinfo"):
                self.barinfo = {}
        return int(self._accepted_index)

    def log_settings_rows(self) -> list[tuple[str, Any]]:
        """Settings rows for the sampler log (Jarvis-Books Docs/Jarvis-HEP/specs/logging-spec.md S2)."""
        return [("selection", self._selectionexp)] if self._selectionexp else []

    def log_summary_rows(self) -> list[tuple[str, Any]]:
        """Summary rows for the sampler log (Jarvis-Books Docs/Jarvis-HEP/specs/logging-spec.md S10)."""
        rows: list[tuple[str, Any]] = [
            ("candidates drawn", int(self._index)),
            ("points submitted", int(self._accepted_index)),
        ]
        if self._selectionexp:
            rows.append(("rejected by selection", int(self._index) - int(self._accepted_index)))
        return rows

    def _common_export_fields(self) -> dict[str, Any]:
        return {
            "index": int(self._index),
            "accepted_index": int(self._accepted_index),
            "selectionexp": self._selectionexp,
            "seed": int(self._seed),
            "chains": [],
            "ready_queue": [],
            "control_state": self._checkpoint_control_state(),
        }

    def _import_common_fields(self, state: Mapping[str, Any]) -> None:
        self._index = int(state.get("index", self._index) or 0)
        self._accepted_index = int(state.get("accepted_index", self._accepted_index) or 0)
        self._selectionexp = state.get("selectionexp", self._selectionexp)
        self._seed = int(state.get("seed", self._seed) or self._seed)
        self._import_checkpoint_control_state(state)


__all__ = ["FixedSetSampler"]
