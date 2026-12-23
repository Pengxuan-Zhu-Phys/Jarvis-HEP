#!/usr/bin/env python3
"""ScanDriver collaborator for Jarvis2Core (D25.3)."""

from __future__ import annotations

import csv
import os
import time
from collections.abc import Mapping, Sequence
from typing import Any
from uuid import uuid4

import numpy as np

from jarvishep2.check_modules import (
    build_check_module_samples,
    verify_check_modules_golden,
)
from jarvishep2.log_kv import PermilleProgress, format_duration
from jarvishep2.runtime_config import get_runtime_block, get_sample_directory_config
from jarvishep2.sample import Sample
from jarvishep2.task_config import (
    check_modules_n_samples,
    check_modules_timeout_sec,
    resolve_check_modules_csv,
    sampling_method,
)

# Redis can already be empty while the last batch is still inside the Archiver
# (duplicate scan, then HDF5 fsync). That pause is longer than a few seconds on
# a large live shard. Fail fast only once the Archiver is idle and still short.
_ARCHIVE_IDLE_STALL_SEC = 5.0


def _archiver_persistence_busy(archiver: Any) -> bool:
    """True while a popped batch is still buffered or being committed."""
    probe = getattr(archiver, "persistence_busy", None)
    if not callable(probe):
        return False
    try:
        return bool(probe())
    except Exception:
        return False


class _ScanDriver:
    """Private Jarvis2Core collaborator (D25.3)."""

    def __init__(self, core: Any) -> None:
        self._core = core

    @staticmethod
    def _load_check_module_rows(csv_path: str) -> tuple[list[dict[str, str]], list[str]]:
        with open(csv_path, "r", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fieldnames = list(reader.fieldnames or [])
            return list(reader), fieldnames

    def _build_check_module_samples(self) -> list[Sample]:
        """Build smoke samples: prefer fixed CSV, else draw from the sampler.

        Resolution order for the CSV path:

        1. ``EnvReqs.V2.check_modules.data`` (task or default environment YAML)
        2. Built-in default ``&J/data/check_modules_points.csv``

        When the resolved file is missing, fall back to
        ``EnvReqs.V2.check_modules.n_samples`` (default 10) points drawn from
        ``Sampling.Method`` (V1-like assembly-line smoke).
        """
        core = self._core

        if core.sampler is None:
            raise RuntimeError("sampler is not configured")
        csv_path, raw_spec = resolve_check_modules_csv(core.config)
        if csv_path is not None:
            core._logger.warning(
                "Jarvis check: using fixed points from CSV -> %s (configured as %r)",
                csv_path,
                raw_spec,
            )
            rows, fieldnames = core._load_check_module_rows(csv_path)
            samples = build_check_module_samples(
                sampler=core.sampler,
                config=core.config,
                rows=rows,
                csv_fieldnames=fieldnames,
            )
            core._logger.warning(
                "Jarvis check: loaded %d fixed point(s) from CSV", len(samples)
            )
            return samples

        n_samples = check_modules_n_samples(core.config)
        method = sampling_method(core.config) or type(core.sampler).__name__
        core._logger.warning(
            "Jarvis check: CSV not found (configured as %r); "
            "drawing %d smoke point(s) from Sampling.Method=%r",
            raw_spec or "(none)",
            n_samples,
            method,
        )
        samples = core._sample_check_module_points_from_sampler(n_samples)
        core._logger.warning(
            "Jarvis check: prepared %d sampler-drawn smoke point(s)", len(samples)
        )
        return samples

    def _sample_check_module_points_from_sampler(self, n_samples: int) -> list[Sample]:
        """Draw up to *n_samples* smoke points from the active sampler (V1-like)."""
        core = self._core

        n_samples = max(1, int(n_samples))
        samples: list[Sample] = []

        # Prefer propose_next for Bridson/Random/Grid/CSV when available.
        propose = getattr(core.sampler, "propose_next", None)
        csv_source = sampling_method(core.config).lower() == "csv"
        if callable(propose):
            for _ in range(n_samples):
                try:
                    sample = propose()
                except Exception as exc:
                    if csv_source:
                        raise
                    core._logger.warning(
                        "Jarvis check: propose_next failed after %d sample(s) -> %s; "
                        "falling back to unit-cube draws",
                        len(samples),
                        exc,
                    )
                    break
                if sample is None:
                    break
                samples.append(sample)

        # CSV supplies physical parameters. Random coordinates cannot fill in
        # missing rows or replace records rejected by the selection.
        if csv_source:
            if not samples:
                raise ValueError("Jarvis check found no usable rows in the CSV sampler input")
            return samples
        if len(samples) >= n_samples:
            return samples[:n_samples]

        # Nested / feedback methods (Dynesty, MultiNest, MCMC, …) have no
        # propose_next: draw unit-cube u and let the Worker mapper + plan run.
        try:
            from jarvishep2.Sampling.variables import load_variables

            variables = load_variables(core.config)
            ndim = max(1, len(variables))
        except Exception:
            ndim = 2
        remaining = n_samples - len(samples)
        seed = 0
        try:
            sampling = dict(core.config.get("Sampling") or {})
            bounds = (
                sampling.get("Bounds")
                if isinstance(sampling.get("Bounds"), dict)
                else {}
            )
            # seed lives under Sampling.Bounds only (V2).
            seed = int(bounds.get("seed", 0) or 0)
        except (TypeError, ValueError):
            seed = 0
        rng = np.random.default_rng(seed if seed else None)
        for _ in range(remaining):
            u_coords = rng.random(ndim).astype(np.float64)
            samples.append(core.sampler._build_sample(u_coords))

        if not samples:
            raise RuntimeError(
                "Jarvis check could not build any smoke samples: "
                "CSV missing and sampler produced no points"
            )
        return samples

    def run_distributed_scan(self, *, timeout: float = 3600.0) -> int:
        """Drive a stateless sampler through propose → Redis → Archiver."""
        core = self._core

        if core.sampler is None:
            raise RuntimeError("sampler is not configured")
        start_records = core._archiver_records_written()
        policy = getattr(core.sampler, "_checkpoint_policy", None)
        if policy is not None:
            policy.begin()
        requeued = 0
        if core._resume_policy == "resume" and hasattr(core.sampler, "repropose_unfinished"):
            requeued = len(core.sampler.repropose_unfinished())
        if getattr(core.sampler, "uses_sample_checkpoint", False) is True:
            pushed = int(core.sampler.run_distributed(timeout=timeout))
        elif hasattr(core.sampler, "run_distributed"):
            pushed = int(core.sampler.run_distributed())
        elif hasattr(core.sampler, "submit_all_remaining"):
            pushed = len(core.sampler.submit_all_remaining())
        else:
            raise RuntimeError(
                f"Sampler {type(core.sampler).__name__} does not implement a distributed run API"
            )
        expected_records = start_records + requeued + pushed
        total_work = requeued + pushed
        if expected_records > start_records:
            core.wait_for_results(
                expected_records,
                timeout=timeout,
                progress_total=total_work,
                progress_base=start_records,
            )
        core._finalize_sample_buckets()
        # Preserve the last finite-scan batch on a clean exit. Do this only
        # after workers finish, and never start a writer for a short task.
        if total_work and policy is not None and policy.writer is not None:
            if policy.wait():
                policy.writer.request_snapshot()
                if not core.sampler.save_checkpoint():
                    core._logger.warning("Final checkpoint was not submitted")
            else:
                core._logger.warning("Previous checkpoint still busy at scan completion")
        return requeued + pushed

    def run_adaptive_scan(
        self,
        *,
        generation_timeout: float = 3600.0,
        timeout: float | None = None,
    ) -> int:
        """Drive feedback samplers; timeout is a per-generation wait, not a run budget."""
        core = self._core

        if timeout is not None:
            generation_timeout = timeout
        if core.sampler is None:
            raise RuntimeError("sampler is not configured")
        if core.redis is None:
            raise RuntimeError("adaptive scan requires redis")
        if hasattr(core.sampler, "set_redis"):
            core.sampler.set_redis(core.redis)
        # Stale feedback from a prior run must not poison barriers.
        drained_fb = int(core.redis.drain_feedback_queue())
        if drained_fb:
            core._logger.info("drained %d stale feedback record(s)", drained_fb)
        policy = getattr(core.sampler, "_checkpoint_policy", None)
        if policy is not None:
            policy.begin()
        requeued = 0
        if core._resume_policy == "resume" and hasattr(core.sampler, "repropose_unfinished"):
            requeued = len(core.sampler.repropose_unfinished())
        if hasattr(core.sampler, "run_adaptive"):
            pushed = int(
                core.sampler.run_adaptive(generation_timeout=generation_timeout)
            )
        elif hasattr(core.sampler, "run_distributed"):
            pushed = int(core.sampler.run_distributed())
        else:
            raise RuntimeError(
                f"Sampler {type(core.sampler).__name__} does not implement run_adaptive"
            )
        # Nested/adaptive samplers barrier on *feedback* first; Archiver lags
        # behind on the archive queue. Wait until DATABASE rows catch Redis
        # completed counts so samples.csv export is not a partial HDF5 snapshot.
        core._wait_for_archive_caught_up(timeout=generation_timeout)
        core._finalize_sample_buckets()
        return requeued + pushed

    def _wait_for_archive_caught_up(self, *, timeout: float = 3600.0) -> None:
        """Block until the Archiver has written every result Workers submitted.

        A Worker pushes its result to the archive queue in the same Redis
        transaction that updates SAMPLE_STATS.  Once nothing is running or
        queued, a marker pushed behind those results is a FIFO barrier: its
        receipt arrives only after every earlier result is fsynced.  A Worker
        that has moved a task but not yet counted it as running can still
        finish after the marker; samplers that track archive receipts wait
        for those too.  Feedback samplers cannot leave such a task: a Worker
        submits the result before it publishes the feedback they wait on.
        """
        from jarvishep2.io.archiver import ArchiverProcess

        core = self._core

        archiver = core.archiver
        if archiver is None or core.redis is None:
            return
        deadline = time.monotonic() + max(1.0, float(timeout))
        while time.monotonic() < deadline:
            counters = core._live_sample_counters()
            if int(counters["running"]) + int(counters["queued"]) == 0:
                break
            if core.factory is not None:
                core.factory.raise_if_startup_failed()
            time.sleep(0.05)
        deadline = max(deadline, time.monotonic() + 1.0)
        scan_name = str(core.info.get("scan_name") or core.config.get("scan_name") or "scan")
        token = f"archive-barrier:{uuid4().hex}"
        unconfirmed = getattr(core.sampler, "unconfirmed_archive_submissions", None)
        # A SimpleArchiver without its thread consumes the queue only in drain().
        threaded = isinstance(archiver, ArchiverProcess) or archiver.is_alive()
        core.redis.push_archive_marker(token)
        last_left = -1
        stall_since: float | None = None
        try:
            while True:
                if not threaded:
                    archiver.drain(idle_timeout=0.5)
                marker_done = not core.redis.missing_archived_uuids(scan_name, [token])
                left = int(unconfirmed()) if callable(unconfirmed) else 0
                if marker_done and left == 0:
                    return
                if core.factory is not None:
                    core.factory.raise_if_startup_failed()
                if threaded and not archiver.is_alive():
                    from jarvishep2.runtime.factory import TaskFactory
                    if isinstance(core.factory, TaskFactory) and time.monotonic() < deadline:
                        core.factory.archive_manager.notify()
                        time.sleep(0.05)
                        archiver = core.archiver
                        continue
                    raise RuntimeError(
                        "Archiver stopped before the final archive barrier; "
                        "inspect the Archiver log"
                    )
                counters = core._live_sample_counters()
                idle = (
                    marker_done
                    and left == last_left
                    and int(counters["running"]) + int(counters["queued"]) == 0
                    and int(counters["archive_q"]) == 0
                    and not _archiver_persistence_busy(archiver)
                )
                last_left = left
                if not idle:
                    stall_since = None
                elif stall_since is None:
                    stall_since = time.monotonic()
                elif time.monotonic() - stall_since >= _ARCHIVE_IDLE_STALL_SEC:
                    raise TimeoutError(
                        f"archive drain stalled: Workers and the archive queue are idle, "
                        f"but {left} submitted sample(s) have no DATABASE row. "
                        f"Inspect the Archiver and Worker logs."
                    )
                if time.monotonic() >= deadline:
                    raise TimeoutError(
                        f"Archiver did not reach the final archive barrier within "
                        f"{float(timeout):.0f}s (archive_q={counters['archive_q']}, "
                        f"{left} sample(s) without a DATABASE row); inspect the Archiver log"
                    )
                time.sleep(0.05)
        finally:
            core.redis.remove_archived_uuids(scan_name, [token])

    def run_check_modules(
        self,
        *,
        timeout: float | None = None,
        verify_golden: Mapping[str, Any] | None = None,
    ) -> int:
        """Run the calculator/opera smoke path (CSV fixed points or N sampler draws).

        ``timeout`` is a wait deadline (seconds) for samples to archive, not a
        fixed sleep. Default comes from ``EnvReqs.V2.check_modules.timeout_sec``
        (120s); CLI ``Jarvis check --timeout SEC`` can override.
        """
        core = self._core

        wait_timeout = (
            float(timeout)
            if timeout is not None
            else check_modules_timeout_sec(core.config)
        )
        if wait_timeout <= 0:
            wait_timeout = check_modules_timeout_sec(core.config)
        sample_root = core._resolve_sample_root()
        database_dir = core._resolve_database_dir()
        core._logger.warning(
            "Start Jarvis check smoke (assembly-line test) "
            "workers=1 sample_root=%s database=%s layout=flat-uuid pack=off "
            "timeout_sec=%.1f",
            sample_root,
            os.path.join(database_dir, "samples.hdf5"),
            wait_timeout,
        )
        start_from = self._continue_check_sampler_from_database()
        samples = core._build_check_module_samples()
        if not samples:
            raise RuntimeError("Jarvis check produced an empty sample list")
        samples = self._ensure_unique_check_identities(samples, start_from)
        # DATABASE/test is kept across checks. Wait for this run's new rows.
        start_records = core._archiver_records_written()
        core.submit_samples(samples)
        core.wait_for_results(
            start_records + len(samples),
            timeout=wait_timeout,
            progress_total=len(samples),
            progress_base=start_records,
            require_worker_completion=True,
        )
        core._finalize_sample_buckets()
        if verify_golden is not None:
            task_result_dir = str(core.info.get("task_result_dir") or os.getcwd())
            verify_check_modules_golden(task_result_dir=task_result_dir, golden=verify_golden)
        core._logger.warning(
            "Jarvis check finished: submitted %d sample(s) "
            "(pipeline smoke only; "
            "inspect artifacts under %s)",
            len(samples),
            core._resolve_sample_root(),
        )
        return len(samples)

    def _continue_check_sampler_from_database(self) -> int:
        """Fast-forward the sampler past rows already in DATABASE/test."""
        core = self._core

        prefix = max(0, int(getattr(core, "_persisted_index_prefix", 0) or 0))
        count = max(0, int(getattr(core, "_persisted_records_count", 0) or 0))
        written = 0
        try:
            written = int(core._archiver_records_written() or 0)
        except Exception:
            written = 0
        archive = getattr(core.factory, "archive_manager", None)
        start_from = max(prefix, count, written, getattr(archive, "check_next_index", 0))
        sampler = core.sampler
        if (
            start_from > 0
            and sampler is not None
            and hasattr(sampler, "advance_to_persisted_prefix")
        ):
            try:
                advanced = int(sampler.advance_to_persisted_prefix(start_from) or 0)
                start_from = max(start_from, advanced)
            except Exception as exc:
                core._logger.warning(
                    "Jarvis check: could not continue sampler from DATABASE prefix %d -> %s",
                    start_from,
                    exc,
                )
        if start_from > 0:
            core._logger.warning(
                "Jarvis check: next DATABASE/test sample index is %d",
                start_from,
            )
        return start_from

    def _ensure_unique_check_identities(
        self, samples: Sequence[Sample], start_from: int
    ) -> list[Sample]:
        """Give this check batch identities that will append, not replace."""
        core = self._core

        from contextlib import nullcontext
        from jarvishep2.management.archive_index import connect

        archive = getattr(core.factory, "archive_manager", None)
        path = getattr(archive, "index", None)
        sample_root = self._resolve_sample_root()
        persisted = core._persisted_uuids or ()
        occupied = set()
        out = []
        next_index = max(0, start_from)
        # Use the existing on-disk history. Never mint from the sampler's
        # accepted index: selection can leave gaps in its raw UUID sequence.
        with connect(path) if path else nullcontext() as db:
            for sample in samples:
                uid = str(sample.uuid or "").strip()
                try:
                    index = int(sample.sample_index)
                except (TypeError, ValueError, OverflowError):
                    index = -1
                # A failed check may have created SAMPLE/test/<uuid> before
                # the Archiver wrote a row. Preserve those files as evidence.
                while (index < next_index or not uid or uid in occupied or uid in persisted
                       or os.path.lexists(os.path.join(sample_root, uid))
                       or (db and db.execute("SELECT 1 FROM expected WHERE uid=?", (uid,)).fetchone())):
                    uid = str(uuid4())
                    index = next_index
                if uid != sample.uuid:
                    sample.update_uuid(uid)
                sample.sample_index = index
                next_index = index + 1
                occupied.add(uid)
                out.append(sample)
        return out

    def _apply_check_modules_runtime_policy(self) -> None:
        """Force smoke-friendly layout: 1 worker, SAMPLE/test, DATABASE/test.

        Applied before bootstrap so Factory/Archiver/Workers all see the policy.
        """
        core = self._core

        envreqs = core.config.get("EnvReqs")
        envreqs = dict(envreqs) if isinstance(envreqs, Mapping) else {}
        v2 = envreqs.get("V2")
        v2 = dict(v2) if isinstance(v2, Mapping) else {}
        v2["workers"] = 1
        v2["checkpoint"] = {"enabled": False}
        # SAMPLE/test layout: no numbered buckets (flat uuid dirs), no tar pack.
        sample_dir = dict(get_sample_directory_config(core.config))
        sample_dir["pack"] = False
        sample_dir["enabled"] = False  # Worker skips Redis 00000N allocator
        v2_sd = v2.get("sample_directory")
        if isinstance(v2_sd, Mapping):
            merged_sd = dict(v2_sd)
            merged_sd["pack"] = False
            merged_sd["enabled"] = False
            v2["sample_directory"] = merged_sd
        else:
            v2["sample_directory"] = {"pack": False, "enabled": False}
        archiver = v2.get("archiver")
        archiver = dict(archiver) if isinstance(archiver, Mapping) else {}
        archiver["pack_buckets"] = False
        v2["archiver"] = archiver
        envreqs["V2"] = v2
        core.config["EnvReqs"] = envreqs
        core.config["Runtime"] = get_runtime_block(core.config)
        core.runtime = core.config["Runtime"]

        # --- One calculator PackID only ---
        calculators = core.config.get("Calculators")
        calculators = dict(calculators) if isinstance(calculators, Mapping) else {}
        # Workers=1 alone is not enough: Redis still registers N slots from
        # ``make_parallel`` / Pools. Free-list rotation then hands sample 1 → 001,
        # sample 2 → 002, … and each new PackID runs a full clone_shadow install
        # (e.g. full micrOMEGAs copy+make). Check is a smoke: pin pool size to 1
        # so every point reuses ``001`` after the first install.
        calculators["make_parallel"] = 1
        if "Pools" in calculators:
            pools = calculators.get("Pools")
            if isinstance(pools, Mapping):
                calculators["Pools"] = {str(k): 1 for k in pools}
            else:
                calculators.pop("Pools", None)
        if "pools" in calculators:
            pools_l = calculators.get("pools")
            if isinstance(pools_l, Mapping):
                calculators["pools"] = {str(k): 1 for k in pools_l}
            else:
                calculators.pop("pools", None)
        modules = calculators.get("Modules")
        if isinstance(modules, list):
            pinned_modules: list[Any] = []
            for item in modules:
                if isinstance(item, Mapping):
                    mod = dict(item)
                    mod["make_parallel"] = 1
                    pinned_modules.append(mod)
                else:
                    pinned_modules.append(item)
            calculators["Modules"] = pinned_modules
        core.config["Calculators"] = calculators

        # Layout flag: SAMPLE/test + DATABASE/test instead of the full-scan trees.
        # Previous smoke rows stay; colliding identities are rewritten in HDF5.
        core.config["_check_modules_sample_layout"] = True
        core.info["check_modules"] = True
        sample_root = core._resolve_sample_root()
        database_dir = core._resolve_database_dir()
        if get_runtime_block(core.config)["store_samples"]:
            os.makedirs(sample_root, exist_ok=True)
        os.makedirs(database_dir, exist_ok=True)
        core.info["sample_root"] = sample_root
        core.info["database_dir"] = database_dir

    def _resolve_sample_root(self) -> str:
        """Return SAMPLE root; ``Jarvis check`` uses ``SAMPLE/test`` (no tar pack)."""
        core = self._core

        task_result_dir = str(
            core.info.get("task_result_dir")
            or core.config.get("task_result_dir")
            or os.getcwd()
        )
        base = os.path.join(task_result_dir, "SAMPLE")
        if bool(core.config.get("_check_modules_sample_layout")) or bool(
            core.info.get("check_modules")
        ):
            return os.path.join(base, "test")
        cached = core.info.get("sample_root")
        if isinstance(cached, str) and cached.strip():
            return os.path.abspath(cached)
        return base

    def _resolve_database_dir(self) -> str:
        """Return DATABASE dir; ``Jarvis check`` uses ``DATABASE/test``."""
        core = self._core

        task_result_dir = str(
            core.info.get("task_result_dir")
            or core.config.get("task_result_dir")
            or os.getcwd()
        )
        base = os.path.join(task_result_dir, "DATABASE")
        if bool(core.config.get("_check_modules_sample_layout")) or bool(
            core.info.get("check_modules")
        ):
            return os.path.join(base, "test")
        cached = core.info.get("database_dir")
        if isinstance(cached, str) and cached.strip():
            return os.path.abspath(cached)
        return base

    def submit_samples(self, samples: Sequence[Sample]) -> None:
        core = self._core

        if core.sampler is None:
            raise RuntimeError("sampler is not configured")
        if hasattr(core.sampler, "_submit_group"):
            core.sampler._submit_group(list(samples))
        else:
            for sample in samples:
                core.sampler._submit(sample)

    def _live_sample_counters(self) -> dict[str, int]:
        """Snapshot Redis sample/queue counters for completion progress lines."""
        core = self._core

        ok = failed = running = queued = archive_q = 0
        if core.redis is not None:
            try:
                stats = core.redis.fetch_sample_stats()
                lengths = core.redis.get_queue_lengths()
                ok = int(stats.get("completed", 0) or 0)
                failed = int(stats.get("failed", 0) or 0)
                running = max(0, int(stats.get("running", 0) or 0))
                queued = int(lengths.get("task_queue_length", 0) or 0)
                archive_q = int(lengths.get("archive_queue_length", 0) or 0)
            except Exception:
                pass
        return {
            "ok": ok,
            "failed": failed,
            "running": running,
            "queued": queued,
            "archive_q": archive_q,
        }

    def wait_for_results(
        self,
        expected: int,
        *,
        timeout: float = 30.0,
        poll_interval: float = 0.1,
        progress_total: int | None = None,
        progress_base: int | None = None,
        require_worker_completion: bool = False,
    ) -> None:
        """Block until this batch is complete and Archiver has written its rows.

        When ``progress_total`` is set, emit V1-style ‰ completion heartbeats
        using archived count relative to ``progress_base`` (default 0).
        """
        core = self._core

        if core.archiver is None:
            raise RuntimeError("archiver is not configured")
        deadline = time.monotonic() + max(0.1, float(timeout))
        base = int(progress_base or 0)
        total = int(progress_total) if progress_total is not None else max(0, int(expected) - base)
        progress: PermilleProgress | None = None
        if total > 0:
            # Control-plane archive ‰ heartbeats are noisy vs DataRecorder/Archiver;
            # keep them at DEBUG. Final "sample drain complete" stays INFO below.
            progress = PermilleProgress(
                core._logger,
                total=total,
                label="samples archived",
                level="debug",
                milestone_level="debug",
            )
            progress.update(
                0,
                extra="ok=? failed=? queued=? running=? archive_q=? archived=0/?",
                force=True,
            )

        last_written = -1
        stall_since: float | None = None
        while time.monotonic() < deadline:
            if core.factory is not None:
                core.factory.raise_if_startup_failed()
            # Busy is sampled first. A flush holds the processor lock across the
            # HDF5 write, and records_written moves only after that write starts.
            busy = _archiver_persistence_busy(core.archiver)
            written = core._archiver_records_written()
            counters = core._live_sample_counters()
            if progress is not None:
                done = max(0, written - base)
                extra = (
                    f"ok={counters['ok']} failed={counters['failed']} "
                    f"queued={counters['queued']} running={counters['running']} "
                    f"archive_q={counters['archive_q']} "
                    f"archived={written}/{expected}"
                )
                progress.update(done, extra=extra)
            # DATABASE rows are cumulative.  Check-mode additionally asks for
            # a terminal Worker count so an old row count cannot produce a
            # false outcome with completed=0.  Keep the legacy archive-only
            # barrier for normal scans, whose callers already establish their
            # own worker/feedback barrier.
            batch_workers_done = (
                not require_worker_completion
                or core.redis is None
                or counters["ok"] + counters["failed"] >= total
            )
            if written >= expected and batch_workers_done:
                if progress is not None:
                    progress.update(
                        total,
                        extra=(
                            f"ok={counters['ok']} failed={counters['failed']} "
                            f"queued={counters['queued']} running={counters['running']} "
                            f"archive_q={counters['archive_q']}"
                        ),
                        force=True,
                    )
                    core._logger.info(
                        "sample drain complete: %d/%d archived in %s",
                        total,
                        total,
                        format_duration(time.time() - progress.t0),
                    )
                return
            # Workers finished and Redis has nothing left. A frozen counter is a
            # lost tail only when the Archiver is idle. An in-memory batch, or a
            # flush that has not published its rows yet, must keep waiting.
            workers_done = (
                core.redis is None
                or (
                    counters["running"] == 0
                    and counters["queued"] == 0
                    and counters["ok"] + counters["failed"] >= total
                )
            )
            idle_short = (
                workers_done
                and counters["archive_q"] == 0
                and written == last_written
                and not busy
            )
            if idle_short:
                if stall_since is None:
                    stall_since = time.monotonic()
                elif time.monotonic() - stall_since >= _ARCHIVE_IDLE_STALL_SEC:
                    raise TimeoutError(
                        f"archive drain stalled: workers finished "
                        f"(ok={counters['ok']} failed={counters['failed']}) but only "
                        f"{written}/{expected} DATABASE rows written and archive_q=0. "
                        f"Archiver made no progress; inspect the Archiver log and "
                        f"DATABASE persistence configuration."
                    )
            else:
                stall_since = None
            last_written = written
            time.sleep(poll_interval)
        raise TimeoutError(
            f"timed out waiting for {expected} archived results; "
            f"got {core._archiver_records_written()}"
        )

    def _finalize_sample_buckets(self) -> None:
        """Seal the open bucket for the background packer."""
        core = self._core

        if core.redis is None:
            return
        try:
            core.redis.seal_current_sample_bucket()
        except Exception as exc:
            core._logger.warning("seal current SAMPLE bucket failed -> %s", exc)
