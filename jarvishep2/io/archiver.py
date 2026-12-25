#!/usr/bin/env python3
"""Archiver for Layer-2 persistence: staging handoff + DATABASE writes (WP-D4)."""

from __future__ import annotations

import os
import signal
import threading
import time
from collections import Counter
from collections.abc import Mapping
from multiprocessing import parent_process
from typing import Any
from uuid import uuid4

from jarvishep2.archive_handoff import (
    archive_staging_to_sample,
    list_product_names,
    normalize_move_strategy,
)
from jarvishep2.io.database import (
    RollingHDF5Writer,
    SimpleHDF5Writer,
    StreamingHDF5Writer,
)
from jarvishep2.io.file_ops import DEFAULT_DELETE_METHOD, delete_paths, normalize_delete_method
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.mp_context import get_spawn_context
from jarvishep2.redis_queue import (
    ARCHIVE_MARKER_FIELD,
    ARCHIVER_BOARD_TTL_SEC,
    RedisQueue,
    classify_control_lock,
    control_lock_missing_grace_sec,
    next_control_lock_watch,
)
from jarvishep2.runtime_config import ARCHIVER_DEFAULTS
from jarvishep2.io.sample_bucket import (
    SAMPLE_DIRECTORY_DEFAULTS,
    archive_manifest_path,
    pack_bucket_dir,
)

Process = get_spawn_context().Process


# Keep the default console useful on long scans: DATABASE writes can reach
# tens of thousands of rows, so per-50-row INFO updates overwhelm the sampler
# milestones.  The forced final update is still emitted regardless of this
# interval.
DATARECORDER_PROGRESS_INTERVAL = 500
# A finished scan waits for packing as long as it makes progress. An interrupted
# scan gives it a short total budget.
_PACK_STALL_TIMEOUT_SEC = 60.0
_PACK_INTERRUPT_TIMEOUT_SEC = 10.0
_PACK_WORKERS = 2
_PACK_POLL_SEC = 0.2


def _fmt_int(n: Any) -> str:
    try:
        return f"{int(n):,}"
    except (TypeError, ValueError):
        return str(n)


def _short_path(path: str, *, sample_root: str = "") -> str:
    """Prefer SAMPLE-relative or basename for compact logs."""
    text = str(path or "").strip()
    if not text:
        return ""
    root = str(sample_root or "").rstrip(os.sep)
    if root and text.startswith(root + os.sep):
        rel = text[len(root) + 1 :]
        return rel or os.path.basename(text)
    # Collapse .../SAMPLE/001369 → SAMPLE/001369 when possible.
    parts = text.replace("\\", "/").split("/")
    if "SAMPLE" in parts:
        idx = parts.index("SAMPLE")
        return "/".join(parts[idx:])
    return os.path.basename(text) or text


def _format_arrow_block(title: str, rows: list[tuple[str, Any]]) -> str:
    """Multi-line ``title ->`` block with tab-aligned key/value lines.

    No leading blank line; title has no ``[Archiver]`` prefix (module label
    already comes from ``·•· Jarvis-HEP.Archiver``).
    """
    text = str(title or "").strip()
    if text.startswith("[Archiver]"):
        text = text[len("[Archiver]") :].strip()
    label_w = max((len(str(k)) for k, _ in rows), default=0)
    lines = [f"{text} ->"]
    for key, value in rows:
        lines.append(f"\t{str(key):<{label_w}}\t-> {value}")
    return "\n".join(lines)


def _log_archiver_kv(
    logger: Any,
    title: str,
    rows: list[tuple[str, Any]],
    *,
    level: str = "info",
) -> None:
    """Emit Archiver status as ``title ->`` with tab-aligned fields."""
    if logger is None:
        return
    emit = getattr(logger, level, None) or getattr(logger, "info", None)
    if emit is None:
        return
    block = _format_arrow_block(title, rows)
    try:
        emit(block)
    except Exception:
        try:
            flat = " ".join(f"{k}={v}" for k, v in rows)
            emit("%s", f"{title} -> {flat}")
        except Exception:
            pass


class ArchiveProcessor:
    """Consume archive-queue payloads: move staging → SAMPLE and write DATABASE rows.

    Every payload becomes one appended row. The processor does not know the
    sampler, the resume policy or earlier rows: duplicates after a resume are
    kept, and consumers confirm durability through archive receipts.
    """

    def __init__(
        self,
        writer: SimpleHDF5Writer | StreamingHDF5Writer | RollingHDF5Writer,
        *,
        sample_root: str,
        delete_method: str = DEFAULT_DELETE_METHOD,
        strategy: str = "move",
        delete_after_archive: bool = True,
        batch_size: int = 1,
        flush_interval_sec: float = 1.0,
        store_samples: bool = True,
    ) -> None:
        self.writer = writer
        self.store_samples = store_samples
        self.sample_root = os.path.abspath(str(sample_root))
        self.delete_method = normalize_delete_method(delete_method)
        self.strategy = normalize_move_strategy(strategy)
        self.delete_after_archive = bool(delete_after_archive)
        self.batch_size = max(1, int(batch_size))
        self.flush_interval_sec = max(0.05, float(flush_interval_sec))
        # Rows written by this processor; earlier rows in DATABASE are not counted.
        self.records_written = 0
        self._batch: list[dict[str, Any]] = []
        self._last_flushed: list[dict[str, Any]] = []
        self._last_flush = time.monotonic()
        self._lock = threading.Lock()
        # Invoked with the processor lock held. Must not take that lock again.
        self._on_pending: Any | None = None
        if self.store_samples:
            os.makedirs(self.sample_root, exist_ok=True)

    @classmethod
    def from_config(
        cls,
        writer: SimpleHDF5Writer | StreamingHDF5Writer | RollingHDF5Writer,
        *,
        sample_root: str,
        delete_method: str = DEFAULT_DELETE_METHOD,
        archiver_config: Mapping[str, Any] | None = None,
    ) -> ArchiveProcessor:
        """Build a processor from the normalized EnvReqs.V2.archiver config map."""
        cfg = dict(ARCHIVER_DEFAULTS)
        if isinstance(archiver_config, Mapping):
            cfg.update(archiver_config)
        return cls(
            writer,
            sample_root=sample_root,
            delete_method=delete_method,
            strategy=str(cfg.get("strategy", "move")),
            delete_after_archive=bool(cfg.get("delete_after_archive", True)),
            batch_size=int(cfg.get("batch_size", 1)),
            flush_interval_sec=float(cfg.get("flush_interval_sec", 1.0)),
            store_samples=bool(cfg.get("store_samples", True)),
        )

    def has_pending(self) -> bool:
        """Return True when a partial batch is waiting to flush."""
        with self._lock:
            return bool(self._batch)

    def _notify_pending_locked(self) -> None:
        callback = self._on_pending
        if callback is None:
            return
        callback(len(self._batch))

    def _flush_due_locked(self) -> bool:
        """Flush a non-empty batch when either persistence threshold is reached."""
        return bool(self._batch) and (
            len(self._batch) >= self.batch_size
            or time.monotonic() - self._last_flush >= self.flush_interval_sec
        )

    def ingest(self, result: Mapping[str, Any]) -> int:
        """Queue one archive payload; persist at the batch or time threshold."""
        with self._lock:
            self._batch.append(dict(result))
            self._notify_pending_locked()
            if self._flush_due_locked():
                return self._flush_batch_locked()
            return 0

    def flush_batch(self, *, force: bool = True) -> int:
        """Persist queued payloads; shutdown/manual drains may force a tail batch."""
        with self._lock:
            return self._flush_batch_locked(force=force)

    def take_last_flushed(self) -> list[dict[str, Any]]:
        """Return and clear payloads successfully written by the last flush."""
        with self._lock:
            items = list(self._last_flushed)
            self._last_flushed.clear()
            return items

    def _flush_batch_locked(self, *, force: bool = False) -> int:
        self._last_flushed = []
        if not self._batch:
            self._last_flush = time.monotonic()
            self._notify_pending_locked()
            return 0
        if not force and not self._flush_due_locked():
            self._notify_pending_locked()
            return 0

        self._notify_pending_locked()
        batched_writer = isinstance(self.writer, (StreamingHDF5Writer, RollingHDF5Writer))
        previous_records_written = self.records_written
        if batched_writer:
            self.writer.begin_batch()
        written = 0
        try:
            for result in self._batch:
                if self._archive_one(result):
                    written += 1
                    self._last_flushed.append(dict(result))
            if batched_writer:
                self.writer.commit_batch()
        except BaseException:
            if batched_writer:
                self.writer.abort_batch()
            self.records_written = previous_records_written
            self._last_flushed = []
            self._notify_pending_locked()
            raise
        self._batch.clear()
        self._notify_pending_locked()
        self._last_flush = time.monotonic()
        return written

    def _archive_one(self, result: Mapping[str, Any]) -> bool:
        uuid = str(result.get("uuid", "")).strip()
        if not uuid:
            return False
        sample_index = self._sample_index(result)

        # A replayed CSV may contain metadata from another run. Only this
        # attempt can supply the row identity, status and stored products.
        observables = result.get("observables")
        record = dict(observables) if isinstance(observables, Mapping) else {}
        record["uuid"] = uuid
        record["status"] = str(result.get("status") or "Completed")
        if sample_index is not None:
            record["sample_index"] = sample_index
        else:
            record.pop("sample_index", None)
        record.pop("product_list", None)
        record.pop("bucket_dir", None)
        record.pop("bucket_id", None)
        if self.store_samples and result.get("store_samples", True):
            self._archive_products(result, uuid, record)
        self.writer.add_record(record)
        self.records_written += 1
        return True

    def _archive_products(self, result, uuid, record):
        staging_path = str(result.get("staging_path") or "").strip()
        save_dir = str(result.get("save_dir") or "").strip()
        bucket_dir = str(result.get("bucket_dir") or "").strip()
        # Prefer the Worker-final path (SAMPLE/<bucket>/<uuid> under direct handoff).
        destination = ""
        if save_dir and os.path.isdir(save_dir):
            destination = save_dir
        elif bucket_dir:
            candidate = os.path.join(bucket_dir, uuid)
            if os.path.isdir(candidate):
                destination = candidate
        if not destination:
            destination = os.path.join(self.sample_root, uuid)

        if staging_path and os.path.isdir(staging_path) and not os.path.isdir(destination):
            # Legacy staging hop: move into SAMPLE/<uuid>/ (or keep under bucket if set).
            if bucket_dir:
                os.makedirs(bucket_dir, exist_ok=True)
                destination = archive_staging_to_sample(
                    staging_path,
                    bucket_dir,
                    uuid,
                    strategy=self.strategy,
                )
            else:
                destination = archive_staging_to_sample(
                    staging_path,
                    self.sample_root,
                    uuid,
                    strategy=self.strategy,
                )
            if self.delete_after_archive and os.path.lexists(staging_path):
                delete_paths([staging_path], method=self.delete_method, missing_ok=True)

        if result.get("observables"):
            if destination and os.path.isdir(destination):
                record["product_list"] = list_product_names(destination)
            if bucket_dir:
                record["bucket_dir"] = bucket_dir
            if result.get("bucket_id") is not None:
                record["bucket_id"] = result["bucket_id"]

    @staticmethod
    def _sample_index(result: Mapping[str, Any]) -> int | None:
        raw = result.get("sample_index")
        try:
            value = int(raw) if raw is not None else -1
        except (TypeError, ValueError):
            return None
        return value if value >= 0 else None

    def persistence_state(self) -> dict[str, Any]:
        return {"records_written": int(self.records_written)}



class SimpleArchiver:
    """Persist result rows and pack sealed SAMPLE buckets on separate threads."""

    def __init__(
        self,
        redis_queue: RedisQueue,
        db_path: str,
        *,
        sample_root: str,
        poll_timeout: float = 1.0,
        delete_method: str = DEFAULT_DELETE_METHOD,
        archiver_config: Mapping[str, Any] | None = None,
        scan_name: str | None = None,
        logger: Any | None = None,
        pending_batch: Any | None = None,
        cancel_packing: Any | None = None,
        pack_progress: Any | None = None,
        skip_final_packing: Any | None = None,
    ) -> None:
        self.redis = redis_queue
        # Process mode publishes the in-memory batch length so the parent stall
        # check can see rows that Redis has already popped.
        self._pending_published = pending_batch
        self.scan_name = str(scan_name or "scan").strip() or "scan"
        self.sample_root = os.path.abspath(str(sample_root))
        self.poll_timeout = max(0.05, float(poll_timeout))
        cfg = dict(ARCHIVER_DEFAULTS)
        if isinstance(archiver_config, Mapping):
            cfg.update(archiver_config)
        self._delivery = None
        self._delivery_failed = False
        self._budget_owner = cfg.get("control_lock_owner") if cfg.get("_archive_budget") else None
        self._wire_bytes = 0
        self._pull = self.redis.pull_result
        if self._budget_owner:
            from functools import partial
            self._pull = partial(self.redis.pull_result, charge=self._charge)
        if cfg.get("_managed_archive"):
            from jarvishep2.management.delivery import Delivery
            # In thread mode bucket packers and the sampler share a Python
            # interpreter. Match the original one-at-a-time read when packing
            # locally. A separate process can prefetch bounded FIFO groups.
            local_pack = (cfg.get("mode") == "thread" and cfg.get("store_samples")
                          and cfg.get("pack_buckets"))
            self._delivery = Delivery(
                self.redis, self.scan_name, *cfg["_managed_archive"],
                prefetch=1 if local_pack else 64, index=cfg["_archive_index"],
                publish=bool(cfg.get("publish_uuid_receipts", True)),
            )
            self._pull = self._delivery.pull
        self._journal = None
        if cfg.get("_bucket_journal"):
            from jarvishep2.io.bucket_journal import BucketJournal
            self._journal = BucketJournal(self.redis, cfg)
        self._publish_uuid_receipts = bool(cfg.get("publish_uuid_receipts", True))
        self.pack_buckets = bool(cfg.get("pack_buckets", True)) and bool(cfg.get("store_samples", True))
        self._pack_owner = uuid4().hex if cfg.get("archive_backpressure") and self.pack_buckets else None
        self.buckets_packed = 0
        # Own logger identity: ``·•· Jarvis-HEP.Archiver`` (pack / drain / lifecycle).
        self._logger = logger or get_jarvis_logger("archiver")
        # Always allow one-shot recovery of SWMR flags / stale OS file locks.
        # Resume bootstrap also runs prepare_hdf5_database_for_writer; this is
        # the last line of defence inside the Archiver process itself.
        from jarvishep2.io.database import prepare_hdf5_database_for_writer

        try:
            prepare_hdf5_database_for_writer(
                db_path,
                logger=self._logger,
                scan_name=self.scan_name,
                probe_append=True,
                # Parent Control may still appear in lsof briefly; do not kill it.
                allow_holder_pids=[os.getppid()] if os.getppid() > 1 else None,
            )
        except Exception as exc:
            # RollingHDF5Writer(recover_stale=True) will retry; log for visibility.
            self._logger.warning("Archiver pre-open HDF5 prepare: %s", exc)
        writer = RollingHDF5Writer(
            db_path,
            max_bytes=int(cfg.get("max_hdf5_bytes", ARCHIVER_DEFAULTS["max_hdf5_bytes"])),
            logger=self._logger,
            recover_stale=True,
        )
        if self._delivery:
            writer.before_commit = self._delivery.prepare
        self.processor = ArchiveProcessor.from_config(
            writer,
            sample_root=sample_root,
            delete_method=delete_method,
            archiver_config=archiver_config,
        )
        self.processor._on_pending = self._on_pending_count
        self._stop_event = threading.Event()
        self._thread: threading.Thread | None = None
        self._pack_finish = threading.Event()
        self.skip_final_packing = (skip_final_packing if skip_final_packing is not None
                                   else get_spawn_context().RawValue("b", False))
        self._pack_cancel = cancel_packing if cancel_packing is not None else threading.Event()
        self._pack_threads: list[threading.Thread] = []
        self._pack_stats_lock = threading.Lock()
        self._pack_level = int(cfg.get("compress_level", SAMPLE_DIRECTORY_DEFAULTS["compress_level"]))
        self._pack_progress = 0.0
        # Process mode lets the parent see that final packing still advances.
        self._pack_progress_published = pack_progress
        self._manifest_jsonl = archive_manifest_path(self.sample_root)
        # DATABASE / samples.hdf5 row counter → separate DataRecorder sink.
        self._datarecorder_logger = get_jarvis_logger("datarecorder")
        self._last_progress_written = -1
        self._progress_interval = DATARECORDER_PROGRESS_INTERVAL

    @property
    def records_written(self) -> int:
        return self.processor.records_written

    def persistence_busy(self) -> bool:
        """True when a popped batch is buffered or a flush holds the writer lock.

        ``records_written`` does not move until the batch is committed.
        Callers waiting on that counter must not treat this window as a dead
        Archiver.
        """
        thread = self._thread
        if thread is None or not thread.is_alive():
            return False
        lock = self.processor._lock
        if not lock.acquire(blocking=False):
            return True
        try:
            return bool(self.processor._batch)
        finally:
            lock.release()

    def _on_pending_count(self, pending: int) -> None:
        """Publish batch length. Runs under the processor lock."""
        counter = self._pending_published
        if counter is None:
            return
        with counter.get_lock():
            counter.value = int(pending)

    def _publish_pending(self) -> None:
        counter = self._pending_published
        if counter is None:
            return
        lock = self.processor._lock
        if not lock.acquire(blocking=False):
            return
        try:
            pending = len(self.processor._batch)
        finally:
            lock.release()
        with counter.get_lock():
            counter.value = int(pending)

    def persistence_state(self) -> dict[str, Any]:
        state = self.processor.persistence_state()
        state["buckets_packed"] = int(self.buckets_packed)
        return state

    def start(self) -> None:
        if self._thread is not None and self._thread.is_alive():
            return
        self._stop_event.clear()
        self._thread = threading.Thread(
            target=self._run_loop,
            name="Jarvis-SimpleArchiver",
            daemon=True,
        )
        self._thread.start()
        if self.pack_buckets:
            self._pack_finish.clear()
            count = min(_PACK_WORKERS, os.cpu_count() or 1)
            if self._pack_owner is not None:
                self.redis._pack_transition("start", self._pack_owner, arg=count)
            for index in range(count):
                packer = threading.Thread(
                    target=self._run_bucket_packer,
                    name=f"Jarvis-SampleBucketPacker-{index + 1}",
                    daemon=True,
                )
                self._pack_threads.append(packer)
                packer.start()
        _log_archiver_kv(
            self._logger,
            "loop started",
            [
                ("sample_root", _short_path(self.sample_root) or self.sample_root),
                ("pack_buckets", self.pack_buckets),
            ],
            level="debug",
        )

    def _charge(self, size):
        self._wire_bytes += size

    def _note_last_flushed(self) -> None:
        """Post receipts for the batch just written (may enqueue pack)."""
        flushed = self.processor.take_last_flushed()
        # ArchiveProcessor returns only after HDF5 commit_batch completed its
        # flush + fsync.  Post receipts after durability, never before it.
        # The consumer that waits on a UUID removes its receipt.
        if self._delivery is not None:
            self._delivery.commit(flushed, publish=self._publish_uuid_receipts)
            if self._journal:
                self._journal.drain()
            return
        if self._publish_uuid_receipts:
            self.redis.add_archived_uuids(
                self.scan_name,
                [str(item.get("uuid") or "").strip() for item in flushed],
            )
        if self._budget_owner:
            from jarvishep2.queue.archive_budget import release_batch
            release_batch(self.redis.r, self._budget_owner, len(flushed), self._wire_bytes)
            self._wire_bytes = 0
        counts = Counter(
            str(item["bucket_id"]) for item in flushed if item.get("bucket_id") is not None
        )
        for bucket_id, count in counts.items():
            try:
                self.redis.note_sample_archived(bucket_id, count=count)
            except Exception as exc:
                try:
                    self._logger.warning(
                        "note_sample_archived failed for bucket %s -> %s",
                        bucket_id,
                        exc,
                    )
                except Exception:
                    pass

        if self._journal:
            self._journal.drain()

    def _maybe_log_progress(self, *, force: bool = False) -> None:
        written = int(self.records_written)
        if not force and written == self._last_progress_written:
            return
        if (
            not force
            and written > 0
            and written - self._last_progress_written < self._progress_interval
        ):
            return
        self._last_progress_written = written
        # HDF5 / DATABASE flush progress — not pack lifecycle (that stays on Archiver).
        _log_archiver_kv(
            self._datarecorder_logger,
            "DATABASE progress",
            [
                ("rows written", _fmt_int(written)),
                ("buckets packed", _fmt_int(self.buckets_packed)),
            ],
        )

    def _ingest_result(self, result: Mapping[str, Any]) -> int:
        marker = str(result.get(ARCHIVE_MARKER_FIELD) or "").strip()
        if marker:
            # The queue is FIFO: every result pushed before the marker is in
            # this batch or an earlier one. Its receipt follows their fsync.
            written = self._flush_and_note(force=True)
            if self._delivery is None:
                self.redis.add_archived_uuids(self.scan_name, [marker])
            else:
                from jarvishep2.runtime.checkpoint_store import PREFIX
                if marker.startswith(PREFIX + self._delivery.args[1] + ":"):
                    high = self.processor.writer.seal_checkpoint()
                    self._delivery.commit([], marker=marker, publish=False)
                    self.redis.r.set(marker, high, ex=600)
                else:
                    self._delivery.commit([], marker=marker)
            return written
        try:
            written = self.processor.ingest(result)
            if written:
                self._note_last_flushed()
                self._maybe_log_progress()
            return written
        finally:
            self._publish_pending()

    def _flush_and_note(self, *, force: bool = False) -> int:
        try:
            written = self.processor.flush_batch(force=force)
            if written:
                self._note_last_flushed()
                self._maybe_log_progress()
            return written
        finally:
            self._publish_pending()

    def _run_bucket_packer(self) -> None:
        """Pack buckets after their result rows are durable and Workers are done."""
        while not self._pack_cancel.is_set():
            finishing = self._pack_finish.is_set()
            try:
                if self._pack_owner is None:
                    ready = self.redis.pull_ready_bucket(timeout=0 if finishing else _PACK_POLL_SEC)
                else:
                    ready = self.redis.pull_ready_bucket(owner=self._pack_owner)
            except Exception as exc:
                self._logger.warning("SAMPLE bucket queue unavailable -> %s", exc)
                return
            if ready is None:
                if finishing:
                    return
                if self._pack_owner is not None:
                    self._pack_finish.wait(_PACK_POLL_SEC)
                continue
            if not ready.get("pack", True):
                continue
            bucket_dir = str(ready.get("bucket_dir") or "")
            bucket_id = ready.get("bucket_id")
            sample_root = str(ready.get("sample_root") or self.sample_root)
            if not bucket_dir:
                continue
            archive = None
            kept = False
            observed_success = False
            self._pack_progress = time.monotonic()
            next_progress = self._pack_progress + 1

            def cancelled() -> bool:
                nonlocal next_progress
                now = self._pack_progress = time.monotonic()
                if self._pack_owner is not None and now >= next_progress:
                    next_progress = now + 1
                    try:
                        self.redis._pack_transition("progress", self._pack_owner, str(bucket_id))
                    except Exception:
                        # Pressure telemetry must not interrupt writing a tar.
                        pass
                return self._pack_cancel.is_set() or (
                    self.skip_final_packing.value and self._pack_finish.is_set()
                )

            try:
                self._logger.info("Packing SAMPLE bucket %s", _short_path(bucket_dir))
                if self.skip_final_packing.value and self._pack_finish.is_set():
                    raise InterruptedError
                archive = pack_bucket_dir(
                    bucket_dir,
                    sample_root=sample_root,
                    manifest_jsonl_path=self._manifest_jsonl,
                    prune=True,
                    cancelled=cancelled,
                    compress_level=self._pack_level,
                )
                if archive is None:
                    continue
                observed_success = self._pack_owner is not None and not os.path.exists(bucket_dir)
                if bucket_id is not None and self._pack_owner is None:
                    self.redis.mark_bucket_packed(bucket_id)
                with self._pack_stats_lock:
                    self.buckets_packed += 1
                    total_packed = self.buckets_packed
                _log_archiver_kv(
                    self._logger,
                    "SAMPLE bucket packed",
                    [
                        ("bucket id", bucket_id),
                        (
                            "path",
                            _short_path(bucket_dir, sample_root=sample_root),
                        ),
                        ("total packed", _fmt_int(total_packed)),
                    ],
                    level="debug",
                )
            except Exception as exc:
                if isinstance(exc, InterruptedError) and self._pack_cancel.is_set():
                    self._logger.info("SAMPLE bucket left unpacked -> %s", _short_path(bucket_dir))
                    return
                if isinstance(exc, InterruptedError) and self.skip_final_packing.value and self._pack_finish.is_set():
                    # A user skip still owes the same product and row checks.
                    kept = True
                    continue
                # Leave packing flag set; operator can inspect / re-seal later.
                _log_archiver_kv(
                    self._logger,
                    "SAMPLE bucket pack failed",
                    [
                        ("bucket id", bucket_id),
                        (
                            "path",
                            _short_path(bucket_dir, sample_root=sample_root),
                        ),
                        ("error", exc),
                    ],
                    level="warning",
                )
            finally:
                if self._pack_owner is not None:
                    try:
                        self.redis._pack_transition(
                            "skip" if kept else "finish", self._pack_owner, str(bucket_id), int(observed_success)
                        )
                    except Exception as exc:
                        self._logger.warning("SAMPLE bucket pressure update failed -> %s", exc)

                if self._journal and (archive is not None or kept):
                    try:
                        self._journal.retire(bucket_id, archive, kept=kept)
                    except Exception as exc:
                        self._journal.error = exc
                        return

    def _finish_bucket_packing(self, *, drain: bool, interrupted: bool = False) -> None:
        if not self._pack_threads:
            return

        def join_packers(timeout: float, *, cancelling: bool = False) -> list[threading.Thread]:
            since = time.monotonic()
            next_notice = since + 1.0
            while alive := [packer for packer in self._pack_threads if packer.is_alive()]:
                now = time.monotonic()
                if not cancelling:
                    if self._pack_cancel.is_set() or (parent is not None and not parent.is_alive()):
                        break
                    if not interrupted:
                        since = max(since, self._pack_progress)
                        if self._pack_progress_published is not None:
                            self._pack_progress_published.value = since
                    if now >= next_notice:
                        self._logger.info(
                            "Final SAMPLE packing in progress (%d buckets packed). "
                            "Ctrl+C skips remaining compression and keeps the unpacked directories.",
                            self.buckets_packed, extra={"screen": True},
                        )
                        next_notice = now + 30.0
                left = since + timeout - now
                if left <= 0:
                    break
                alive[0].join(timeout=min(_PACK_POLL_SEC, left))
            return alive

        parent = parent_process()

        self._pack_finish.set()
        if not drain:
            self._pack_cancel.set()
        if not self._pack_cancel.is_set():
            self._pack_threads = join_packers(
                _PACK_INTERRUPT_TIMEOUT_SEC if interrupted else _PACK_STALL_TIMEOUT_SEC
            )
            if self._pack_threads and not self._pack_cancel.is_set():
                self._logger.warning(
                    "SAMPLE bucket packing stopped (%s); leaving remaining directories unpacked",
                    "scan interrupted" if interrupted else
                    "control process exited" if parent is not None and not parent.is_alive() else
                    f"no progress for {_PACK_STALL_TIMEOUT_SEC:g}s",
                )
                self._pack_cancel.set()
        self._pack_threads = join_packers(1.0, cancelling=True)
        if drain and self.skip_final_packing.value:
            self._logger.info("Remaining SAMPLE directories kept unpacked.", extra={"screen": True})

    def _run_loop(self) -> None:
        # Thread shares the control process title; only Process-mode Archiver
        # renames the OS process. Keep this loop name for debugger visibility.
        try:
            self._run_loop_body()
        except Exception as exc:
            self._delivery_failed = self._delivery is not None
            self._logger.error(
                "Archiver meets error when archiving results -> %s", exc, exc_info=True
            )
            raise

    def _run_loop_body(self) -> None:
        timeout = max(1, int(round(self.poll_timeout)))
        while not self._stop_event.is_set():
            result = self._pull(timeout=timeout)
            if result is None:
                if self.processor.has_pending():
                    # Once the archive queue has been idle for one poll, no
                    # buffered result remains to complete this batch.  Commit
                    # the tail now: synchronous callers must not report an
                    # archive stall merely because their final batch is below
                    # ``batch_size`` and has a long flush interval configured.
                    self._flush_and_note(force=True)
                continue
            self._ingest_result(result)

    def drain(self, *, idle_timeout: float = 2.0) -> int:
        """Drain synchronously. Zero idle timeout requires quiescent producers."""
        timeout = max(1, int(round(self.poll_timeout)))
        wait_for_late_results = idle_timeout > 0
        idle_deadline = time.monotonic() + max(0.1, float(idle_timeout))
        drained = 0
        while not wait_for_late_results or time.monotonic() < idle_deadline:
            result = self._pull(timeout=timeout, block=wait_for_late_results)
            if result is None:
                if not wait_for_late_results:
                    break
                drained += self._flush_and_note(force=True)
                continue
            idle_deadline = time.monotonic() + max(0.1, float(idle_timeout))
            drained += self._ingest_result(result)
        drained += self._flush_and_note(force=True)
        self._maybe_log_progress(force=True)
        _log_archiver_kv(
            self._logger,
            "drain complete",
            [
                ("flushed this drain", _fmt_int(drained)),
                ("rows written (total)", _fmt_int(self.records_written)),
                ("buckets packed (total)", _fmt_int(self.buckets_packed)),
            ],
            level="debug",
        )
        return drained

    def cleanup_staging(self, paths: list[str] | tuple[str, ...]) -> None:
        """Delete archived staging directories using the configured backend."""
        delete_paths(list(paths), method=self.processor.delete_method, missing_ok=True)

    def is_alive(self) -> bool:
        return self._thread is not None and self._thread.is_alive()

    def stop(
        self, *, wait: bool = True, drain: bool = True, producers_stopped: bool = False,
        interrupted: bool = False,
    ) -> bool:
        """Return true only after the loop and writer have both closed."""
        self._stop_event.set()
        if not drain:
            self._pack_cancel.set()
        thread = self._thread
        if thread is not None and wait:
            thread.join(timeout=5.0)
        if thread is not None and thread.is_alive():
            return False
        self._thread = None
        try:
            try:
                if self._delivery_failed:
                    raise RuntimeError("archive writer failed with uncertain delivery")
                if drain:
                    self.drain(idle_timeout=0 if producers_stopped else 2.0)
            finally:
                self.processor.writer.close()
        except BaseException:
            self._pack_cancel.set()
            raise
        finally:
            self._finish_bucket_packing(drain=drain, interrupted=interrupted)
            if drain and self._journal:
                self._journal.drain()
        _log_archiver_kv(
            self._logger,
            "stopped",
            [
                ("rows written", _fmt_int(self.records_written)),
                ("buckets packed", _fmt_int(self.buckets_packed)),
            ],
        )
        return True


class ArchiverProcess(Process):
    """Spawned Archiver process for Layer-2 persistence (WP-D4.1)."""

    def __init__(
        self,
        redis_config: Mapping[str, Any],
        *,
        db_path: str,
        sample_root: str,
        delete_method: str = DEFAULT_DELETE_METHOD,
        archiver_config: Mapping[str, Any] | None = None,
        poll_timeout: float = 1.0,
        name: str = "Jarvis-Archiver",
        scan_name: str | None = None,
        log_dir: str | None = None,
        log_path: str | None = None,
    ) -> None:
        super().__init__(name=name, daemon=False)
        self.redis_config = dict(redis_config)
        self.db_path = str(db_path)
        self.sample_root = str(sample_root)
        self.delete_method = str(delete_method)
        self.archiver_config = dict(archiver_config or {})
        self.poll_timeout = max(0.05, float(poll_timeout))
        self.scan_name = str(scan_name or "").strip()
        self.log_dir = str(log_dir or "").strip() or None
        self.log_path = str(log_path or "").strip() or None
        self._stop_event = get_spawn_context().Event()
        self._producers_stopped = get_spawn_context().Event()
        self._cancel_packing = get_spawn_context().Event()
        self.skip_final_packing = get_spawn_context().RawValue("b", False)
        self._interrupted = get_spawn_context().Event()
        self._pack_progress = get_spawn_context().Value("d", 0.0, lock=False)
        self.records_written = get_spawn_context().Value("i", 0)
        self.pending_batch = get_spawn_context().Value("i", 0)
        # 1 while the child archive loop is the one publishing pending_batch.
        self._loop_alive = get_spawn_context().Value("i", 0)

    def run(self) -> None:
        # Terminal Ctrl+C reaches the entire foreground group. The controller
        # stops producers first, then asks this child to flush and close.
        signal.signal(signal.SIGINT, signal.SIG_IGN)
        from jarvishep2.logging import get_jarvis_logger, setup_jarvis_logging
        from jarvishep2.proc_title import archiver_title, set_process_title

        set_process_title(archiver_title(scan_name=self.scan_name or None))
        # Child process: own logging sinks (do not share control QueueListener).
        # Optional logging policy stamped from control (same CLI as Workers).
        silence = bool(self.archiver_config.get("log_silence", False))
        console_level = str(self.archiver_config.get("console_level") or "WARNING")
        setup_kwargs: dict[str, Any] = {
            "role": "archiver",
            "component": "archiver",
            "console": not silence,
            "console_level": console_level,
            "silence": silence,
            "use_queue": True,
        }
        # Prefer scan multi-sink (archiver.log + datarecorder.log). Only force a
        # single log_path when no scan logs dir is available.
        if self.log_dir:
            setup_kwargs["scan_logs_dir"] = self.log_dir
            setup_kwargs["multi_sink"] = True
        elif self.log_path:
            setup_kwargs["log_path"] = self.log_path
        setup_jarvis_logging(**setup_kwargs)
        logger = get_jarvis_logger("archiver")
        _log_archiver_kv(
            logger,
            "process started",
            [
                ("pid", os.getpid()),
                ("scan", self.scan_name or "?"),
                ("sample_root", _short_path(self.sample_root) or self.sample_root),
                ("database", _short_path(self.db_path) or self.db_path),
            ],
        )

        redis = RedisQueue(self.redis_config)
        redis.connect()
        archiver = SimpleArchiver(
            redis,
            self.db_path,
            sample_root=self.sample_root,
            poll_timeout=self.poll_timeout,
            delete_method=self.delete_method,
            archiver_config=self.archiver_config,
            scan_name=self.scan_name,
            logger=logger,
            pending_batch=self.pending_batch,
            cancel_packing=self._cancel_packing,
            pack_progress=self._pack_progress,
            skip_final_packing=self.skip_final_packing,
        )
        archiver.start()
        self._set_loop_alive(True)
        expected_owner = str(self.archiver_config.get("control_lock_owner") or "").strip()
        next_lease_check = 0.0
        missing_since: float | None = None
        lost_control = False
        grace_sec = control_lock_missing_grace_sec()

        def _publish_archiver_board() -> None:
            try:
                pgid = os.getpgid(os.getpid())
            except OSError:
                pgid = ""
            redis.publish_proc_board(
                "archiver",
                ttl_sec=ARCHIVER_BOARD_TTL_SEC,
                role="archiver",
                status="running",
                pid=os.getpid(),
                pgid=pgid,
                host=os.uname().nodename,
                owner=expected_owner,
                records_written=int(archiver.records_written),
                last_bucket_packed=int(getattr(archiver, "buckets_packed", 0) or 0),
                db_path=os.path.basename(self.db_path),
                scan_name=self.scan_name or "",
                ts=time.time(),
            )

        _publish_archiver_board()
        while not self._stop_event.is_set():
            time.sleep(0.1)
            if self._stop_event.is_set():
                break
            thread = archiver._thread
            if thread is None or not thread.is_alive():
                logger.warning(
                    "Archiver loop exited before stop; draining any buffered batch"
                )
                break
            with self.records_written.get_lock():
                self.records_written.value = int(archiver.records_written)
            now = time.monotonic()
            if expected_owner and now >= next_lease_check:
                status = classify_control_lock(
                    redis.get_control_lock_owner(), expected_owner
                )
                decision, missing_since = next_control_lock_watch(
                    status,
                    missing_since=missing_since,
                    now=now,
                    grace_sec=grace_sec,
                )
                lost_control = decision in ("shutdown_stolen", "shutdown_missing")
                if decision == "shutdown_stolen":
                    logger.warning(
                        "control lock stolen by %r (expected %r); "
                        "Archiver is shutting down",
                        redis.get_control_lock_owner(),
                        expected_owner,
                    )
                    break
                if decision == "shutdown_missing":
                    elapsed = (
                        now - missing_since if missing_since is not None else grace_sec
                    )
                    logger.warning(
                        "control lock missing for %.0fs (grace=%.0fs); "
                        "Archiver is shutting down",
                        elapsed,
                        grace_sec,
                    )
                    break
                _publish_archiver_board()
                next_lease_check = now + 1.0
            elif now >= next_lease_check:
                _publish_archiver_board()
                next_lease_check = now + 1.0
        finalization_error: Exception | None = None
        try:
            if archiver.stop(
                wait=True, producers_stopped=self._producers_stopped.is_set(),
                interrupted=lost_control or self._interrupted.is_set(),
            ) is False:
                raise TimeoutError("Archiver thread did not stop; writer remains open")
        except Exception as exc:
            finalization_error = exc
        finally:
            self._set_loop_alive(False)
            with self.records_written.get_lock():
                self.records_written.value = int(archiver.records_written)
            redis.close()
        if finalization_error is not None:
            # The parent must not interpret a failed drain/close as clean exit.
            raise RuntimeError(f"Archiver finalization failed: {finalization_error}") from finalization_error
        logger.debug("Archiver process exiting pid=%s records_written=%s", os.getpid(),
                     int(self.records_written.value))

    def _set_loop_alive(self, alive: bool) -> None:
        with self._loop_alive.get_lock():
            self._loop_alive.value = 1 if alive else 0

    def persistence_busy(self) -> bool:
        """True when the child still holds a popped batch that is not durable yet."""
        try:
            if not self.is_alive():
                return False
            if int(self._loop_alive.value) == 0:
                return False
            return int(self.pending_batch.value) > 0
        except Exception:
            return False

    def drain(self, *, idle_timeout: float = 2.0) -> int:
        """Best-effort: process mode drains on stop; expose no-op for core finalize."""
        # Active draining happens inside the child SimpleArchiver before exit.
        _ = idle_timeout
        try:
            return int(self.records_written.value)  # type: ignore[attr-defined]
        except Exception:
            return 0

    def persistence_state(self) -> dict[str, Any]:
        return {"records_written": int(self.drain())}

    def stop(
        self, *, wait: bool = True, timeout: float = 5.0, drain: bool = True,
        producers_stopped: bool = False, interrupted: bool = False,
    ) -> bool:
        """Stop the child Archiver.

        The child always drains result rows before closing its writer.
        ``drain=False`` stops SAMPLE packing promptly. ``interrupted`` gives it
        a short budget. Otherwise *timeout* restarts while packing progresses.
        """
        if not drain:
            self._cancel_packing.set()
        if producers_stopped:
            self._producers_stopped.set()
        if interrupted:
            self._interrupted.set()
        self._stop_event.set()
        if wait:
            limit = max(0.1, float(timeout))
            deadline = time.monotonic() + limit
            seen = self._pack_progress.value
            try:
                while self.is_alive() and (left := deadline - time.monotonic()) > 0:
                    self.join(timeout=min(_PACK_POLL_SEC, left))
                    if self._pack_progress.value != seen:
                        seen = self._pack_progress.value
                        # The child reports a stall itself; let it exit first.
                        deadline = time.monotonic() + _PACK_STALL_TIMEOUT_SEC + limit
            except BaseException:
                # Ctrl+C while waiting: do not leave a long packing job behind.
                self._cancel_packing.set()
                raise
        return not self.is_alive()


__all__ = ["ArchiveProcessor", "ArchiverProcess", "SimpleArchiver"]
