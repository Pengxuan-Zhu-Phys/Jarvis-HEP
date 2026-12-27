#!/usr/bin/env python3
"""WP-D4.1 Worker staging mv + Archiver handoff tests."""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
import threading
import time
import unittest
from unittest import mock

import h5py
import numpy as np

from jarvishep2.archive_handoff import move_tree, stage_sample_dir
from jarvishep2.archiver import ArchiveProcessor, ArchiverProcess, SimpleArchiver
from jarvishep2.core import Jarvis2Core
from jarvishep2.database import (
    RollingHDF5Writer,
    SimpleHDF5Writer,
    StreamingHDF5Writer,
    read_persisted_outcome_counts,
    read_persisted_uuids,
    recover_stale_hdf5_write_flag,
)
from jarvishep2.factory import TaskFactory
from jarvishep2.redis_queue import make_fakeredis_queue

from test_worker_calculator import (
    EGGBOX_CALC_MODULE,
    FIXTURES,
    _load_csv_points,
    _normalize_database_records,
    _sample_tree_file_sets,
    _start_tcp_fakeredis,
    _worker_config,
)


def _make_dirty_swmr_hdf5(db_path: str, *, records: list[dict] | None = None) -> None:
    """Create a samples.hdf5 with a stale write/SWMR superblock flag (no h5clear)."""
    parent = os.path.dirname(db_path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    rows = records if records is not None else [{"uuid": "u-seed", "x": 1.0}]
    with h5py.File(db_path, "a", libver="latest") as handle:
        payload = np.array(
            [json.dumps(row, ensure_ascii=False) for row in rows],
            dtype=h5py.string_dtype(encoding="utf-8"),
        )
        handle.create_dataset("records", data=payload, maxshape=(None,))
        handle.attrs["schema_version"] = 1
    # Leave the write consistency flag set by hard-exiting a SWMR writer.
    script = (
        "import h5py, os\n"
        f"f = h5py.File({db_path!r}, 'a', libver='latest')\n"
        "f.flush()\n"
        "f.swmr_mode = True\n"
        "os._exit(0)\n"
    )
    completed = subprocess.run(
        [os.environ.get("PYTHON", "python3"), "-c", script],
        check=False,
    )
    if completed.returncode != 0:
        raise RuntimeError(f"failed to dirty SWMR flag on {db_path}")


class ArchiveHandoffUnitTests(unittest.TestCase):
    def test_resume_probe_uses_write_access_before_clearing_stale_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "samples.hdf5")
            open(db_path, "wb").close()
            with (
                mock.patch(
                    "jarvishep2.database.h5py.File",
                    side_effect=OSError("file is already open for write/SWMR write"),
                ) as open_hdf5,
                mock.patch("jarvishep2.database._clear_stale_swmr_write_flag") as clear,
            ):
                # prepare retries after clear; allow a successful second open.
                open_hdf5.side_effect = [
                    OSError("file is already open for write/SWMR write"),
                    mock.MagicMock(),
                ]
                clear.return_value = "swmr_flag_rewrite"
                self.assertTrue(recover_stale_hdf5_write_flag(db_path))
            clear.assert_called_once_with(db_path)

    def test_prepare_recovers_os_file_lock_via_inode_replace(self) -> None:
        from jarvishep2.database import prepare_hdf5_database_for_writer

        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "samples.hdf5")
            # Real minimal HDF5 so copy/replace keeps a valid file.
            with h5py.File(db_path, "a", libver="latest") as handle:
                handle.create_dataset("records", data=[], maxshape=(None,))
            lock_err = BlockingIOError(
                35, "Unable to synchronously open file (unable to lock file)"
            )
            # First probe fails with lock; after inode replace, probe succeeds.
            real_file = h5py.File
            calls = {"n": 0}

            def _open(path, mode="r", **kwargs):
                calls["n"] += 1
                if calls["n"] == 1:
                    raise lock_err
                return real_file(path, mode, **kwargs)

            with (
                mock.patch("jarvishep2.database.h5py.File", side_effect=_open),
                mock.patch("jarvishep2.database._list_file_holder_pids", return_value=[]),
                mock.patch(
                    "jarvishep2.database._clear_stale_swmr_write_flag",
                    side_effect=RuntimeError("pure-python clear not needed for lock test"),
                ),
            ):
                actions = prepare_hdf5_database_for_writer(db_path, retries=3)
            self.assertIn("inode_replace_break_lock", actions)
            # File still openable for real.
            with real_file(db_path, "a", libver="latest"):
                pass

    def test_pure_python_clears_stale_swmr_flag_without_h5clear(self) -> None:
        """Resume recovery rewrites superblock in pure h5py — no external h5clear."""
        from jarvishep2.database import (
            _clear_stale_swmr_write_flag_python,
            _needs_swmr_status_flag_clear,
            prepare_hdf5_database_for_writer,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "samples.hdf5")
            _make_dirty_swmr_hdf5(
                db_path, records=[{"uuid": "u-keep", "x": 3.14, "LogL": -1.0}]
            )
            # Dirty flag must block normal append open.
            with self.assertRaises(OSError):
                with h5py.File(db_path, "a", libver="latest"):
                    pass
            self.assertTrue(_needs_swmr_status_flag_clear(db_path))

            # Pure-Python rewrite must not shell out to h5clear.
            with (
                mock.patch(
                    "jarvishep2.database.shutil.which",
                    side_effect=AssertionError("must not look up h5clear"),
                ),
                mock.patch(
                    "jarvishep2.database.subprocess.run",
                    side_effect=AssertionError("must not invoke h5clear"),
                ),
            ):
                _clear_stale_swmr_write_flag_python(db_path)

            self.assertFalse(_needs_swmr_status_flag_clear(db_path))
            with h5py.File(db_path, "a", libver="latest") as handle:
                self.assertEqual(int(handle["records"].shape[0]), 1)
                raw = handle["records"][0]
                if isinstance(raw, bytes):
                    raw = raw.decode("utf-8")
                self.assertEqual(json.loads(raw)["uuid"], "u-keep")

            # prepare_hdf5_database_for_writer on an already-clean file is a no-op.
            logger = mock.Mock()
            actions = prepare_hdf5_database_for_writer(db_path, logger=logger)
            self.assertEqual(actions, [])
            logger.warning.assert_not_called()

    def test_prepare_logs_single_summary_for_swmr_rewrite(self) -> None:
        from jarvishep2.database import prepare_hdf5_database_for_writer

        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "samples.hdf5")
            _make_dirty_swmr_hdf5(db_path)
            logger = mock.Mock()
            with mock.patch(
                "jarvishep2.database.shutil.which",
                return_value=None,  # force pure-Python only (no h5clear fallback)
            ):
                actions = prepare_hdf5_database_for_writer(db_path, logger=logger)
            self.assertEqual(actions, ["swmr_flag_rewrite"])
            self.assertEqual(logger.warning.call_count, 1)
            msg = " ".join(str(a) for a in logger.warning.call_args[0])
            self.assertIn("swmr_flag_rewrite", msg)
            self.assertIn("Recovered HDF5 database", msg)
            with h5py.File(db_path, "a", libver="latest"):
                pass

    def test_streaming_writer_recovers_stale_swmr_status_and_logs_warning(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
            _make_dirty_swmr_hdf5(db_path)
            logger = mock.Mock()
            # No h5clear on PATH — pure Python must be enough.
            with mock.patch(
                "jarvishep2.database.shutil.which", return_value=None
            ):
                writer = StreamingHDF5Writer(
                    db_path, logger=logger, recover_stale=True
                )
            self.assertEqual(logger.warning.call_count, 1)
            msg = " ".join(str(a) for a in logger.warning.call_args[0])
            self.assertIn("swmr_flag_rewrite", msg)
            self.assertEqual(writer.records_persisted, 1)
            writer.add_record({"uuid": "u-new", "x": 2.0})
            writer.close()
            self.assertEqual(len(SimpleHDF5Writer(db_path).read_records()), 2)

    def test_streaming_writer_publishes_one_fsynced_batch(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
            with mock.patch("jarvishep2.database.os.fsync") as fsync:
                writer = StreamingHDF5Writer(db_path)
                writer.begin_batch()
                writer.add_record({"uuid": "u-1", "x": 1.0})
                writer.add_record({"uuid": "u-2", "x": 2.0})
                self.assertEqual(writer.commit_batch(), 2)
                self.assertEqual(writer.records_persisted, 2)
                fsync.assert_called_once()
                writer.close()
                self.assertEqual(len(SimpleHDF5Writer(db_path).read_records()), 2)

    def test_processor_persists_when_either_batch_or_interval_is_due(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
            writer = StreamingHDF5Writer(db_path)
            processor = ArchiveProcessor(
                writer,
                sample_root=os.path.join(tmpdir, "SAMPLE"),
                batch_size=2,
                flush_interval_sec=60.0,
            )
            self.assertEqual(
                processor.ingest({"uuid": "u-0", "observables": {"x": 0}}), 0
            )
            # A full batch must flush without waiting for the interval.
            self.assertEqual(
                processor.ingest({"uuid": "u-1", "observables": {"x": 1}}), 2
            )
            self.assertEqual(writer.records_persisted, 2)

            # A partial tail must also flush when the interval expires.
            processor._last_flush -= 60.0
            self.assertEqual(
                processor.ingest({"uuid": "u-2", "observables": {"x": 2}}),
                1,
            )
            self.assertEqual(writer.records_persisted, 3)
            writer.close()

    def test_pending_count_is_visible_while_batch_commits(self) -> None:
        published: list[int] = []

        class _SlowWriter(RollingHDF5Writer):
            def __init__(self) -> None:
                self.pending_at_commit: int | None = None

            def begin_batch(self) -> None:
                return None

            def add_record(self, _observables: object) -> None:
                return None

            def commit_batch(self) -> int:
                self.pending_at_commit = published[-1] if published else None
                return 1

            def abort_batch(self) -> None:
                return None

        with tempfile.TemporaryDirectory() as tmpdir:
            writer = _SlowWriter()
            processor = ArchiveProcessor(
                writer,
                sample_root=os.path.join(tmpdir, "SAMPLE"),
                batch_size=10,
                flush_interval_sec=60.0,
            )
            processor._on_pending = published.append
            self.assertEqual(
                processor.ingest({"uuid": "u-0", "observables": {"x": 0}}),
                0,
            )
            self.assertEqual(published, [1])
            self.assertEqual(processor.flush_batch(force=True), 1)
            self.assertEqual(writer.pending_at_commit, 1)
            self.assertEqual(published[-1], 0)
            self.assertFalse(processor.has_pending())

    def test_replayed_identity_is_appended_as_a_new_row(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
            writer = StreamingHDF5Writer(db_path)
            processor = ArchiveProcessor(
                writer,
                sample_root=os.path.join(tmpdir, "SAMPLE"),
                batch_size=1,
            )
            for value in (1.0, 99.0):
                self.assertEqual(
                    processor.ingest(
                        {"uuid": "u1", "sample_index": 0, "observables": {"x": value}}
                    ),
                    1,
                )
            self.assertEqual(processor.records_written, 2)
            writer.close()
            rows = SimpleHDF5Writer(db_path).read_records()
            self.assertEqual([row["x"] for row in rows], [1.0, 99.0])

    def test_receipts_follow_fsync_and_marker_follows_earlier_results(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
            redis = make_fakeredis_queue()
            redis.connect()
            archiver = SimpleArchiver(
                redis,
                db_path,
                sample_root=os.path.join(tmpdir, "SAMPLE"),
                archiver_config={"batch_size": 10, "flush_interval_sec": 60.0},
                scan_name="receipts",
            )
            try:
                for index in (0, 2):
                    archiver._ingest_result(
                        {"uuid": f"u{index}", "sample_index": index, "observables": {"x": index}}
                    )
                # Buffered rows have no receipt before their batch is written.
                self.assertEqual(redis.get_archived_uuids("receipts"), set())
                self.assertEqual(
                    archiver._ingest_result({"archive_marker": "barrier-1"}), 2
                )
                self.assertEqual(
                    redis.get_archived_uuids("receipts"), {"u0", "u2", "barrier-1"}
                )
                # The marker is a barrier, not a row.
                self.assertEqual(archiver.records_written, 2)
            finally:
                archiver.stop(wait=False, drain=False)
                redis.close()
            self.assertEqual(len(SimpleHDF5Writer(db_path).read_records()), 2)

    def test_slow_bucket_pack_does_not_block_hdf5_or_the_final_marker(self) -> None:
        from jarvishep2.io.sample_bucket import pack_bucket_dir

        started = threading.Event()
        release = threading.Event()
        other_packed = threading.Event()

        def slow_pack(path, **kwargs):
            if path == bucket["bucket_dir"]:
                started.set()
                if not release.wait(timeout=10):
                    raise TimeoutError("test did not release SAMPLE packing")
                return pack_bucket_dir(path, **kwargs)
            result = pack_bucket_dir(path, **kwargs)
            other_packed.set()
            return result

        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
            sample_root = os.path.join(tmpdir, "SAMPLE")
            redis = make_fakeredis_queue()
            redis.connect()
            redis.init_sample_buckets(sample_root=sample_root, limit=1, pack=True, enabled=True)
            bucket = redis.allocate_sample_bucket()
            other_bucket = redis.allocate_sample_bucket()
            assert bucket is not None and other_bucket is not None
            os.makedirs(os.path.join(bucket["bucket_dir"], "first"))
            os.makedirs(os.path.join(other_bucket["bucket_dir"], "second"))
            redis.finish_sample_bucket(bucket["bucket_id"])
            redis.finish_sample_bucket(other_bucket["bucket_id"])
            redis.seal_current_sample_bucket()
            archiver = SimpleArchiver(
                redis, db_path, sample_root=sample_root,
                archiver_config={"batch_size": 1}, scan_name="slow-pack",
            )
            with (mock.patch("jarvishep2.io.archiver.pack_bucket_dir", side_effect=slow_pack),
                  mock.patch("jarvishep2.io.archiver.os.cpu_count", return_value=2)):
                archiver.start()
                try:
                    redis.submit_result({"uuid": "first", "sample_index": 0, **bucket})
                    self.assertTrue(started.wait(timeout=5))
                    redis.submit_result({"uuid": "second", "sample_index": 1, **other_bucket})
                    redis.push_archive_marker("last")
                    deadline = time.monotonic() + 3
                    while redis.missing_archived_uuids("slow-pack", ["last"]):
                        self.assertLess(time.monotonic(), deadline)
                        time.sleep(0.02)
                    self.assertEqual(archiver.records_written, 2)
                    self.assertTrue(other_packed.wait(timeout=3))
                    self.assertTrue(os.path.isdir(bucket["bucket_dir"]))
                finally:
                    release.set()
                    try:
                        self.assertTrue(archiver.stop(producers_stopped=True))
                    finally:
                        redis.close()
            self.assertTrue(os.path.isfile(bucket["bucket_dir"] + ".tar.gz"))
            self.assertTrue(os.path.isfile(other_bucket["bucket_dir"] + ".tar.gz"))
            self.assertFalse(os.path.exists(bucket["bucket_dir"]))

    def test_final_packing_waits_for_progress_but_not_for_a_stall(self) -> None:
        def pack(path, *, cancelled, **kwargs):
            deadline = time.monotonic() + 1.2
            while time.monotonic() < deadline:
                time.sleep(0.05)
                if (not stalled and cancelled()) or cancel.is_set():
                    raise InterruptedError
            return pack_bucket_dir(path, cancelled=cancelled, **kwargs)

        from jarvishep2.io.sample_bucket import pack_bucket_dir

        # Packing takes 1.2 s in each case, longer than both limits below.
        for stalled, interrupted, packed in ((False, False, True), (True, False, False), (False, True, False)):
            with (self.subTest(stalled=stalled, interrupted=interrupted),
                  tempfile.TemporaryDirectory() as tmpdir,
                  mock.patch("jarvishep2.io.archiver._PACK_STALL_TIMEOUT_SEC", 0.4),
                  mock.patch("jarvishep2.io.archiver._PACK_INTERRUPT_TIMEOUT_SEC", 0.4),
                  mock.patch("jarvishep2.io.archiver.pack_bucket_dir", side_effect=pack)):
                cancel = threading.Event()
                redis = make_fakeredis_queue()
                redis.connect()
                sample_root = os.path.join(tmpdir, "SAMPLE")
                redis.init_sample_buckets(sample_root=sample_root, limit=1, pack=True, enabled=True)
                bucket = redis.allocate_sample_bucket()
                os.makedirs(os.path.join(bucket["bucket_dir"], "first"))
                redis.finish_sample_bucket(bucket["bucket_id"])
                redis.seal_current_sample_bucket()
                archiver = SimpleArchiver(
                    redis, os.path.join(tmpdir, "DATABASE", "samples.hdf5"), sample_root=sample_root,
                    archiver_config={"batch_size": 1}, scan_name="final-pack", cancel_packing=cancel,
                )
                archiver.start()
                redis.submit_result({"uuid": "first", "sample_index": 0, **bucket})
                try:
                    self.assertTrue(archiver.stop(producers_stopped=True, interrupted=interrupted))
                finally:
                    redis.close()
                self.assertEqual(archiver.records_written, 1)
                self.assertEqual(os.path.isfile(bucket["bucket_dir"] + ".tar.gz"), packed)
                self.assertEqual(os.path.isdir(bucket["bucket_dir"]), not packed)

    def test_parent_waits_while_the_child_reports_packing_progress(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            process = ArchiverProcess({}, db_path=os.path.join(tmpdir, "s.hdf5"), sample_root=tmpdir)
        started = time.monotonic()

        def join(timeout):
            time.sleep(timeout)
            if advancing:
                process._pack_progress.value = time.monotonic()

        def alive():
            return not advancing or time.monotonic() - started < 0.8

        with (mock.patch("jarvishep2.io.archiver._PACK_STALL_TIMEOUT_SEC", 0.3),
              mock.patch.object(process, "join", side_effect=join),
              mock.patch.object(process, "is_alive", side_effect=alive)):
            advancing = True
            self.assertTrue(process.stop(timeout=0.25))
            advancing = False
            self.assertFalse(process.stop(timeout=0.25))
            with mock.patch.object(process, "join", side_effect=KeyboardInterrupt):
                with self.assertRaises(KeyboardInterrupt):
                    process.stop(timeout=0.25)
            self.assertTrue(process._cancel_packing.is_set())

    def test_archive_receipts_cursor_stops_at_the_first_missing_index(self) -> None:
        from jarvishep2.sample import Sample
        from jarvishep2.sampling.archive_receipts import ArchiveReceipts

        redis = make_fakeredis_queue()
        redis.connect()
        try:
            receipts = ArchiveReceipts(redis, "cursor")
            self.assertIsNone(receipts.confirm())
            receipts.add(Sample(uuid=f"u{index}", sample_index=index) for index in range(3))
            redis.add_archived_uuids("cursor", ["u0", "u2"])
            self.assertEqual(receipts.confirm(), 1)
            # Consumed receipts leave Redis; the hole keeps its sample pending.
            self.assertEqual(redis.get_archived_uuids("cursor"), set())
            self.assertEqual(receipts.pending_count(), 1)
            redis.add_archived_uuids("cursor", ["u1"])
            self.assertEqual(receipts.confirm(), 3)
            self.assertEqual(receipts.pending_count(), 0)
        finally:
            redis.close()

    def test_process_persistence_state_does_not_read_redis(self) -> None:
        process = ArchiverProcess.__new__(ArchiverProcess)
        process.drain = mock.Mock(return_value=17)
        with mock.patch("jarvishep2.archiver.RedisQueue") as redis_cls:
            state = process.persistence_state()
        self.assertEqual(state, {"records_written": 17})
        redis_cls.assert_not_called()

    def test_thread_persistence_state_counts_rows_written(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
            writer = StreamingHDF5Writer(db_path)
            processor = ArchiveProcessor(
                writer,
                sample_root=os.path.join(tmpdir, "SAMPLE"),
                batch_size=1,
            )
            processor.ingest({"uuid": "u0", "sample_index": 0, "observables": {"x": 0}})
            self.assertEqual(processor.persistence_state(), {"records_written": 1})
            writer.close()

    def test_read_persisted_outcome_counts_split_failed_and_completed(self) -> None:
        """D21.13: DATABASE status is the source of truth for resume SAMPLE_STATS."""
        with tempfile.TemporaryDirectory() as tmpdir:
            database_dir = os.path.join(tmpdir, "DATABASE")
            os.makedirs(database_dir, exist_ok=True)
            db_path = os.path.join(database_dir, "samples.hdf5")
            writer = SimpleHDF5Writer(db_path)
            for index, status in enumerate(
                ["Completed", "Failed", "Completed", "Failed", "Completed"]
            ):
                writer.add_record(
                    {
                        "uuid": f"u-{index}",
                        "sample_index": index,
                        "status": status,
                        "x": float(index),
                    }
                )
            completed, failed = read_persisted_outcome_counts(database_dir)
            self.assertEqual((completed, failed), (3, 2))

    def test_existing_database_rows_stay_and_new_rows_append(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            database_dir = os.path.join(tmpdir, "DATABASE")
            db_path = os.path.join(database_dir, "samples.hdf5")
            SimpleHDF5Writer(db_path).add_record({"uuid": "u-1", "x": 1.0})
            redis = make_fakeredis_queue()
            redis.connect()
            archiver = SimpleArchiver(
                redis,
                db_path,
                sample_root=os.path.join(tmpdir, "SAMPLE"),
                archiver_config={"batch_size": 1},
                scan_name="resume",
            )
            try:
                self.assertEqual(
                    archiver._ingest_result(
                        {"uuid": "u-1", "observables": {"uuid": "u-1", "x": 99.0}}
                    ),
                    1,
                )
                archiver.processor.writer.close()
                rows = SimpleHDF5Writer(db_path).read_records()
                self.assertEqual([row["x"] for row in rows], [1.0, 99.0])
                self.assertEqual(read_persisted_uuids(database_dir), {"u-1"})
                self.assertEqual(redis.get_archived_uuids("resume"), {"u-1"})
            finally:
                archiver.stop(wait=False, drain=False)
                redis.close()

    def test_failed_artifact_only_sample_gets_database_status_row(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
            sample_dir = os.path.join(tmpdir, "SAMPLE", "failed-1")
            os.makedirs(sample_dir)
            writer = StreamingHDF5Writer(db_path)
            processor = ArchiveProcessor(
                writer,
                sample_root=os.path.join(tmpdir, "SAMPLE"),
                batch_size=1,
            )
            self.assertEqual(
                processor.ingest(
                    {"uuid": "failed-1", "status": "Failed", "save_dir": sample_dir}
                ),
                1,
            )
            writer.close()
            self.assertEqual(
                SimpleHDF5Writer(db_path).read_records(),
                [{"uuid": "failed-1", "status": "Failed"}],
            )

    def test_rolling_writer_seals_hdf5_and_exports_csv(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
            writer = RollingHDF5Writer(db_path, max_bytes=1)
            writer.begin_batch()
            writer.add_record({"uuid": "sealed", "x": 1.0, "LogL": -1.0})
            self.assertEqual(writer.commit_batch(), 1)

            sealed_hdf5 = os.path.join(tmpdir, "DATABASE", "samples.0001.hdf5")
            sealed_csv = os.path.join(tmpdir, "DATABASE", "samples.0001.csv")
            self.assertTrue(os.path.isfile(sealed_hdf5))
            self.assertTrue(os.path.isfile(sealed_csv))
            self.assertEqual(
                SimpleHDF5Writer(sealed_hdf5).read_records(),
                [{"uuid": "sealed", "x": 1.0, "LogL": -1.0}],
            )

            writer.begin_batch()
            writer.add_record({"uuid": "live", "x": 2.0, "LogL": -2.0})
            writer.abort_batch()
            writer.close()
            # A newly-created, empty live shard never creates a bogus CSV.
            self.assertFalse(os.path.isfile(os.path.join(tmpdir, "DATABASE", "samples.csv")))

    def test_stage_sample_dir_moves_work_dir(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            work_dir = os.path.join(tmpdir, "SAMPLE", "uuid-1")
            os.makedirs(work_dir)
            marker = os.path.join(work_dir, "marker.txt")
            with open(marker, "w", encoding="utf-8") as handle:
                handle.write("staged")

            staging_root = os.path.join(tmpdir, "staging")
            staging_path = stage_sample_dir(work_dir, staging_root, "uuid-1")
            self.assertEqual(staging_path, os.path.join(staging_root, "uuid-1"))
            self.assertFalse(os.path.exists(work_dir))
            self.assertTrue(os.path.isfile(os.path.join(staging_path, "marker.txt")))

    def test_same_volume_move_preserves_file_inode(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            source = os.path.join(tmpdir, "src")
            os.makedirs(source)
            marker = os.path.join(source, "marker.txt")
            with open(marker, "w", encoding="utf-8") as handle:
                handle.write("inode")
            inode_before = os.stat(marker).st_ino
            destination = os.path.join(tmpdir, "dst")
            move_tree(source, destination, strategy="move")
            moved_marker = os.path.join(destination, "marker.txt")
            self.assertEqual(os.stat(moved_marker).st_ino, inode_before)


class ArchiveHandoffIntegrationTests(unittest.TestCase):
    def setUp(self) -> None:
        TaskFactory.reset_instance()

    def tearDown(self) -> None:
        TaskFactory.reset_instance()

    def test_calculator_handoff_lands_in_sample_and_drains_queue(self) -> None:
        server, redis_config = _start_tcp_fakeredis()
        try:
            with tempfile.TemporaryDirectory() as tmpdir:
                with open(
                    os.path.join(FIXTURES, "expected_calculator_records.json"),
                    encoding="utf-8",
                ) as handle:
                    expected_records = json.load(handle)
                with open(
                    os.path.join(FIXTURES, "expected_sample_files.json"),
                    encoding="utf-8",
                ) as handle:
                    expected_files = json.load(handle)

                core = Jarvis2Core(
                    {
                        "Runtime": {
                            "mode": "redis",
                            "workers": 1,
                            "redis": redis_config,
                        },
                        "EnvReqs": {
                            "V2": {
                                "archiver": {"mode": "thread", "batch_size": 1}
                            }
                        },
                        "task_result_dir": tmpdir,
                    }
                )
                core.init_redis()
                core.init_factory(_worker_config(tmpdir))
                db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
                core.init_archiver(db_path)

                from jarvishep2.Sampling.sampler import SamplingVirtial

                sampler = SamplingVirtial()
                sampler.set_config(core.config)
                sampler.set_execution_plan_template(
                    calculator_modules=[EGGBOX_CALC_MODULE],
                    include_likelihood=True,
                )
                core.set_sampler(sampler)

                samples = []
                for row in _load_csv_points():
                    sample = sampler._build_sample(
                        np.array([float(row["x"]), float(row["y"])], dtype=np.float64)
                    )
                    sample.uuid = str(row["uuid"])
                    samples.append(sample)

                core.submit_samples(samples)
                core.wait_for_results(len(samples), timeout=90.0)
                core.shutdown()

                staging_root = os.path.join(tmpdir, "staging")
                if os.path.isdir(staging_root):
                    self.assertEqual(os.listdir(staging_root), [])

                records = _normalize_database_records(SimpleHDF5Writer(db_path).read_records())
                self.assertEqual(records, _normalize_database_records(expected_records))

                sample_root = os.path.join(tmpdir, "SAMPLE")
                tree = _sample_tree_file_sets(sample_root)
                self.assertEqual(len(tree), 10)
                for files in tree:
                    self.assertEqual(files, expected_files)
        finally:
            server.shutdown()
            server.server_close()

    def test_archiver_process_mode_handoff(self) -> None:
        server, redis_config = _start_tcp_fakeredis()
        try:
            with tempfile.TemporaryDirectory() as tmpdir:
                core = Jarvis2Core(
                    {
                        "Runtime": {"mode": "redis", "workers": 1, "redis": redis_config},
                        "EnvReqs": {
                            "V2": {
                                "archiver": {"mode": "process", "batch_size": 1}
                            }
                        },
                        "task_result_dir": tmpdir,
                    }
                )
                core.init_redis()
                core.init_factory(_worker_config(tmpdir))
                db_path = os.path.join(tmpdir, "DATABASE", "samples.hdf5")
                core.init_archiver(db_path)

                from jarvishep2.Sampling.sampler import SamplingVirtial

                sampler = SamplingVirtial()
                sampler.set_config(core.config)
                sampler.set_execution_plan_template(
                    calculator_modules=[EGGBOX_CALC_MODULE],
                    include_likelihood=True,
                )
                core.set_sampler(sampler)

                row = next(iter(_load_csv_points()))
                sample = sampler._build_sample(
                    np.array([float(row["x"]), float(row["y"])], dtype=np.float64)
                )
                sample.uuid = str(row["uuid"])
                core.submit_samples([sample])
                core.wait_for_results(1, timeout=60.0)
                core.shutdown()

                sample_dir = os.path.join(tmpdir, "SAMPLE", sample.uuid)
                self.assertTrue(os.path.isdir(sample_dir))
                self.assertTrue(os.path.exists(os.path.join(sample_dir, "input.json")))
        finally:
            server.shutdown()
            server.server_close()

    def test_processor_idempotent_when_sample_dir_exists(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            sample_root = os.path.join(tmpdir, "SAMPLE")
            staging_root = os.path.join(tmpdir, "staging")
            uuid = "repeat-sample"
            existing = os.path.join(sample_root, uuid)
            os.makedirs(existing)
            with open(os.path.join(existing, "keep.txt"), "w", encoding="utf-8") as handle:
                handle.write("keep")

            staging_path = os.path.join(staging_root, uuid)
            os.makedirs(staging_path)
            with open(os.path.join(staging_path, "new.txt"), "w", encoding="utf-8") as handle:
                handle.write("new")

            processor = ArchiveProcessor(
                SimpleHDF5Writer(os.path.join(tmpdir, "DATABASE", "samples.hdf5")),
                sample_root=sample_root,
                batch_size=1,
            )
            processor.ingest(
                {
                    "uuid": uuid,
                    "staging_path": staging_path,
                    "observables": {"x": 1.0, "y": 2.0, "z": 3.0},
                }
            )
            processor.flush_batch()

            self.assertTrue(os.path.isfile(os.path.join(existing, "keep.txt")))
            self.assertFalse(os.path.exists(os.path.join(existing, "new.txt")))


if __name__ == "__main__":
    unittest.main()
