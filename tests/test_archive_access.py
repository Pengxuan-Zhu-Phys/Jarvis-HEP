"""Archiver owns the open shard. Only closed files are offline data sources."""

import csv
import multiprocessing
import os
import time

import h5py
import pytest
import yaml

from jarvishep2.io import database
from jarvishep2.io.archiver import ArchiveProcessor
from jarvishep2.plot_scene import emit_jplot_scan_levelset_yaml


def test_busy_archive_blocks_readers_and_recovery_before_file_access(tmp_path, monkeypatch):
    path = tmp_path / "samples.hdf5"
    writer = database.StreamingHDF5Writer(str(path))
    try:
        writer.add_record({"uuid": "one"})
        assert not writer._handle.swmr_mode

        def unexpected(*args, **kwargs):
            pytest.fail("a second caller touched the live HDF5 file")

        with monkeypatch.context() as patch:
            patch.setattr(h5py, "File", unexpected)
            patch.setattr(database, "_file_md5", unexpected)
            for action in (
                lambda: database.read_persisted_uuids(str(tmp_path)),
                lambda: database.SimpleHDF5Writer(str(path)).read_records(),
                lambda: database.convert_hdf5_to_csv(str(path)),
                lambda: database.prepare_hdf5_database_for_writer(str(path)),
                lambda: database.StreamingHDF5Writer(str(path), recover_stale=True),
            ):
                with pytest.raises(database.ArchiveBusyError):
                    action()
            assert database.ensure_samples_csv_shards(str(tmp_path)) == []
        writer.add_record({"uuid": "two"})
    finally:
        writer.close()
    assert database.read_persisted_uuids(str(tmp_path)) == {"one", "two"}
    with h5py.File(path, "r") as handle:
        assert list(handle) == ["records"]
        assert h5py.check_string_dtype(handle["records"].dtype).encoding == "utf-8"


def test_plot_uses_published_csv_until_archiver_closes(tmp_path, monkeypatch):
    root = tmp_path / "DATABASE"
    path = root / "samples.hdf5"
    database.SimpleHDF5Writer(str(path)).add_record({"uuid": "one", "x": 1, "y": 2})
    csv_path = database.convert_hdf5_to_csv(str(path))["csv"]
    writer = database.RollingHDF5Writer(str(path))
    try:
        writer.add_records([{"uuid": "two"}])
        with monkeypatch.context() as patch:
            patch.setattr(h5py, "File", lambda *a, **kw: pytest.fail("plot opened active HDF5"))
            card = emit_jplot_scan_levelset_yaml(
                str(tmp_path), project_root=str(tmp_path), images_dir=str(tmp_path / "plots"),
            )
            with open(card) as f:
                source, = yaml.safe_load(f)["DataSet"]
            assert source["type"] == "csv"
            assert (tmp_path / "plots" / source["path"]).resolve() == path.with_suffix(".csv").resolve()
        with open(csv_path) as f:
            assert [row["uuid"] for row in csv.DictReader(f)] == ["one"]
        assert writer.seal_checkpoint() == 1
        assert database.read_hdf5_uuids(root / "samples.0001.hdf5") == {"one", "two"}
        with pytest.raises(database.ArchiveBusyError):
            database.convert_database_dir(str(root))
        assert not (root / "samples.0001.csv").exists()
        assert database.ensure_samples_csv_shards(str(root)) == []
        with pytest.raises(database.ArchiveBusyError):
            database.read_hdf5_uuids(path)
        writer.add_records([{"uuid": "three"}])
    finally:
        writer.close()
    with open(csv_path) as f:
        assert [row["uuid"] for row in csv.DictReader(f)] == ["three"]


def test_progress_only_advances_after_sync(tmp_path, monkeypatch):
    writer = database.StreamingHDF5Writer(str(tmp_path / "samples.hdf5"))
    processor = ArchiveProcessor(writer, sample_root=str(tmp_path), batch_size=2)

    def failed_sync(fd):
        assert processor.records_written == 0
        raise OSError("sync failed")

    try:
        processor.ingest({"uuid": "one"})
        with monkeypatch.context() as patch:
            patch.setattr(os, "fsync", failed_sync)
            with pytest.raises(OSError, match="sync failed"):
                processor.ingest({"uuid": "two"})
        assert processor.records_written == 0
        assert processor.take_last_flushed() == []
    finally:
        writer.close()


def _write_until_killed(path, ready):
    writer = database.StreamingHDF5Writer(path)
    writer.add_record({"uuid": "new"})
    ready.set()
    time.sleep(30)


def test_process_lock_and_reopen_after_writer_death(tmp_path):
    path = tmp_path / "samples.hdf5"
    database.SimpleHDF5Writer(str(path)).add_record({"uuid": "old"})
    with database._open_hdf5_readonly(str(path)):
        with pytest.raises(database.ArchiveBusyError):
            database.StreamingHDF5Writer(str(path), recover_stale=True)

    ctx = multiprocessing.get_context("spawn")
    ready = ctx.Event()
    child = ctx.Process(target=_write_until_killed, args=(str(path), ready))
    child.start()
    try:
        assert ready.wait(timeout=15)
        with pytest.raises(database.ArchiveBusyError):
            database.read_persisted_uuids(str(tmp_path))
    finally:
        child.kill()
        child.join(timeout=5)
    assert not child.is_alive()
    assert database.read_persisted_uuids(str(tmp_path)) == {"old", "new"}
    writer = database.StreamingHDF5Writer(str(path))
    try:
        assert writer.records_persisted == 2
    finally:
        writer.close()
