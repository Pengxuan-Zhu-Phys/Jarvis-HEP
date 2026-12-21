"""Disk-backed, per-run archive evidence. HDF5 remains the result store."""

from contextlib import closing, contextmanager
import json
from pathlib import Path
import sqlite3
from tempfile import NamedTemporaryFile

from jarvishep2.io.database import discover_samples_hdf5_shards, _open_hdf5_readonly


def rows(database):
    path = Path(database)
    shards = discover_samples_hdf5_shards(str(path.parent))
    if path.exists() and str(path) not in shards:
        shards.append(str(path))
    for shard in shards:
        with _open_hdf5_readonly(shard) as handle:
            records = handle.get("records", ())
            for offset in range(0, len(records), 256):
                for raw in records[offset:offset + 256]:
                    uid = str(json.loads(raw).get("uuid") or "").strip()
                    if not uid:
                        raise RuntimeError("invalid DATABASE UUID")
                    yield uid


@contextmanager
def connect(path):
    # Never silently create a missing journal during handoff.
    with closing(sqlite3.connect(Path(path).as_uri() + "?mode=rw", uri=True)) as db:
        db.execute("PRAGMA cache_size=-4096")
        db.execute("PRAGMA temp_store=FILE")
        db.execute("PRAGMA synchronous=FULL")
        with db:
            yield db


def create(database):
    root = Path(database).parent
    root.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(prefix=".archive-", suffix=".sqlite", dir=root,
                            delete=False) as f:
        path = f.name
    try:
        with connect(path) as db:
            db.execute("CREATE TABLE expected(uid TEXT UNIQUE NOT NULL)")
            db.executemany("INSERT INTO expected VALUES (?)", ((u,) for u in rows(database)))
        return path
    except BaseException as exc:
        Path(path).unlink(missing_ok=True)
        if isinstance(exc, sqlite3.IntegrityError):
            raise RuntimeError("duplicate DATABASE UUID") from exc
        raise


def reconcile(archive, committed, total=None):
    """Compare exact sets in a disk temporary table, even for unordered receipts."""
    from jarvishep2.queue.redis_queue import _redis_text

    r = archive.factory.redis.r
    with connect(archive.index) as db:
        db.execute("CREATE TEMP TABLE missing(uid TEXT PRIMARY KEY) WITHOUT ROWID")
        db.execute("INSERT INTO missing SELECT uid FROM expected")
        prior = db.total_changes
        db.executemany("INSERT OR IGNORE INTO missing VALUES (?)",
                       ((_redis_text(u),) for u in r.sscan_iter(committed, count=512)))
        count = db.total_changes - prior
        if count != r.scard(committed):
            raise RuntimeError("DATABASE reconciliation failed: historical overlap")
        actual = 0
        for uid in rows(archive.database):
            if not db.execute("DELETE FROM missing WHERE uid=?", (uid,)).rowcount:
                raise RuntimeError(f"DATABASE reconciliation failed: unexpected or duplicate {uid}")
            actual += 1
        if actual != prior + count or (total is not None and total != actual):
            raise RuntimeError("DATABASE reconciliation failed: missing or miscounted records")
        return count
