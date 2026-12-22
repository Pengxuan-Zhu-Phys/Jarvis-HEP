"""Per-run, single-writer evidence independent of the HDF5 result stream."""

from contextlib import closing, contextmanager
from hashlib import sha256
import json
import os
from pathlib import Path
import sqlite3
import time
from tempfile import NamedTemporaryFile

from jarvishep2.io.database import (
    discover_samples_hdf5_shards, _open_hdf5_readonly, SimpleHDF5Writer,
)
from jarvishep2.management.general import BOARD
from jarvishep2.queue.redis_queue import _redis_text


def _bytes(value):
    return value.encode("utf8") if isinstance(value, str) else value


def fingerprint(wires):
    digest = sha256()
    for raw in wires:
        data = _bytes(raw)
        digest.update(len(data).to_bytes(8, "big"))
        digest.update(data)
    return digest.digest()


def _records(database, observe=None):
    path = Path(database)
    shards = discover_samples_hdf5_shards(str(path.parent))
    if path.exists() and str(path) not in shards:
        shards.append(str(path))
    for shard in shards:
        with _open_hdf5_readonly(shard) as handle:
            records = handle.get("records", ())
            for offset in range(0, len(records), 256):
                for raw in records[offset:offset + 256]:
                    record = json.loads(raw)
                    if observe is not None:
                        observe(record)
                    uid = str(record.get("uuid") or "").strip()
                    if not uid:
                        raise RuntimeError("invalid DATABASE UUID")
                    yield uid, sha256(_bytes(raw)).digest(), shard


def rows(database, observe=None):
    for uid, _, _ in _records(database, observe):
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


def create(database, *, resume=False, observe=None):
    root = Path(database).parent
    root.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(prefix=".archive-", suffix=".sqlite", dir=root,
                            delete=False) as f:
        path = f.name
    try:
        with connect(path) as db:
            db.execute("CREATE TABLE expected(uid TEXT NOT NULL, digest BLOB)")
            # Checkpoint replay appends rows, including historical UUIDs. Only
            # this run's rows have a digest. Never accept a second live write.
            where = " WHERE digest IS NOT NULL" if resume else ""
            db.execute("CREATE UNIQUE INDEX by_uuid ON expected(uid)" + where)
            db.execute("CREATE TABLE history(n INTEGER NOT NULL)")
            db.execute("""CREATE TABLE intent(token TEXT, writer TEXT, base INTEGER,
                        n INTEGER, wires BLOB, durable INTEGER, scan TEXT, publish INTEGER)""")
            db.executemany("INSERT INTO expected(uid) VALUES (?)", ((u,) for u in rows(database, observe)))
            db.execute("INSERT INTO history SELECT COUNT(*) FROM expected")
        return path
    except BaseException as exc:
        Path(path).unlink(missing_ok=True)
        if isinstance(exc, sqlite3.IntegrityError):
            raise RuntimeError("duplicate DATABASE UUID") from exc
        raise


def prepare(path, token, writer, records, wires, scan, publish):
    """Reserve UUIDs across all shards and log ordered intent BEFORE writing."""
    def entries():
        for record in records:
            raw = SimpleHDF5Writer._encode_records([record])[0]
            yield str(record["uuid"]).strip(), sha256(raw.encode()).digest()

    with connect(path) as db:
        base = db.execute("SELECT coalesce(max(rowid),0) FROM expected").fetchone()[0]
        db.execute("DELETE FROM intent")
        db.execute("INSERT INTO intent VALUES (?,?,?,?,?,0,?,?)",
                   (token, writer, base, len(records), fingerprint(wires), scan, publish))
        try:
            db.executemany("INSERT INTO expected VALUES (?,?)", entries())
        except sqlite3.IntegrityError as exc:
            raise RuntimeError("duplicate archive UUID") from exc


def durable(path, token):
    with connect(path) as db:
        if not db.execute("UPDATE intent SET durable=1 WHERE token=?", (token,)).rowcount:
            raise RuntimeError("missing archive intent")


def reconcile(archive, committed, total=None, *, repair=False):
    """Only a joined, dead writer may have its final intent completed here."""
    r = archive.factory.redis.r
    if r.exists(committed):
        raise RuntimeError("unexpected legacy receipt set")
    acked, receipt = r.hmget(BOARD, "archive_rows", "archive_token")
    acked = int(acked or 0)
    with connect(archive.index) as db:
        prior = db.execute("SELECT n FROM history").fetchone()[0]
        intent = db.execute("SELECT * FROM intent").fetchone()
        expected = db.execute("SELECT uid,digest FROM expected ORDER BY rowid")
        actual = 0
        last = None
        for uid, digest, last in _records(archive.database):
            item = expected.fetchone()
            if not item or item[0] != uid or item[1] not in (None, digest):
                raise RuntimeError(f"DATABASE reconciliation failed at {uid}")
            actual += 1
            if actual % 256 == 0:
                archive.progress = time.monotonic()
        complete = expected.fetchone() is None
        if complete and actual == prior + acked and (total is None or total == acked):
            if intent and (not intent[5] or intent[0] != _redis_text(receipt)):
                raise RuntimeError("archive receipt token mismatch")
            return acked
        if repair and intent:
            token, writer, base, n, wires, synced, scan, publish = intent
            if writer != archive.token or base != prior + acked:
                raise RuntimeError("archive intent ownership mismatch")
            from jarvishep2.management.delivery import restore_intent
            if not complete and actual == base and not synced:
                # No row of this batch reached HDF5. Check the exact prefix
                # before releasing the reservations for replay.
                restore_intent(archive, intent, written=False)
                db.execute("DELETE FROM expected WHERE rowid>?", (base,))
                db.execute("DELETE FROM intent")
                return acked
            if complete and actual == base + n and last:
                # Rollover happens only BETWEEN batches. Re-sync the one
                # affected shard if death preceded the durable transition.
                with open(last, "rb") as f:
                    os.fsync(f.fileno())
                db.execute("UPDATE intent SET durable=1")
                db.commit()
                restore_intent(archive, intent, written=True)
                return acked + n
        raise RuntimeError("DATABASE reconciliation failed: incomplete or ambiguous batch")
