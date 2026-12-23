"""Temporary exact membership store for large gaps and pre-index result files."""

from collections.abc import MutableSet
import sqlite3
from weakref import finalize

RAM_LIMIT = 4096


class DiskSet(MutableSet):
    """Homogeneous int or string keys. SQLite deletes its temporary file on close."""

    def __init__(self, values=(), *, integer=False):
        self._convert = int if integer else str
        self._db = sqlite3.connect("", check_same_thread=False)
        self._finalizer = finalize(self, self._db.close)
        self._db.execute("PRAGMA cache_size=-2048")
        self._db.execute("PRAGMA journal_mode=OFF")
        self._db.execute("CREATE TABLE items(k TEXT PRIMARY KEY) WITHOUT ROWID")
        self.update(values)

    def close(self):
        """Release the temporary database immediately, even if a caller keeps a reference."""
        self._finalizer()

    def update(self, values):
        self._db.executemany(
            "INSERT OR IGNORE INTO items VALUES (?)", ((str(k),) for k in values)
        )

    def __contains__(self, value):
        return (
            isinstance(value, self._convert)
            and self._db.execute(
                "SELECT 1 FROM items WHERE k=?", (str(value),)
            ).fetchone()
            is not None
        )

    def __iter__(self):
        for row in self._db.execute("SELECT k FROM items"):
            yield self._convert(row[0])

    def __len__(self):
        return self._db.execute("SELECT count(*) FROM items").fetchone()[0]

    def add(self, value):
        self._db.execute("INSERT OR IGNORE INTO items VALUES (?)", (str(value),))

    def discard(self, value):
        self._db.execute("DELETE FROM items WHERE k=?", (str(value),))


def insert(target, value):
    if isinstance(target, set) and len(target) >= RAM_LIMIT:
        target = DiskSet(target, integer=isinstance(value, int))
    target.add(value)
    return target
