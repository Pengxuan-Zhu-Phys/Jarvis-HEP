"""Versioned AdaptiveBridson sites and append-only scientific history."""

from hashlib import sha256
import pickle

FIELDS = ("points", "submitted_u_keys", "accumulated_core_uuids",
          "solidified_core_uuids", "failed_regions")


class CloudChanges:
    """Track only mutations after an accepted snapshot. Freeze at generation boundaries."""

    def __init__(self):
        self.points = {}
        self.removed = set()
        self.submitted_u_keys = set()
        self.accumulated_core_uuids = set()
        self.solidified_core_uuids = set()
        self.failed_regions = []

    def prune(self, uid):
        if self.points.pop(uid, None) is None:
            self.removed.add(uid)

    @staticmethod
    def freeze(sampler, changes):
        # The sampler never edits completed sites or failure records in place.
        # Keep submission order (also preserved by pruning), independent of feedback order.
        if changes is None:
            return dict(reset=True, removed=(), **{
                name: tuple(getattr(sampler, "_" + name)) for name in FIELDS
            })
        return dict(reset=False, removed=changes.removed, points=tuple(changes.points.values()),
                    **{name: getattr(changes, name) for name in FIELDS[1:]})


def apply(db, version, delta, keep):
    db.execute("""CREATE TABLE IF NOT EXISTS cloud (
        ordinal INTEGER PRIMARY KEY, field TEXT, uid TEXT, born INTEGER,
        retired INTEGER, data BLOB, digest BLOB)""")
    db.execute("CREATE INDEX IF NOT EXISTS cloud_retired ON cloud(retired) WHERE retired IS NOT NULL")
    db.execute("CREATE UNIQUE INDEX IF NOT EXISTS cloud_live ON cloud(uid) WHERE retired IS NULL AND uid IS NOT NULL")
    if delta["reset"]:
        db.execute("UPDATE cloud SET retired=? WHERE retired IS NULL", (version,))
    for uid in delta["removed"]:
        if db.execute("UPDATE cloud SET retired=? WHERE uid=? AND retired IS NULL",
                      (version, uid)).rowcount != 1:
            raise ValueError("unknown retired checkpoint point")

    def records():
        from dataclasses import asdict
        for name in FIELDS:
            for item in delta[name]:
                uid = item.uuid if name == "points" else None
                value = asdict(item) if name == "points" else item
                data = pickle.dumps(value, protocol=pickle.HIGHEST_PROTOCOL)
                yield name, uid, version, data, sha256(data).digest()

    db.executemany("INSERT INTO cloud(field,uid,born,data,digest) VALUES(?,?,?,?,?)", records())
    db.execute("DELETE FROM cloud WHERE retired<=?", (version - keep + 1,))


def hydrate(db, state, version):
    expected = state.pop("cloud_sizes")
    state["cloud_restored"] = True
    for name in FIELDS:
        state[name] = []
    for field, data, digest in db.execute(
            "SELECT field,data,digest FROM cloud WHERE born<=? AND (retired IS NULL OR retired>?) ORDER BY ordinal",
            (version, version)):
        if sha256(data).digest() != digest:
            raise ValueError("invalid checkpoint cloud record")
        state[field].append(pickle.loads(data))
    if expected != {name: len(state[name]) for name in FIELDS}:
        raise ValueError("incomplete checkpoint cloud")
