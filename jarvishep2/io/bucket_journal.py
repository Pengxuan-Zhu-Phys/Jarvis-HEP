"""Retire closed SAMPLE buckets only after recording independently verifiable evidence."""

from pathlib import Path
import json
from tempfile import NamedTemporaryFile

from jarvishep2.io.sample_bucket import archive_manifest_path, format_bucket_name
from jarvishep2.management.archive_index import connect
from jarvishep2.management.general import BOARD
from jarvishep2.queue.redis_queue import (
    BUCKET_META,
    BUCKET_STATE,
    CONTROL_LOCK,
    _redis_text,
)

RETIRE = BUCKET_META + ":retire"

# A late completion must not resurrect a retired bucket. Absence of the
# journal token also prevents a stale archiver from deleting a new run.
_RETIRE = """
local owner,epoch,writer,path,bid,n,packed,kept=unpack(ARGV)
if redis.call('GET',KEYS[1])~=owner or
   redis.call('HGET',KEYS[2],'journal')~=path then return 0 end
local field='bucket/'..bid
if epoch~='' then
    local b=redis.call('HMGET',KEYS[4],'epoch','writer',field)
    if b[1]~=epoch or b[2]~=writer or b[3]~=n then return 0 end
elseif redis.call('EXISTS',KEYS[4])==1 then return 0 end
local s=redis.call('HMGET',KEYS[3],'sealed','active','assigned','completed','archived','packing','packed')
if s[1]~='1' or s[2]~='0' or s[3]~=n or s[4]~=n or s[5]~=n
    or (s[6] or '0')~=kept or (s[7] or '0')~=packed then return 0 end
if packed=='0' and kept=='0' then
    if redis.call('LINDEX',KEYS[5],0)~=bid then return 0 end
    redis.call('LPOP',KEYS[5])
end
if epoch~='' then redis.call('HDEL',KEYS[4],field) end
redis.call('DEL',KEYS[3])
return 1
"""


def configure(queue, config, database):
    """Bind the journal before any task can allocate a bucket."""
    if not config.get("store_samples"):
        return
    meta = queue.sample_pack_pressure()
    if meta.get("enabled") != "1":
        return
    owner, epoch, writer = config.get(
        "_managed_archive", (config.get("control_lock_owner"), "", "")
    )
    if not owner:
        return
    if meta.get("journal"):
        raise RuntimeError("SAMPLE journal already bound")
    root = Path(database).resolve().parent
    root.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(
        prefix=".buckets-", suffix=".sqlite", dir=root, delete=False
    ) as f:
        path = f.name
    with connect(path) as db:
        db.execute(
            "CREATE TABLE sealed(bid INTEGER PRIMARY KEY, n INTEGER, file TEXT, size INTEGER)"
        )
    with queue.r.pipeline() as p:
        p.watch(CONTROL_LOCK, BUCKET_META)
        if _redis_text(p.get(CONTROL_LOCK)) != owner or p.hget(BUCKET_META, "journal"):
            raise RuntimeError("SAMPLE journal ownership lost")
        p.multi()
        p.hset(BUCKET_META, "journal", path)
        p.execute()
    config["_bucket_journal"] = (path, owner, epoch, writer)
    return path


class BucketJournal:
    def __init__(self, queue, config):
        self.q = queue
        self.path, self.owner, self.epoch, self.writer = config["_bucket_journal"]
        meta = queue.sample_pack_pressure()
        self.root = Path(meta["sample_root"]).resolve()
        self.width = int(meta["width"])
        self.pack = meta["pack"] == "1"
        self.error = None

    def retire(self, bid, file=None, *, kept=False):
        bid = int(bid)
        state = self.q.get_bucket_state(bid)
        n = int(state.get("assigned", 0))
        name = format_bucket_name(bid, width=self.width)
        artifact = Path(file).resolve() if file else self.root / name
        size = artifact.stat().st_size if file else 0
        if (
            n <= 0
            or artifact.resolve().parent != self.root
            or self.pack != bool(file or kept)
            or (kept and file)
            or (
                file
                and (
                    not artifact.is_file()
                    or not size
                    or artifact.name.split("__")[0].removesuffix(".tar.gz") != name
                )
            )
            or (not file and not artifact.is_dir())
        ):
            raise RuntimeError(f"invalid SAMPLE product {bid}")
        with connect(self.path) as db:
            db.execute(
                "INSERT INTO sealed VALUES (?,?,?,?)", (bid, n, str(artifact), None if kept else size)
            )
        key = BUCKET_STATE.format(id=bid)
        try:
            ok = self.q.r.eval(
                _RETIRE,
                5,
                CONTROL_LOCK,
                BUCKET_META,
                key,
                BOARD,
                RETIRE,
                self.owner,
                self.epoch,
                self.writer,
                self.path,
                bid,
                n,
                int(bool(file)),
                int(kept),
            )
        except Exception as exc:
            from jarvishep2.queue._redis_proc_board import _lua_unavailable

            if self.epoch or not _lua_unavailable(exc):
                raise
            ok = self._legacy_retire(key, bid, n, kept)
        if not ok:
            raise RuntimeError(f"SAMPLE retirement refused for {bid}")

    def _legacy_retire(self, key, bid, n, kept):
        """Redis adapters without Lua may only retire legacy buckets."""
        from redis.exceptions import WatchError

        for _ in range(32):
            try:
                with self.q.r.pipeline() as pipe:
                    pipe.watch(CONTROL_LOCK, BUCKET_META, key, BOARD)
                    if (
                        pipe.exists(BOARD)
                        or _redis_text(pipe.get(CONTROL_LOCK)) != self.owner
                        or _redis_text(pipe.hget(BUCKET_META, "journal")) != self.path
                    ):
                        return False
                    state = self.q.get_bucket_state(bid)
                    if (
                        not state.get("sealed")
                        or state.get("active")
                        or bool(state.get("packing")) != kept
                        or bool(state.get("packed")) != (self.pack and not kept)
                        or any(
                            state.get(k) != n
                            for k in ("assigned", "archived", "completed")
                        )
                    ):
                        return False
                    if not self.pack:
                        pipe.watch(RETIRE)
                        if _redis_text(pipe.lindex(RETIRE, 0)) != str(bid):
                            return False
                    pipe.multi()
                    pipe.delete(key)
                    if not self.pack:
                        pipe.lpop(RETIRE)
                    pipe.execute()
                    return True
            except WatchError:
                continue
        raise RuntimeError("SAMPLE retirement contention")

    def drain(self):
        if self.error:
            raise RuntimeError("SAMPLE journal failed") from self.error
        if not self.pack:
            while (bid := self.q.r.lindex(RETIRE, 0)) is not None:
                self.retire(bid)


def verify_journal(q, meta, first, path):
    if meta.get("journal") != path or q.r.llen(RETIRE):
        raise RuntimeError("unconfirmed SAMPLE journal")
    if next(q.r.hscan_iter(BOARD, match="bucket/*", count=256), None) is not None:
        raise RuntimeError("unretired SAMPLE receipts")
    root = Path(meta["sample_root"]).resolve()
    pack = meta["pack"] == "1"
    last = int(meta["current"]) - (meta["count"] == "0")
    with connect(path) as db:
        db.execute("CREATE TEMP TABLE files(bid INTEGER PRIMARY KEY, path TEXT)")
        manifest = Path(archive_manifest_path(str(root)))
        if pack and last >= first and manifest.exists():
            with manifest.open(encoding="utf8") as stream:
                for line in stream:
                    info = json.loads(line)
                    bid = int(info["bucket"])
                    if bid >= first:
                        db.execute(
                            "INSERT OR REPLACE INTO files VALUES (?,?)",
                            (bid, str(Path(info["archive_path"]).resolve())),
                        )
        expected = first
        for bid, n, file, size, listed in db.execute(
            "SELECT bid,n,file,size,path FROM sealed LEFT JOIN files USING(bid) ORDER BY bid"
        ):
            artifact = Path(file)
            name = format_bucket_name(bid, width=int(meta["width"]))
            # NULL records an explicitly skipped tar. A normal tar must still
            # match the manifest and the recorded, non-zero byte count.
            directory = not pack or size is None
            if (
                bid != expected
                or n <= 0
                or artifact.resolve().parent != root
                or (
                    not directory
                    and (
                        listed != file
                        or not artifact.is_file()
                        or not size
                        or size != artifact.stat().st_size
                        or artifact.name.split("__")[0].removesuffix(".tar.gz") != name
                    )
                )
                or (directory and (listed or not artifact.is_dir() or artifact.name != name))
            ):
                raise RuntimeError(f"missing SAMPLE product {expected}")
            expected += 1
        if expected != last + 1:
            raise RuntimeError(f"incomplete SAMPLE journal at {expected}")
