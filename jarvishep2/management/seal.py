"""Final, read-only reconciliation after producers, writer and packers exit."""

from __future__ import annotations

from collections import Counter
import json
from pathlib import Path

from jarvishep2.io.database import discover_samples_hdf5_shards, _open_hdf5_readonly
from jarvishep2.io.sample_bucket import archive_manifest_path, format_bucket_name
from jarvishep2.management.delivery import keys
from jarvishep2.management.general import BOARD
from jarvishep2.queue.redis_queue import ARCHIVE_QUEUE, BUCKET_READY_QUEUE, _redis_text


def persisted(database):
    """Read closed shards in chunks and reject duplicate or malformed UUIDs."""
    path = Path(database)
    shards = discover_samples_hdf5_shards(str(path.parent))
    if path.exists() and str(path) not in shards:
        shards.append(str(path))
    seen = set()
    for shard in shards:
        with _open_hdf5_readonly(shard) as handle:
            rows = handle.get("records", ())
            for offset in range(0, len(rows), 4096):
                for raw in rows[offset : offset + 4096]:
                    record = json.loads(raw)
                    uid = str(record.get("uuid") or "").strip()
                    if not uid or uid in seen:
                        raise RuntimeError(f"invalid or duplicate DATABASE UUID {uid}")
                    seen.add(uid)
    return seen


def verify_buckets(q, first, counts):
    meta = q.sample_pack_pressure()
    if not first:
        if counts:
            raise RuntimeError("unexpected SAMPLE receipts")
        return
    if any(
        int(meta.get(k, 0))
        for k in ("failed_buckets", "active_buckets", "ready_buckets")
    ) or q.r.llen(BUCKET_READY_QUEUE):
        raise RuntimeError("unfinished SAMPLE packing")
    root = Path(meta["sample_root"]).resolve()
    packing = meta["pack"] == "1"
    files = {}
    manifest = Path(archive_manifest_path(str(root)))
    if packing and manifest.exists():
        with manifest.open(encoding="utf8") as stream:
            for line in stream:
                info = json.loads(line)
                if int(info["bucket"]) >= first:
                    files[info["bucket"]] = Path(info["archive_path"]).resolve()
    for bid in range(first, int(meta["current"]) + 1):
        state = q.get_bucket_state(bid)
        expected = counts.pop(bid, 0)
        if (
            not state
            and not expected
            and bid == int(meta["current"])
            and meta["count"] == "0"
        ):
            continue
        if (
            not expected
            or any(
                state.get(key) != expected
                for key in ("assigned", "completed", "archived")
            )
            or state.get("active")
            or state.get("packing")
            or not state.get("sealed")
        ):
            raise RuntimeError(f"unsealed SAMPLE bucket {bid}")
        name = format_bucket_name(bid, width=int(meta["width"]))
        if packing:
            file = files.get(name)
            if (
                not state.get("packed")
                or not file
                or file.parent != root
                or file.name.split("__")[0].removesuffix(".tar.gz") != name
                or not file.is_file()
                or not file.stat().st_size
            ):
                raise RuntimeError(f"missing SAMPLE archive {bid}")
        elif not (root / name).is_dir():
            raise RuntimeError(f"missing SAMPLE directory {bid}")
    if counts:
        raise RuntimeError("unexpected SAMPLE bucket")


def verify(archive):
    q = archive.factory.redis
    pending, committed = keys(archive.epoch)
    board = q.r.hmget(BOARD, "epoch", "writer", "publishing")
    if (
        [_redis_text(v) for v in board[:2]] != [archive.epoch, archive.token]
        or board[2]
        or q.r.llen(pending)
        or q.r.llen(ARCHIVE_QUEUE)
    ):
        raise RuntimeError("unconfirmed archive delivery")
    durable = persisted(archive.database)
    ids = {_redis_text(uid) for uid in q.r.smembers(committed)}
    stats = q.fetch_sample_stats()
    total = int(stats.get("completed", 0)) + int(stats.get("failed", 0))
    if durable != ids | archive.prior or ids & archive.prior or len(durable) != total:
        raise RuntimeError(
            f"DATABASE reconciliation failed: durable={len(durable)} receipts={len(ids)} expected={total}"
        )
    counts = Counter(
        {
            int(_redis_text(k)[7:]): int(v)
            for k, v in q.r.hgetall(BOARD).items()
            if _redis_text(k).startswith("bucket/")
        }
    )
    verify_buckets(q, archive.first_bucket, counts)
    return len(ids)
