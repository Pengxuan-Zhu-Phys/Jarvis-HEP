"""Final, read-only reconciliation after producers, writer and packers exit."""

from __future__ import annotations

from jarvishep2.management.archive_index import reconcile
from jarvishep2.management.delivery import keys
from jarvishep2.management.general import BOARD
from jarvishep2.queue.redis_queue import ARCHIVE_QUEUE, BUCKET_READY_QUEUE, _redis_text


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
    stats = q.fetch_sample_stats()
    total = int(stats.get("completed", 0)) + int(stats.get("failed", 0))
    # Sampler checkpoint counts can lag append-only DATABASE history.
    # Verify this epoch's results independently of the historical prefix.
    count = reconcile(archive, committed, total - archive.initial_results)
    if archive.first_bucket:
        from jarvishep2.io.bucket_journal import verify_journal

        if not archive.journal:
            raise RuntimeError("missing SAMPLE journal")
        meta = q.sample_pack_pressure()
        if any(
            int(meta.get(k, 0))
            for k in ("failed_buckets", "active_buckets", "ready_buckets")
        ) or q.r.llen(BUCKET_READY_QUEUE):
            raise RuntimeError("unfinished SAMPLE packing")
        verify_journal(q, meta, archive.first_bucket, archive.journal)
    elif not archive.journal and next(q.r.hscan_iter(BOARD, match="bucket/*", count=256), None):
        raise RuntimeError("unexpected SAMPLE receipts")
    return count
