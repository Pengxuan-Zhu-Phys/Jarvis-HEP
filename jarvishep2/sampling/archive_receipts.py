#!/usr/bin/env python3
"""Archive receipts: which submitted samples are durable in DATABASE."""

from __future__ import annotations

import threading
import time
from collections import OrderedDict
from itertools import islice
from collections.abc import Iterable
from typing import Any

_CONFIRM_CHUNK = 1024
_MAX_PENDING = 20_000
_MAX_BYTES = 8 * 1024 * 1024


def needs_archive_receipts(sampler) -> bool:
    """Only audited concrete samplers advance exclusively on terminal feedback."""
    from .bridson import Bridson
    from .csv_sampler import CSVSampler
    from .grid import Grid
    from .randoms import RandomS

    kind = type(sampler)
    if kind in (Bridson, CSVSampler, Grid, RandomS):
        return False
    # External subclasses can implement their own barriers. Do not inherit
    # this optimization merely by subclassing a built-in feedback sampler.
    if not kind.__module__.startswith(__package__ + "."):
        return True
    from .adaptive_bridson import AdaptiveBridsonSampler
    from .mcmc_sampler import MCMCBaseSampler

    if kind is AdaptiveBridsonSampler:
        return False
    return not (
        issubclass(kind, MCMCBaseSampler)
        and kind.run_adaptive is MCMCBaseSampler.run_adaptive
    )


class ArchiveReceipts:
    """Track submitted samples until the Archiver posts their receipts.

    The Archiver SADDs each UUID to ``hep:archived:{scan}`` after its HDF5
    batch is fsynced.  :meth:`confirm` checks only the pending UUIDs, removes
    the receipts it consumed, and returns the lowest sample index still
    pending: every submitted index below it is in DATABASE.
    """

    def __init__(self, redis: Any, scan_name: str) -> None:
        self._redis = redis
        self._scan = str(scan_name or "scan")
        self._pending: OrderedDict[int, str] = OrderedDict()
        self._next_index: int | None = None
        self._bytes = 0
        self._lock = threading.Lock()

    def add(self, samples: Iterable[Any]) -> None:
        """Record samples just before their tasks are pushed."""
        batch = {}
        size = 0
        for sample in samples:
            index = getattr(sample, "sample_index", None)
            uuid = str(getattr(sample, "uuid", "") or "").strip()
            if index is None or not uuid:
                continue
            index = int(index)
            if index in batch:
                raise ValueError("duplicate receipt index")
            batch[index] = uuid
            size += len(uuid.encode())
            if len(batch) > _MAX_PENDING or size > _MAX_BYTES:
                raise ValueError("submission batch exceeds archive receipt window")
        if not batch:
            return

        # Wait only for earlier submissions. Waiting for any part of this
        # batch would deadlock the caller before it can publish the tasks.
        deadline = time.monotonic() + 60
        while True:
            with self._lock:
                if (
                    len(self._pending) + len(batch) <= _MAX_PENDING
                    and self._bytes + size <= _MAX_BYTES
                ):
                    if any(i in self._pending for i in batch):
                        raise ValueError("receipt index still pending")
                    self._pending.update(batch)
                    self._bytes += size
                    self._next_index = max(self._next_index or 0, max(batch) + 1)
                    return
            self.confirm()
            if time.monotonic() >= deadline:
                raise TimeoutError("archive receipt window stalled")
            time.sleep(0.01)

    def pending_count(self) -> int:
        with self._lock:
            return len(self._pending)

    def confirm(self) -> int | None:
        """Rotate missing entries to the tail, visiting each index once."""
        with self._lock:
            remaining = len(self._pending)
            while remaining:
                chunk = list(
                    islice(self._pending.items(), min(_CONFIRM_CHUNK, remaining))
                )
                remaining -= len(chunk)
                missing = set(
                    self._redis.missing_archived_uuids(
                        self._scan, [uuid for _, uuid in chunk]
                    )
                )
                confirmed = [uuid for _, uuid in chunk if uuid not in missing]
                if confirmed:
                    self._redis.remove_archived_uuids(self._scan, confirmed)
                for index, uuid in chunk:
                    if uuid in missing:
                        self._pending.move_to_end(index)
                    else:
                        del self._pending[index]
                        self._bytes -= len(uuid.encode())
            return min(self._pending) if self._pending else self._next_index


__all__ = ["ArchiveReceipts", "needs_archive_receipts"]
