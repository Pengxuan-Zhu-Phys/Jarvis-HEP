#!/usr/bin/env python3
"""Redis-backed evaluation pool for dynesty (D13.5).

Implements the same *shape* as V1 ``JarvisFactoryAsyncPool`` (``map`` / ``submit``)
but transports work over Redis tasks + ``hep:feedback`` barriers.
"""

from __future__ import annotations

import threading
from collections.abc import Callable, Iterable, Mapping, Sequence
from concurrent.futures import Future, ThreadPoolExecutor
# Before Python 3.11 this is not the builtin TimeoutError.
from concurrent.futures import TimeoutError as FutureTimeoutError
from typing import Any

import numpy as np

from jarvishep2.sampling.stateless_batch import deterministic_sampler_uuid
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.redis_queue import RedisQueue
from jarvishep2.runtime.dispatch_wait import DispatchWait
from jarvishep2.sample import Sample


class _LoglVal:
    """Minimal LoglOutput stand-in (``.val``) for live-point init."""

    __slots__ = ("val", "blob")

    def __init__(self, v: float) -> None:
        self.val = float(v)
        self.blob = None


class RedisEvaluationPool:
    """Pool interface for dynesty: batch logL via Redis Workers.

    Parameters
    ----------
    redis :
        Connected :class:`RedisQueue`.
    build_sample :
        ``build_sample(u_or_v, uuid) -> Sample`` — create a task Sample.
    extract_logl :
        ``extract_logl(feedback_record) -> float``.
    batch_size :
        Max tasks per Redis push. The batch map waits after submitting chunks.
    njobs :
        Concurrent evolve walks, independent of Redis push size. Defaults to
        batch_size for legacy callers; nested samplers pass runtime workers.
    accepts_payload :
        Optional prior/selection predicate; rejected points return -1e300
        without publishing a task.
    on_submit :
        Called with each batch's Samples just before their tasks are pushed;
        the sampler records them for archive receipts.
    timeout :
        Seconds to wait for a full generation barrier.
    seed :
        For deterministic uuids when the input vector has no trailing uuid.

    Every pushed task gets the next ``sample_index`` from ``_call_index``;
    selection rejects get none.
    """

    def __init__(
        self,
        redis: RedisQueue,
        *,
        build_sample: Callable[[Any, str], Sample],
        extract_logl: Callable[[Mapping], float] | None = None,
        batch_size: int = 16,
        timeout: float = 3600.0,
        seed: int = 0,
        method: str = "Dynesty",
        logger=None,
        accepts_payload: Callable[[np.ndarray], bool] | None = None,
        njobs: int | None = None,
        on_submit: Callable[[list[Sample]], None] | None = None,
    ) -> None:
        self.redis = redis
        self.build_sample = build_sample
        self.extract_logl = extract_logl or _default_extract_logl
        self.batch_size = max(1, int(batch_size))
        self.timeout = float(timeout)
        self.seed = int(seed)
        self.method = str(method)
        self.njobs = max(1, int(njobs if njobs is not None else self.batch_size))
        self.accepts_payload = accepts_payload
        self.on_submit = on_submit
        self._call_index = 0
        self._index_lock = threading.Lock()
        self._waiters_lock = threading.Lock()
        self._waiters: dict[str, Future] = {}
        self._pump_lock = threading.Lock()
        self._logged_evolve_parallel = False
        if logger is not None:
            self._logger = logger
        else:
            method_label = self.method.strip() or "Dynesty"
            if method_label.lower() == "multinest":
                pool_name = "sampler.multinest.pool"
                pool_module = "Jarvis-HEP.Sampler.MultiNest.Pool"
            else:
                pool_name = "sampler.dynesty.pool"
                # Dynesty or other methods: Jarvis-HEP.Sampler.<Method>.Pool
                pool_module = f"Jarvis-HEP.Sampler.{method_label}.Pool"
            self._logger = get_jarvis_logger(
                pool_name,
                module=pool_module,
            )

    @property
    def size(self) -> int:
        return self.njobs

    def checkpoint_cursor(self) -> int | None:
        """Only called at a synchronous engine barrier, after all maps have joined."""
        with self._waiters_lock:
            return None if self._waiters else self._call_index

    def map(self, func: Callable, iterable: Iterable) -> list[Any]:
        """Map *func* over *iterable*.

        Dynesty uses the same ``pool.map`` for **prior_transform** and
        **loglikelihood**. Prior transforms must run locally (they mint uuids);
        loglikelihoods go through Redis Workers + ``hep:feedback``.

        ``SamplerArgument`` (internal ``sample()``) stays on the control
        process — each walk calls ``loglikelihood(v)`` sequentially — but the
        *queue* of walks is threaded so ``queue_size`` workers stay busy.
        Concurrent ``evaluate_logl`` calls share one BLPOP pump so one
        walk cannot steal another walk's ``hep:feedback`` record.

        D13.7: unknown call shapes raise instead of silently evaluating a
        candidate physics logL in the control process.
        """
        items = list(iterable)
        if not items:
            return []
        # Dynesty reuses pool.map for:
        #   * prior_transform (unit cube → coords[+uuid])
        #   * loglikelihood / LogLikelihood.map
        #   * internal_sampler.sample (SamplerArgument)
        # Only logL batches go remote.
        from jarvishep2.sampling.Source.Dynesty.py.dynesty.jarvis_uuid import (
            looks_uuid_augmented,
        )

        first = items[0]
        if type(first).__name__ in {"SamplerArgument"}:
            return self._map_sampler_arguments(func, items)

        is_logl = self._is_loglikelihood_callable(func)
        is_ptform = self._is_prior_transform_callable(func)
        uuid_aug = looks_uuid_augmented(first)
        # Remote only for clear logL work. Do NOT treat arbitrary non-float
        # payloads as uuid-augmented (SeedSequence in bound bootstrap).
        wants_remote = is_logl or (uuid_aug and not is_ptform)

        if wants_remote:
            if self.redis is None:
                raise RuntimeError(
                    "RedisEvaluationPool.map: loglikelihood batch requires a "
                    "connected Redis queue; refusing local physics evaluation "
                    f"(func={_callable_label(func)}, uuid_augmented={uuid_aug})"
                )
            return self._redis_batch_logl(items)

        if is_ptform:
            return [func(x) for x in items]

        # Dynesty also pool.map's bound bootstrap / expand helpers — always local.
        if self._is_dynesty_local_map_callable(func) or self._looks_like_bound_bootstrap_item(
            first
        ):
            return [func(x) for x in items]

        raise RuntimeError(
            "RedisEvaluationPool.map: ambiguous dispatch — refusing silent "
            "local fallback that could bypass Workers/calculators/Operas. "
            f"func={_callable_label(func)}, first_type={type(first).__name__}, "
            f"uuid_augmented={uuid_aug}. Expected prior_transform, "
            "LogLikelihood, uuid-augmented logL vectors, SamplerArgument, "
            "or dynesty bound-bootstrap helpers."
        )

    def _map_sampler_arguments(self, func: Callable, items: list[Any]) -> list[Any]:
        """Run dynesty ``internal_sampler.sample`` walks concurrently.

        Stock dynesty fills ``queue_size`` replacement walks via ``pool.map``.
        A serial list-comprehension leaves Workers idle: each walk's inner
        ``loglikelihood(v)`` is a blocking Redis round-trip. Threads let
        those waits overlap so ``EnvReqs.V2.workers`` stay busy.
        """
        n = len(items)
        workers = min(n, max(1, int(self.njobs)))
        if n <= 1 or workers <= 1:
            return [func(x) for x in items]
        if not self._logged_evolve_parallel:
            self._logger.info(
                "%s evolve: mapping %d SamplerArgument jobs on %d threads "
                "(evolve slots=%d); inner logL via Redis Workers",
                self.method,
                n,
                workers,
                self.njobs,
            )
            self._logged_evolve_parallel = True
        prefix = f"{str(self.method or 'nested').lower()}-evolve"
        with ThreadPoolExecutor(max_workers=workers, thread_name_prefix=prefix) as pool:
            return list(pool.map(func, items))

    @staticmethod
    def _is_loglikelihood_callable(func: Callable) -> bool:
        if type(func).__name__ == "LogLikelihood":
            return True
        # dynesty wraps user logL as _function_wrapper(name='loglikelihood')
        # and also exposes LogLikelihood.map as bound method.
        label = _callable_label(func).lower()
        if "logl" in label or label in {"loglikelihood", "loglike"}:
            return True
        return False

    @staticmethod
    def _is_prior_transform_callable(func: Callable) -> bool:
        label = _callable_label(func).lower()
        if "prior_transform" in label or label in {"ptform", "priortransform"}:
            return True
        if type(func).__name__ == "_function_wrapper":
            wname = str(getattr(func, "name", "") or "").lower()
            if "prior" in wname and "logl" not in wname:
                return True
        return False

    @staticmethod
    def _is_dynesty_local_map_callable(func: Callable) -> bool:
        """True for dynesty internal pool.map jobs that must stay local."""
        label = _callable_label(func).lower()
        markers = (
            "bootstrap",
            "expand",
            "ellipsoid",
            "unit_cube",
            "unitcube",
            "sample_path",
            "update_bound",
        )
        return any(m in label for m in markers)

    @staticmethod
    def _looks_like_bound_bootstrap_item(item: Any) -> bool:
        """Detect dynesty bound-bootstrap arg tuples: (multi, points, seed)."""
        if not isinstance(item, (tuple, list)) or len(item) < 2:
            return False
        for el in item:
            name = type(el).__name__
            if name in {"SeedSequence", "Generator", "RandomState"}:
                return True
            mod = getattr(type(el), "__module__", "") or ""
            if "numpy.random" in mod and "Generator" in name:
                return True
        return False

    def _alloc_index(self) -> int:
        with self._index_lock:
            idx = self._call_index
            self._call_index += 1
            return idx

    def _register_waiters(self, uuids: Sequence[str]) -> list[Future]:
        futs: list[Future] = []
        with self._waiters_lock:
            if len(set(uuids)) != len(uuids) or any(uuid in self._waiters for uuid in uuids):
                raise ValueError("RedisEvaluationPool received duplicate sample UUID in pending logL calls")
            for uuid in uuids:
                fut: Future = Future()
                self._waiters[uuid] = fut
                futs.append(fut)
        return futs

    def _forget_waiters(self, uuids: Sequence[str]) -> None:
        with self._waiters_lock:
            for uuid in uuids:
                self._waiters.pop(uuid, None)

    def _dispatch_feedback(self, record: Mapping[str, Any]) -> None:
        uuid = str(record.get("uuid", ""))
        with self._waiters_lock:
            fut = self._waiters.get(uuid)
            pending = len(self._waiters)
        if fut is None:
            self._logger.warning(
                "dropping unmatched hep:feedback uuid=%s "
                "(pending_waiters=%d logL=%s)",
                uuid or "<empty>",
                pending,
                record.get("logL", ""),
            )
            return
        if not fut.done():
            fut.set_result(record)

    def _pump_one_feedback(self, *, timeout: int) -> None:
        try:
            record = self.redis.pull_feedback(timeout=max(1, int(timeout)))
        except Exception:
            return
        if record is None:
            return
        self._dispatch_feedback(record)

    def _check_worker_startup(self) -> None:
        check = getattr(self.redis, "_worker_startup_check", None)
        if callable(check):
            check()

    def _wait_feedback(self, uuids: Sequence[str], futs: Sequence[Future]) -> list[Any]:
        """Wait for *uuids* without a background BLPOP thread.

        One waiting caller holds ``_pump_lock`` and drains ``hep:feedback``,
        dispatching records to any registered waiter. Other evolve threads
        block on their Future. Pumping only while waiters exist avoids an
        idle consumer stealing another pool's feedback on a shared Redis
        (tests / sequential samplers on one queue).
        """
        wait = DispatchWait(self.redis, max(1.0, self.timeout), uuids)
        pending = set(uuids)
        try:
            while pending:
                self._check_worker_startup()
                pending.difference_update(
                    uuid for uuid in list(pending) if self._waiter_done(uuid)
                )
                if not pending:
                    break
                remaining = wait.remaining(pending)
                if remaining <= 0:
                    raise TimeoutError(
                        f"RedisEvaluationPool timed out with {len(pending)} pending"
                    )
                if self._pump_lock.acquire(blocking=False):
                    try:
                        while pending:
                            self._check_worker_startup()
                            pending.difference_update(
                                uuid
                                for uuid in list(pending)
                                if self._waiter_done(uuid)
                            )
                            if not pending:
                                break
                            remaining = wait.remaining(pending)
                            if remaining <= 0:
                                raise TimeoutError(
                                    f"RedisEvaluationPool timed out with "
                                    f"{len(pending)} pending"
                                )
                            self._pump_one_feedback(
                                timeout=max(1, min(5, int(remaining)))
                            )
                    finally:
                        self._pump_lock.release()
                else:
                    uuid = next(iter(pending))
                    fut = self._waiter_future(uuid)
                    if fut is None or fut.done():
                        continue
                    try:
                        fut.result(timeout=min(0.1, remaining))
                    except FutureTimeoutError:
                        pass
            return [self.extract_logl(fut.result(timeout=0)) for fut in futs]
        finally:
            self._forget_waiters(uuids)

    def _waiter_future(self, uuid: str) -> Future | None:
        with self._waiters_lock:
            return self._waiters.get(uuid)

    def _waiter_done(self, uuid: str) -> bool:
        fut = self._waiter_future(uuid)
        return fut is None or fut.done()

    def _redis_batch_logl(self, items: list[Any]) -> list[Any]:
        pending: dict[str, int] = {}
        samples: list[Sample] = []
        results: list[Any | None] = [None] * len(items)
        seen: set[str] = set()
        for index, item in enumerate(items):
            uuid, payload = _uuid_and_payload(item)
            if uuid is not None:
                if uuid in seen:
                    raise ValueError(
                        "RedisEvaluationPool received duplicate sample UUID "
                        f"{uuid!r} in one loglikelihood batch "
                        "UUIDs must be unique per batch"
                    )
                seen.add(uuid)
            if self.accepts_payload is not None and not self.accepts_payload(payload):
                results[index] = -1.0e300
                continue
            # Only pushed tasks take a sample_index, so indices stay dense and
            # the receipt cursor covers every task allocated before an engine
            # snapshot.
            sample = self.build_sample(payload, uuid or "")
            sample_index = self._alloc_index()
            if uuid is None:
                uuid = deterministic_sampler_uuid(
                    prefix="dynesty", seed=self.seed, sample_index=sample_index
                )
            sample.uuid = uuid
            sample.sample_index = sample_index
            pending[uuid] = index
            samples.append(sample)

        ordered = [s.uuid for s in samples]
        futs = self._register_waiters(ordered)
        try:
            # Register only tasks about to be published. A large map must
            # never wait for receipts from its own unsubmitted tail.
            step = min(self.batch_size, 1024)
            for i in range(0, len(samples), step):
                chunk = samples[i : i + step]
                if self.on_submit is not None:
                    self.on_submit(chunk)
                self.redis.push_many_tasks([s.to_task_dict() for s in chunk])
            values = self._wait_feedback(ordered, futs)
        except Exception:
            self._forget_waiters(ordered)
            raise

        for uuid, val in zip(ordered, values):
            results[pending[uuid]] = val

        out: list[Any] = []
        for i, val in enumerate(results):
            if val is None:
                raise RuntimeError(f"missing feedback for sample index {i}")
            out.append(_LoglVal(float(val)))
        return out

    def evaluate_logl(self, item: Any) -> float:
        """Evaluate one point via Redis Workers (for direct loglikelihood calls).

        Dynesty's internal samplers often call ``loglikelihood(v)`` *inside*
        ``pool.map(sampler.sample, …)`` which runs on the control process. That
        path must still hit Workers — never a control-side toy logL.

        Safe to call from several evolve threads at once: waiters are keyed by
        uuid and a single pump thread owns ``hep:feedback`` BLPOP.
        """
        if self.redis is None:
            raise RuntimeError(
                "RedisEvaluationPool.evaluate_logl requires a connected Redis queue"
            )
        out = self._redis_batch_logl([item])
        val = out[0]
        return float(getattr(val, "val", val))

    def submit(self, func: Callable, item: Any):
        """Single-item submit — returns a trivial future-like holder."""
        result = self.map(func, [item])[0]

        class _F:
            def result(self_nonlocal):
                return result

        return _F()

    def close(self) -> None:
        return None

    def join(self) -> None:
        return None


def _default_extract_logl(record: dict[str, Any]) -> float:
    """Map flat feedback logL to a dynesty-safe finite (D13.8).

    Wire uses real −∞ for unusable points; dynesty paths historically expect a
    large negative finite, so convert non-finite logL to ``-1e300`` here only.
    """
    from jarvishep2.feedback_return import feedback_logl, is_unusable_logl

    logl = feedback_logl(record)
    if is_unusable_logl(logl):
        return -1.0e300
    return float(logl)


def _uuid_and_payload(item: Any) -> tuple[str | None, np.ndarray]:
    """Extract uuid (if trailing string) and numeric payload for Sample.u_coords."""
    arr = np.asarray(item, dtype=object).reshape(-1)
    if arr.size >= 2:
        last = arr[-1]
        if isinstance(last, (str, bytes, np.str_)) or type(last).__name__ == "UUID":
            uuid = str(last)
            payload = np.asarray(arr[:-1], dtype=np.float64)
            return uuid, payload
        # Non-string trailing object is not a uuid channel (do not str(SeedSequence)).
    return None, np.asarray(arr, dtype=np.float64)


def _callable_label(func: Callable) -> str:
    """Stable short name for dispatch diagnostics."""
    if type(func).__name__ == "_function_wrapper":
        return str(getattr(func, "name", "") or type(func).__name__)
    name = getattr(func, "__name__", None)
    if name:
        return str(name)
    return type(func).__name__


__all__ = ["RedisEvaluationPool"]
