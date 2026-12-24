#!/usr/bin/env python3
"""Feedback-driven MCMC family samplers (D13.2 + D13.3).

Ports V1 chain science (``Sampling/Source/MCMC/*`` engines) onto
:class:`FeedbackSampler`.

**Base runtime design (independent chains)** — ToyMCMC / MCMC / AMMCMC / DRAM and
any method that leaves ``_uses_half_ensemble`` / ``_uses_pt`` false:

* single shared Redis **task** queue (workers steal freely);
* per-chain **feedback** shards (``hep:feedback:chain:{id}``);
* **async event loop**: at most one in-flight evaluation per chain; as soon as
  any chain returns, absorb it and immediately re-submit that chain;
* no generation barrier across chains (Markov order stays *inside* each chain).

Coupled methods keep the classical barrier path:

* ensemble / DE → half-ensemble generation barriers;
* PT → full barriers at temperature-exchange points.

Concrete methods only override thin hooks (``_make_engine``,
``_configure_method``, progress observers). Never imports ``jarvishep``.
"""

from __future__ import annotations

import csv
import hashlib
import os
import pickle
import time
from collections import deque
from collections.abc import Mapping, Sequence
from copy import deepcopy
from typing import Any

import numpy as np

from jarvishep2.runtime.checkpoint_process import CheckpointProcess
from jarvishep2.sampling.Source.MCMC.chain_runtime import ChainRegistry, ChainRuntime
from jarvishep2.sampling.Source.MCMC.chain_history import CHAIN_HISTORY_RAM_TAIL, ChainEvent, ChainHistory
from jarvishep2.sampling.Source.MCMC.config_contract import (
    normalize_proposal_scales,
    parse_common_chain_counts,
    parse_proposal_scale_value,
)
from jarvishep2.sampling.Source.MCMC.mcmc_chain import MCMCChain
from jarvishep2.sampling.feedback_sampler import FeedbackSampler
from jarvishep2.sampling.runtime_checkpoint import checkpoint_integrity
from jarvishep2.sampling.sample_checkpoint import FORMAT, VERSION, config_identity
from jarvishep2.sampling.sampling_utils import evaluate_selection, physical_from_u
from jarvishep2.sampling.variables import load_variables
from jarvishep2.log_kv import PermilleProgress
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.redis_queue import FEEDBACK_QUEUE, chain_feedback_queue
from jarvishep2.runtime_config import get_runtime_block
from jarvishep2.sample import Sample

_STEP_LOG_INTERVAL_SEC = 60.0
_STEP_LOG_MAX_CHAINS = 16
_LOG_COUNTER_DEFAULTS = {
    "prior_rejected": 0,
    "stage2_attempts": 0,
    "stage2_accepts": 0,
    "cov_updates": 0,
}

_FAILED_LOGL = -np.inf
_MCMC_NATIVE_STATE_FORMAT = "jarvis-hep.mcmc-native"
_MCMC_NATIVE_STATE_VERSION = 1


def _pickle_mcmc_engine(engine: Any) -> tuple[bytes, bool]:
    """Pickle one engine after detaching callbacks into the live sampler.

    Ensemble/DE engines hold a bound ``population_getter``. Pickling that
    callback would recursively capture the sampler, Redis, and logger. The
    callback is restored immediately after serialization and rebound to the
    new sampler after deserialization.
    """
    attrs = getattr(engine, "__dict__", None)
    missing = object()
    getter = missing
    had_population_getter = False
    if isinstance(attrs, dict) and "_population_getter" in attrs:
        getter = attrs.pop("_population_getter")
        had_population_getter = True
    try:
        return (
            pickle.dumps(engine, protocol=pickle.HIGHEST_PROTOCOL),
            had_population_getter,
        )
    finally:
        if isinstance(attrs, dict) and getter is not missing:
            attrs["_population_getter"] = getter


def _canonical_engine_type_name(name: str) -> str:
    """Compare engine types across the Sampling → sampling package alias."""
    return str(name).replace("jarvishep2.Sampling.", "jarvishep2.sampling.")


def _unpickle_mcmc_engine(
    blob: bytes,
    sampler: "MCMCBaseSampler",
    *,
    requires_population_getter: bool = False,
) -> Any:
    """Restore one engine and reconnect any sampler-owned population callback."""
    engine = pickle.loads(blob)
    if hasattr(engine, "_history_maxlen") and (
            not isinstance(engine._history, deque) or engine._history.maxlen != engine._history_maxlen()):
        raise ValueError("invalid adaptive chain history")
    if int(getattr(engine, "_dr_steps", 1)) > 2:
        raise ValueError("DRAM checkpoint requires unsupported dr_steps > 2")
    if requires_population_getter or type(engine).__name__ in {
        "EnsembleChain",
        "DEMCMCChain",
    }:
        engine._population_getter = sampler._population_for
    return engine

def mcmc_sample_uuid(
    *,
    method: str,
    seed: int,
    chain_id: int,
    step: int,
    stage: int,
) -> str:
    """Deterministic uuid from (method, seed, chain, step, stage) — D13 §3.3."""
    digest = hashlib.sha256(
        f"{method}:{int(seed)}:{int(chain_id)}:{int(step)}:{int(stage)}".encode("utf-8")
    ).hexdigest()
    return (
        f"{digest[0:8]}-{digest[8:12]}-{digest[12:16]}-{digest[16:20]}-{digest[20:32]}"
    )


class MCMCBaseSampler(FeedbackSampler):
    """Common feedback/checkpoint runtime for one concrete MCMC sampler.

    Concrete methods live in separate modules and override the small method
    hooks below (configuration, engine construction, ensemble/temperature
    capabilities). The base class owns transport, the independent-chain async
    pipeline (base design), barrier mode for coupled methods, checkpointing,
    diagnostics, and shared MH bookkeeping.

    **Contract for new independent MCMC methods**

    1. Subclass ``MCMCBaseSampler`` (or a thin science base like AM).
    2. Set ``method`` and implement ``_make_engine`` (+ optional Bounds hooks).
    3. Leave ``_uses_half_ensemble`` / ``_uses_pt`` False — the async per-chain
       pipeline is the default (and only) independent-chain design.
    4. Optional observers: ``_on_run_started``, ``_on_generation_completed``
       (fires after each absorbed transition in async mode). The base class
       already emits Jarvis ``PermilleProgress`` from these hooks; overrides
       must call ``super()`` so scan progress stays in ``sampler.log``.
    """

    method = "MCMC"
    uses_sample_checkpoint = True
    _checkpoint_saved_attributes = frozenset(
        {
            "method",
            "_pending_uuids",
            "_seed",
            "_generation",
            "_on_failure",
            "_uuid_to_meta",
            "_finished",
            "_total_accepted",
            "_total_proposed",
            "_failed_uuids",
            "_total_failed",
            "_summary",
            "_log_counters",
        }
    )
    _checkpoint_excluded_attributes = frozenset(
        {
            "_logger",
            "vars",
            "_dim",
            "_nchains",
            "_niters",
            "_proposal_scales",
            "_selectionexp",
            "_registry",
            "_seed_seq",
            "_batch_size",
            "_pickle_writer",
            "_config_id",
            "_checkpoint_integrity",
            "_submit_progress",
            "_history_csv_handle",
            "_history_csv_writer",
            "_history_csv_header_written",
            "_last_step_log_at",
        }
    )

    def __init__(self) -> None:
        super().__init__()
        self.method = str(type(self).method)
        self._logger = get_jarvis_logger(f"sampler.{self.method.lower()}")
        self.vars: list = []
        self._mapper_pipeline = None
        self._dim = 0
        self._nchains = 1
        self._niters = 1
        self._proposal_scales: float | list[float] = 0.1
        self._selectionexp: str | None = None
        self._registry: ChainRegistry | None = None
        self._uuid_to_meta: dict[str, dict[str, int]] = {}
        self._finished = False
        self._total_accepted = 0
        self._total_proposed = 0
        self._failed_uuids: deque[str] = deque(maxlen=256)
        self._total_failed = 0
        self._summary: dict[str, Any] | None = None
        # Counters for the step line and the summary table (sampler.log only).
        self._log_counters: dict[str, int] = dict(_LOG_COUNTER_DEFAULTS)
        self._last_step_log_at = 0.0
        self._pickle_writer: CheckpointProcess | None = None
        self._config_id = ""
        self._checkpoint_integrity: dict[str, Any] = {}
        self._submit_progress: PermilleProgress | None = None
        self._history_csv_handle: Any = None
        self._history_csv_writer: Any = None
        self._history_csv_header_written = False

    # ------------------------------------------------------------------ config
    def set_config(self, config_info: Mapping[str, Any]) -> None:
        super().set_config(config_info)
        sampling = dict(self.config.get("Sampling") or {})
        runtime = get_runtime_block(self.config)
        self.vars = load_variables(self.config)
        from jarvishep2.mapper import MapperPipeline

        self._mapper_pipeline = MapperPipeline.from_config(self.config)
        self._dim = len(self.vars)
        if self._dim < 1:
            raise ValueError(f"{self.method} requires at least one Sampling.Variable")
        bounds = sampling.get("Bounds") or {}
        if not isinstance(bounds, Mapping):
            raise ValueError("Sampling.Bounds must be a mapping for MCMC methods")
        self._nchains, self._niters = parse_common_chain_counts(bounds)
        self._proposal_scales = parse_proposal_scale_value(bounds, default=0.1)
        self._selectionexp = sampling.get("selection")
        # seed lives under Bounds only.
        seed = int(bounds.get("seed", 0) or 0)
        workers = int(runtime.get("workers", 1) or 1)
        self._batch_size = max(1, int(runtime.get("batch_size", workers) or workers))
        self._init_seed_sequence(seed)
        on_fail = bounds.get("on_failure", sampling.get("on_failure", "reject"))
        self._on_failure = str(on_fail or "reject").lower()
        if self._on_failure not in {"reject", "halt"}:
            raise ValueError("Sampling.Bounds.on_failure must be reject or halt")
        if self._nchains < workers:
            self._logger.warning(
                "%s: chains (%d) < workers (%d) — workers may idle; "
                "prefer chains >= workers for the async pipeline",
                self.method,
                self._nchains,
                workers,
            )

        self._configure_method(bounds)
        self._submit_progress = None

    def _normalize_scales(self) -> list[float]:
        return normalize_proposal_scales(
            self._proposal_scales,
            nchains=self._nchains,
            sampler_method=self.method,
        )

    def _configure_method(self, bounds: Mapping[str, Any]) -> None:
        """Apply method-specific Bounds configuration in a concrete subclass."""
        return None

    def _progress_total(self) -> int:
        return max(1, int(self._nchains) * int(self._niters))

    def _progress_done(self) -> int:
        registry = self._ensure_registry()
        return sum(max(0, int(chain.engine.iterations)) for chain in registry.all())

    def _progress_extra(self) -> str:
        registry = self._ensure_registry()
        max_iteration = max(
            (int(chain.engine.iterations) for chain in registry.all()),
            default=0,
        )
        role = "replicas" if self._uses_pt() else "chains"
        extra = f"{role}={self._nchains} iterations={max_iteration}/{self._niters}"
        if self._uses_pt():
            extra += (
                f" swaps={int(getattr(self, '_swap_accepts', 0))}/"
                f"{int(getattr(self, '_swap_attempts', 0))}"
            )
        proposed = int(self._total_proposed)
        if proposed:
            extra += f" accept_rate={self._total_accepted / proposed:.4f}"
        return extra

    def _config_rows(self) -> list[tuple[str, Any]]:
        """Method-specific knobs for the settings table."""
        rows: list[tuple[str, Any]] = []
        if self._uses_pt():
            rows.append(("temperature ladder", list(getattr(self, "_temperature_ladder", []))))
            rows.append(("exchange interval", int(getattr(self, "_exchange_interval", 1))))
        stretch_a = getattr(self, "_stretch_a", None)
        if stretch_a is not None:
            rows.append(("stretch a", stretch_a))
        if hasattr(self, "_de_gamma"):
            rows.append(("DE gamma", self._de_gamma))
            rows.append(("DE noise", self._de_noise))
            rows.append(("DE crossover", self._de_crossover))
        if hasattr(self, "_adapt_enabled"):
            rows.append(("adaptation", "on" if self._adapt_enabled else "off"))
            rows.append(("adaptation starts at step", self._adapt_start_iter))
            rows.append(("adaptation window", self._adapt_window))
        if hasattr(self, "_dr_steps"):
            rows.append(("delayed-rejection stages", self._dr_steps))
        return rows

    def log_settings_rows(self) -> list[tuple[str, Any]]:
        role = "replicas" if self._uses_pt() else "chains"
        rows: list[tuple[str, Any]] = [
            (role, self._nchains),
            ("iterations per chain", self._niters),
            ("total transitions", self._progress_total()),
            ("proposal scale", self._proposal_scales),
            ("on failure", getattr(self, "_on_failure", "reject")),
        ]
        if self._selectionexp:
            rows.append(("selection", self._selectionexp))
        rows.extend(self._config_rows())
        return rows

    def log_summary_rows(self) -> list[tuple[str, Any]]:
        counters = self._log_counters
        proposed = int(self._total_proposed)
        rows: list[tuple[str, Any]] = [
            ("proposed", proposed),
            ("accepted", int(self._total_accepted)),
            (
                "acceptance rate",
                f"{self._total_accepted / proposed:.4f}" if proposed else "n/a",
            ),
            ("rejected outside the prior", int(counters.get("prior_rejected", 0))),
            ("failed evaluations", int(self._total_failed)),
        ]
        rows.extend(self._step_counter_rows())
        summary = self._summary or {}
        if summary.get("rhat_logl") is not None:
            rows.append(("R-hat (logL)", f"{float(summary['rhat_logl']):.4f}"))
        if summary.get("ess_logl_mean") is not None:
            rows.append(("mean ESS (logL)", f"{float(summary['ess_logl_mean']):.1f}"))
        for key, path in dict(summary.get("diagnostics") or {}).items():
            rows.append((f"diagnostics {key}", path))
        return rows

    def log_stop_reason(self) -> str | None:
        if self._finished:
            return "all chains finished"
        return None

    def _step_counter_rows(self) -> list[tuple[str, Any]]:
        counters = self._log_counters
        rows: list[tuple[str, Any]] = []
        if self._uses_pt():
            rows.append(
                (
                    "swaps accepted",
                    f"{int(getattr(self, '_swap_accepts', 0))} / "
                    f"{int(getattr(self, '_swap_attempts', 0))}",
                )
            )
        if hasattr(self, "_dr_steps"):
            rows.append(
                (
                    "stage-2 accepted",
                    f"{int(counters.get('stage2_accepts', 0))} / "
                    f"{int(counters.get('stage2_attempts', 0))}",
                )
            )
        if hasattr(self, "_adapt_enabled"):
            rows.append(("covariance updates", int(counters.get("cov_updates", 0))))
        return rows

    def _maybe_log_step(self, *, force: bool = False) -> None:
        """Time-based S5 step line: steps and acceptance per chain."""
        now = time.monotonic()
        if not force:
            if not self._last_step_log_at:
                self._last_step_log_at = now
                return
            if now - self._last_step_log_at < _STEP_LOG_INTERVAL_SEC:
                return
        self._last_step_log_at = now
        chains = list(self._ensure_registry().all())
        if not chains:
            return
        steps = [int(chain.engine.iterations) for chain in chains]
        rates = []
        for chain in chains[:_STEP_LOG_MAX_CHAINS]:
            total = int(chain.accepted) + int(chain.rejected)
            rate = f"{int(chain.accepted) / total:.2f}" if total else "n/a"
            rates.append(f"{chain.chain_id}: {rate}")
        if len(chains) > _STEP_LOG_MAX_CHAINS:
            rates.append(f"… {len(chains) - _STEP_LOG_MAX_CHAINS} more")
        parts = [
            f"steps -> {min(steps)}..{max(steps)} / {self._niters}",
            f"accept rate -> {', '.join(rates)}",
        ]
        parts.extend(f"{key} -> {value}" for key, value in self._step_counter_rows())
        self._logger.info("%s Chains -> %s", self.method, " | ".join(parts))

    def _observed_progress(self) -> int:
        done = self._progress_done()
        policy = getattr(self, "_checkpoint_policy", None)
        if policy is not None and policy.enabled is None:
            policy.observe(done, self._progress_total(), self._finished)
        return done

    def _ensure_progress(self) -> None:
        total = self._progress_total()
        if self._submit_progress is not None and self._submit_progress.total == total:
            return
        self._submit_progress = PermilleProgress(
            self._logger,
            total=total,
            label=f"{self.method} transitions completed",
        )
        self._submit_progress.update(
            self._observed_progress(),
            extra=self._progress_extra(),
            force=True,
        )

    def _emit_progress(self) -> None:
        """Record transition milestones in the sampler log."""
        self._ensure_progress()
        assert self._submit_progress is not None
        self._submit_progress.update(
            self._observed_progress(),
            extra=self._progress_extra(),
        )
        self._maybe_log_step()

    def _on_run_started(self) -> None:
        """Hook for runtime observers. Base emits scan progress; call super()."""
        self._ensure_progress()
        self._last_step_log_at = time.monotonic()

    def _on_generation_completed(self) -> None:
        """Hook after a generation is absorbed. Base emits scan progress."""
        self._retain_in_flight_submitted_uuids()
        self._flush_history_csv()
        self._emit_progress()

    def _on_runtime_state_imported(self) -> None:
        """Reset process-local observers after checkpoint state is restored."""
        self._submit_progress = None

    def _export_method_state(self) -> dict[str, Any]:
        """Return checkpoint fields owned by the concrete sampler."""
        return {}

    def _import_method_state(self, state: Mapping[str, Any]) -> None:
        """Restore checkpoint fields owned by the concrete sampler."""
        return None

    def _export_native_mcmc_state(self) -> bytes | None:
        """Serialize chain engines/history without Redis or sampler callbacks."""
        registry = self._ensure_registry()
        chains: list[dict[str, Any]] = []
        try:
            for chain in registry.all():
                engine = chain.engine
                engine_blob, requires_population_getter = _pickle_mcmc_engine(engine)
                chains.append(
                    {
                        "chain_id": int(chain.chain_id),
                        "temperature": float(chain.temperature),
                        "is_cold": bool(chain.is_cold),
                        "iter": int(chain.iter),
                        "accepted": int(chain.accepted),
                        "rejected": int(chain.rejected),
                        "window_iter": int(chain.window_iter),
                        "last_logl": chain.last_logl,
                        "open_stage": chain.open_stage,
                        "meta": dict(chain.meta),
                        "history": chain.history,
                        "engine_type": (
                            f"{type(engine).__module__}.{type(engine).__qualname__}"
                        ),
                        "engine_blob": engine_blob,
                        "requires_population_getter": requires_population_getter,
                    }
                )
            exchange_rng = getattr(self, "_exchange_rng", None)
            payload = {
                "format": _MCMC_NATIVE_STATE_FORMAT,
                "version": _MCMC_NATIVE_STATE_VERSION,
                "method": self.method,
                "generation": int(self._generation),
                "chains": chains,
                "method_state": self._export_method_state(),
                "exchange_rng_state": (
                    None
                    if exchange_rng is None
                    else exchange_rng.bit_generator.state
                ),
            }
            return pickle.dumps(payload, protocol=pickle.HIGHEST_PROTOCOL)
        except Exception as exc:
            self._logger.warning(
                "%s: native MCMC checkpoint pickle failed; using explicit state: %s",
                self.method,
                exc,
            )
            return None

    def _import_native_mcmc_state(self, blob: bytes) -> bool:
        """Restore native chain state and rebind sampler-owned callbacks."""
        try:
            payload = pickle.loads(blob)
            if not isinstance(payload, Mapping):
                raise ValueError("native MCMC checkpoint is not a mapping")
            if payload.get("format") != _MCMC_NATIVE_STATE_FORMAT:
                raise ValueError("unknown native MCMC checkpoint format")
            if int(payload.get("version", -1)) != _MCMC_NATIVE_STATE_VERSION:
                raise ValueError("unsupported native MCMC checkpoint version")
            if str(payload.get("method", self.method)) != self.method:
                raise ValueError("native MCMC checkpoint method mismatch")

            raw_chains = list(payload.get("chains") or [])
            chains: list[ChainRuntime] = []
            for item in raw_chains:
                if not isinstance(item, Mapping):
                    raise ValueError("native MCMC chain entry is not a mapping")
                engine_blob = item.get("engine_blob")
                if not isinstance(engine_blob, (bytes, bytearray)):
                    raise ValueError("native MCMC chain is missing engine blob")
                engine = _unpickle_mcmc_engine(
                    bytes(engine_blob),
                    self,
                    requires_population_getter=bool(
                        item.get("requires_population_getter", False)
                    ),
                )
                engine_type = (
                    f"{type(engine).__module__}.{type(engine).__qualname__}"
                )
                stored_type = str(item.get("engine_type", engine_type))
                if _canonical_engine_type_name(stored_type) != _canonical_engine_type_name(
                    engine_type
                ):
                    raise ValueError("native MCMC engine type mismatch")
                history = item.get("history")
                if history is None:
                    history = ChainHistory()
                elif not isinstance(history, ChainHistory):
                    raise ValueError("native MCMC chain history is invalid")
                chains.append(
                    ChainRuntime(
                        chain_id=int(item.get("chain_id", 0)),
                        engine=engine,
                        temperature=float(item.get("temperature", 1.0)),
                        is_cold=bool(item.get("is_cold", False)),
                        iter=int(item.get("iter", 0) or 0),
                        accepted=int(item.get("accepted", 0) or 0),
                        rejected=int(item.get("rejected", 0) or 0),
                        window_iter=int(item.get("window_iter", 0) or 0),
                        last_logl=item.get("last_logl"),
                        history=history,
                        meta=dict(item.get("meta") or {}),
                        open_stage=item.get("open_stage"),
                    )
                )
            if not chains:
                raise ValueError("native MCMC checkpoint has no chains")
            self._registry = ChainRegistry(chains)

            method_state = payload.get("method_state")
            if isinstance(method_state, Mapping):
                self._import_method_state(method_state)
            exchange_rng_state = payload.get("exchange_rng_state")
            if self._uses_pt():
                if exchange_rng_state is None:
                    raise ValueError("native checkpoint has no PT exchange RNG")
                self._exchange_rng = np.random.default_rng()
                self._exchange_rng.bit_generator.state = exchange_rng_state
            return True
        except Exception as exc:
            self._logger.warning(
                "%s: native MCMC checkpoint restore failed; using explicit state: %s",
                self.method,
                exc,
            )
            return False

    def configure_checkpoint(self, *, checkpoint_file: str, writer: CheckpointProcess) -> None:
        self._checkpoint_file = checkpoint_file
        self._pickle_writer = writer
        self._config_id = config_identity(self.config)
        self._checkpoint_integrity = checkpoint_integrity(self.config)
        self.save_checkpoint(force=True)

    def save_checkpoint(self, *, force: bool = False) -> bool:
        """Submit a detached snapshot from a completed sampler transition."""
        writer = self._pickle_writer
        policy = getattr(self, "_checkpoint_policy", None)
        if policy is not None:
            force = force and policy.writer is not None
        if writer is None or (not force and not writer.requested()):
            return False
        if force and not writer.wait():
            return False
        if not writer.available():
            return False
        history = {}
        if policy is not None:
            self._validate_checkpoint_boundary()
            self._flush_history_csv()
            path = self._history_csv_path()
            history["_history_end"] = os.path.getsize(path) if path and os.path.isfile(path) else 0
        return writer.submit({
            **history,
            "format": FORMAT,
            "version": VERSION,
            "method": self.method.lower(),
            "config_id": self._config_id,
            "integrity": self._checkpoint_integrity,
            "sampler_state": self.checkpoint_state(),
        })

    def _uses_half_ensemble(self) -> bool:
        return False

    def _uses_pt(self) -> bool:
        return False

    def _chains_are_independent(self) -> bool:
        """True when chains share no cross-chain science barrier."""
        return not self._uses_half_ensemble() and not self._uses_pt()

    def _uses_async_chain_pipeline(self) -> bool:
        """Per-chain 1-inflight event loop — base design for independent chains."""
        return self._chains_are_independent()

    def _uses_sharded_feedback(self) -> bool:
        """Per-chain feedback shards — base design with the async pipeline."""
        return self._chains_are_independent()

    def _feedback_queue_for_chain(self, chain_id: int) -> str:
        return chain_feedback_queue(int(chain_id))

    def _pending_feedback_queues(self) -> list[str]:
        """Feedback lists that may currently hold a pending result."""
        if not self._uses_sharded_feedback():
            return [FEEDBACK_QUEUE]
        queues: list[str] = []
        seen: set[str] = set()
        for uuid in self._pending_uuids:
            meta = self._uuid_to_meta.get(str(uuid))
            if meta is None:
                continue
            key = self._feedback_queue_for_chain(int(meta["chain_id"]))
            if key not in seen:
                seen.add(key)
                queues.append(key)
        return queues or [FEEDBACK_QUEUE]

    def _inflight_chain_ids(self) -> set[int]:
        out: set[int] = set()
        for uuid in self._pending_uuids:
            meta = self._uuid_to_meta.get(str(uuid))
            if meta is not None:
                out.add(int(meta["chain_id"]))
        return out

    def _ready_chain_ids(self) -> list[int]:
        """Chains that can accept a new proposal (no in-flight evaluation)."""
        inflight = self._inflight_chain_ids()
        ready: list[int] = []
        for chain in self._ensure_registry().all():
            cid = int(chain.chain_id)
            if cid in inflight:
                continue
            if int(chain.engine.iterations) >= int(chain.engine.n_iterations):
                continue
            ready.append(cid)
        return ready

    def _population_for(self, chain_id: int) -> list[np.ndarray]:
        """Complementary population for ensemble / DE moves.

        Partners are held fixed in the other half during a half-step. PTEnsemble
        can select a different temperature: the conditional target still uses
        this chain's beta, and EnsembleChain includes the stretch Jacobian.
        """
        assert self._registry is not None
        ids = self._registry.ids()
        mid = max(1, len(ids) // 2)
        if int(chain_id) < mid:
            partner_ids = [j for j in ids if j >= mid]
        else:
            partner_ids = [j for j in ids if j < mid]
        out: list[np.ndarray] = []
        for j in partner_ids:
            eng = self._registry.get(j).engine
            if eng is None:
                continue
            out.append(np.asarray(eng.param, dtype=float))
        return out

    def _make_engine(self, chain_id: int, scale: float, rng: np.random.Generator):
        initial = rng.random(self._dim)
        return MCMCChain(initial, scale, self._niters, rng=rng)

    def _ensure_registry(self) -> ChainRegistry:
        if self._registry is not None:
            return self._registry
        root = self._ensure_seed_sequence()
        # One child SeedSequence per chain → worker-count-independent trajectories.
        n_spawn = self._nchains + (1 if self._uses_pt() else 0)
        children = root.spawn(max(1, n_spawn))
        scales = self._normalize_scales()
        ladder = (
            list(self._temperature_ladder)
            if self._uses_pt()
            else [1.0] * self._nchains
        )
        cold_temp = min(ladder) if ladder else 1.0
        cold_idx = 0
        for ii, temp in enumerate(ladder):
            if float(temp) == float(cold_temp):
                cold_idx = ii
                break
        chains: list[ChainRuntime] = []
        for cid in range(self._nchains):
            rng = np.random.default_rng(children[cid])
            engine = self._make_engine(cid, scales[cid], rng)
            chains.append(
                ChainRuntime(
                    chain_id=cid,
                    engine=engine,
                    temperature=float(ladder[cid] if cid < len(ladder) else 1.0),
                    is_cold=(cid == cold_idx),
                    open_stage=None,
                )
            )
        self._registry = ChainRegistry(chains)
        if self._uses_pt() and self._exchange_rng is None:
            self._exchange_rng = np.random.default_rng(children[self._nchains])
        return self._registry

    # --------------------------------------------------------------- proposals
    def _propose_u_for_chain(self, chain: ChainRuntime, stage: int) -> np.ndarray:
        engine = chain.engine
        if hasattr(engine, "propose_stage"):
            u = np.asarray(engine.propose_stage(stage), dtype=np.float64)
        else:
            if stage != 0:
                raise RuntimeError(f"{self.method} does not support stage={stage}")
            u = np.asarray(next(engine), dtype=np.float64)
        return u

    def _build_chain_sample(
        self, chain: ChainRuntime, stage: int, u: np.ndarray
    ) -> Sample:
        step = int(chain.engine.iterations)
        uuid = mcmc_sample_uuid(
            method=self.method,
            seed=self._seed,
            chain_id=chain.chain_id,
            step=step,
            stage=stage,
        )
        sample = self._build_sample(u)
        sample.uuid = uuid
        # MCMC wire contract (control → Redis task → Worker):
        #   uuid + u_coords + chain_id [+ step/stage] (+ optional feedback_queue)
        # Observables do *not* cross Redis; the Worker stamps identity into
        # sample info / DATABASE after bind_params (Sample.apply_mcmc_identity).
        sample.chain_id = int(chain.chain_id)
        sample.step = int(step)
        sample.stage = int(stage)
        if self._uses_sharded_feedback():
            sample.feedback_queue = self._feedback_queue_for_chain(chain.chain_id)
        else:
            sample.feedback_queue = None
        self._uuid_to_meta[uuid] = {
            "chain_id": int(chain.chain_id),
            "step": int(step),
            "stage": int(stage),
        }
        return sample

    def _half_chain_ids(self, half: int) -> list[int]:
        ids = self._ensure_registry().ids()
        mid = max(1, len(ids) // 2)
        if int(half) == 0:
            return [i for i in ids if i < mid]
        return [i for i in ids if i >= mid]

    def _propose_for_stages(
        self,
        *,
        stages: str,
        chain_ids: Sequence[int] | None = None,
    ) -> list[Sample]:
        """Build proposals.

        ``stages``:
          * ``"step"`` — stage-0 for every unfinished chain whose open_stage is
            idle (``None``); starts a new Metropolis step for that chain.
          * ``"followup"`` — only delayed-rejection stages (``open_stage > 0``).

        ``chain_ids``: optional subset (half-ensemble); default = all chains.
        """
        registry = self._ensure_registry()
        allowed = None if chain_ids is None else {int(c) for c in chain_ids}
        samples: list[Sample] = []
        for chain in registry.all():
            if allowed is not None and int(chain.chain_id) not in allowed:
                continue
            engine = chain.engine
            if engine.iterations >= engine.n_iterations:
                chain.open_stage = None
                continue
            if stages == "followup":
                if chain.open_stage is None or int(chain.open_stage) <= 0:
                    continue
                stage = int(chain.open_stage)
            else:
                # New step: skip chains still mid delayed-rejection.
                if chain.open_stage is not None and int(chain.open_stage) > 0:
                    continue
                stage = 0
                chain.open_stage = 0
            u = self._propose_u_for_chain(chain, stage)
            sample = self._build_chain_sample(chain, stage, u)
            valid = bool(np.all(np.isfinite(u) & (u >= 0.0) & (u <= 1.0)))
            if valid and self._selectionexp:
                valid = evaluate_selection(
                    self._selectionexp,
                    physical_from_u(u, self.vars, self._mapper_pipeline),
                    context=self._expression_context,
                )
            if valid:
                samples.append(sample)
            else:
                # A prior/selection rejection is a real Markov step, not a
                # redraw or a failed calculator. No invalid task reaches Redis.
                self.absorb_generation([{
                    "uuid": sample.uuid, "logL": -np.inf, "prior_rejected": True,
                }])
        return samples

    def propose_generation(self) -> Sequence[Sample] | None:
        """Propose stage-0 for the next Metropolis step across active chains."""
        samples = self._propose_for_stages(stages="step")
        if not samples and self._all_finished():
            return None
        return samples

    # ----------------------------------------------------------------- absorb
    def _extract_logl(self, record: Mapping[str, Any]) -> float | None:
        """Read the worker score. A typed terminal −∞ is a valid rejection."""
        from jarvishep2.feedback_return import (
            LIKELIHOOD_FEEDBACK_VERSION,
            WIRE_LOGL_KEY,
            feedback_logl,
            is_unusable_logl,
            normalize_feedback_record,
            terminal_log_density,
        )

        if LIKELIHOOD_FEEDBACK_VERSION in record:
            return terminal_log_density(record)
        flat = normalize_feedback_record(record)
        if WIRE_LOGL_KEY not in flat:
            return None
        logl = feedback_logl(flat)
        if is_unusable_logl(logl):
            return None
        return float(logl)

    def absorb_generation(self, results: Sequence[Mapping[str, Any]]) -> None:
        registry = self._ensure_registry()
        # Deterministic absorb order (not worker arrival order).
        ordered = sorted(
            results,
            key=lambda r: (
                self._uuid_to_meta.get(str(r.get("uuid", "")), {}).get("chain_id", 10**9),
                self._uuid_to_meta.get(str(r.get("uuid", "")), {}).get("stage", 0),
            ),
        )
        for record in ordered:
            uuid = str(record.get("uuid", ""))
            meta = self._uuid_to_meta.get(uuid)
            if meta is None:
                continue
            chain = registry.get(int(meta["chain_id"]))
            stage = int(meta["stage"])
            if record.get("prior_rejected", False):
                self._log_counters["prior_rejected"] = (
                    int(self._log_counters.get("prior_rejected", 0)) + 1
                )
            logl = self._extract_logl(record)
            if logl is None and not record.get("prior_rejected", False):
                self._total_failed += 1
                self._failed_uuids.append(uuid)
                if self._on_failure == "halt":
                    raise RuntimeError(
                        f"{self.method}: Failed sample {uuid} with on_failure=halt"
                    )
            if logl is None:
                logl = _FAILED_LOGL
            beta = 1.0
            if chain.temperature > 0:
                beta = 1.0 / float(chain.temperature)
            engine = chain.engine
            self._total_proposed += 1
            cov_before = getattr(engine, "_cov", None)
            if hasattr(engine, "consume_stage_result"):
                outcome = engine.consume_stage_result(stage, logl, beta=beta)
                accepted = bool(outcome.get("accepted", False))
                if stage >= 1:
                    self._bump_counter("stage2_attempts")
                    if accepted:
                        self._bump_counter("stage2_accepts")
                if accepted:
                    self._total_accepted += 1
                    chain.accepted += 1
                else:
                    chain.rejected += 1
                if outcome.get("iteration_done"):
                    chain.iter = int(engine.iterations)
                    chain.last_logl = getattr(engine, "last_loglikelihood", logl)
                    # Idle until the outer loop starts the next step.
                    chain.open_stage = None
                    chain.window_iter = int(chain.window_iter) + 1
                    self._record_chain_event(chain, accepted=accepted)
                else:
                    next_stage = outcome.get("next_stage")
                    chain.open_stage = (
                        int(next_stage) if next_stage is not None else None
                    )
            else:
                accepted = bool(engine.update(logl, beta=beta))
                if accepted:
                    self._total_accepted += 1
                    chain.accepted += 1
                else:
                    chain.rejected += 1
                chain.iter = int(engine.iterations)
                chain.last_logl = getattr(engine, "last_loglikelihood", logl)
                chain.open_stage = None
                chain.window_iter = int(chain.window_iter) + 1
                self._record_chain_event(chain, accepted=accepted)
            if cov_before is not None and getattr(engine, "_cov", None) is not cov_before:
                self._bump_counter("cov_updates")
            self._uuid_to_meta.pop(uuid, None)

    def _bump_counter(self, key: str) -> None:
        self._log_counters[key] = int(self._log_counters.get(key, 0)) + 1

    def _task_result_dir(self) -> str:
        return str(
            self.config.get("task_result_dir")
            or (self.config.get("Runtime") or {}).get("task_result_dir")
            or ""
        ).strip()

    def _record_chain_event(self, chain: ChainRuntime, *, accepted: bool) -> None:
        """Append a RAM-tail event and stream the diagnostic CSV row.

        Proposal coordinates stay in DATABASE samples.hdf5 — they are not
        kept on the ChainEvent (object overhead dominated iDM-scale RAM).
        """
        chain.history.append_from_values(
            iter=chain.iter,
            state="UPDATE",
            proposal=None,
            logl=chain.last_logl,
            accepted=accepted,
            temperature=chain.temperature,
        )
        event = chain.history.last()
        if event is not None:
            self._stream_history_event(int(chain.chain_id), event)

    def _history_csv_path(self) -> str | None:
        task_dir = self._task_result_dir()
        if not task_dir:
            return None
        from jarvishep2.sampling.diagnostics_export import chain_history_csv_path

        return chain_history_csv_path(task_dir)

    def _ensure_history_csv(self) -> Any:
        if self._history_csv_writer is not None:
            return self._history_csv_writer
        path = self._history_csv_path()
        if path is None:
            return None
        os.makedirs(os.path.dirname(path), exist_ok=True)
        exists = os.path.isfile(path) and os.path.getsize(path) > 0
        handle = open(path, "a", encoding="utf-8", newline="")
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "chain_id",
                "step",
                "accepted",
                "weight",
                "logl",
                "temperature",
                "state",
            ],
            extrasaction="ignore",
        )
        if not exists:
            writer.writeheader()
            self._history_csv_header_written = True
        self._history_csv_handle = handle
        self._history_csv_writer = writer
        return writer

    def _stream_history_event(self, chain_id: int, event: ChainEvent) -> None:
        writer = self._ensure_history_csv()
        if writer is None:
            return
        accepted = bool(event.accepted)
        writer.writerow(
            {
                "chain_id": int(chain_id),
                "step": int(event.iter),
                "accepted": int(accepted),
                "weight": 1 if accepted else 0,
                "logl": "" if event.logl is None else event.logl,
                "temperature": float(event.temperature),
                "state": str(event.state),
            }
        )

    def _flush_history_csv(self) -> None:
        handle = self._history_csv_handle
        if handle is not None:
            handle.flush()

    def _close_history_csv(self) -> None:
        handle = self._history_csv_handle
        if handle is not None:
            try:
                handle.flush()
                handle.close()
            except Exception:
                pass
        self._history_csv_handle = None
        self._history_csv_writer = None

    def _needs_stage_followup(self, chain_ids: Sequence[int] | None = None) -> bool:
        registry = self._ensure_registry()
        allowed = None if chain_ids is None else {int(c) for c in chain_ids}
        for chain in registry.all():
            if allowed is not None and int(chain.chain_id) not in allowed:
                continue
            if chain.open_stage is not None and int(chain.open_stage) > 0:
                if chain.engine.iterations < chain.engine.n_iterations:
                    return True
        return False

    def _all_finished(self) -> bool:
        registry = self._ensure_registry()
        return all(
            chain.engine.iterations >= chain.engine.n_iterations
            for chain in registry.all()
        )

    # ----------------------------------------------------------------- PT swap
    def _pair_chain_ids(self) -> list[tuple[int, int]]:
        ids = self._ensure_registry().ids()
        if len(ids) < 2:
            return []
        offset = int(self._exchange_offset) % len(ids)
        rotated = ids[offset:] + ids[:offset]
        pairs: list[tuple[int, int]] = []
        for ii in range(0, len(rotated) - 1, 2):
            pairs.append((rotated[ii], rotated[ii + 1]))
        self._exchange_offset = (self._exchange_offset + 1) % max(len(ids), 1)
        return pairs

    def _swap_acceptance(
        self, logl1: float, temp1: float, logl2: float, temp2: float
    ) -> bool:
        beta1 = 1.0 / float(temp1) if float(temp1) > 0 else 1.0
        beta2 = 1.0 / float(temp2) if float(temp2) > 0 else 1.0
        delta = (beta1 - beta2) * (float(logl2) - float(logl1))
        if delta >= 0.0:
            return True
        rng = self._exchange_rng or np.random.default_rng()
        return bool(rng.random() < np.exp(np.clip(delta, -700.0, 0.0)))

    def _attempt_swap(self, cid1: int, cid2: int) -> bool:
        registry = self._ensure_registry()
        chain1 = registry.get(cid1)
        chain2 = registry.get(cid2)
        if chain1.last_logl is None or chain2.last_logl is None:
            return False
        accepted = self._swap_acceptance(
            float(chain1.last_logl),
            chain1.temperature,
            float(chain2.last_logl),
            chain2.temperature,
        )
        if not accepted:
            return False
        # Swap state (params + logL); temperatures stay on the ladder slots.
        e1, e2 = chain1.engine, chain2.engine
        e1.param, e2.param = (
            np.asarray(e2.param, dtype=float).copy(),
            np.asarray(e1.param, dtype=float).copy(),
        )
        e1.last_loglikelihood, e2.last_loglikelihood = (
            e2.last_loglikelihood,
            e1.last_loglikelihood,
        )
        chain1.last_logl, chain2.last_logl = chain2.last_logl, chain1.last_logl
        return True

    def _should_exchange(self) -> bool:
        if not self._uses_pt():
            return False
        if int(self._exchange_interval) <= 0:
            return False
        registry = self._ensure_registry()
        for chain in registry.all():
            if chain.engine.iterations >= int(self._niters):
                continue
            if int(chain.window_iter) < int(self._exchange_interval):
                return False
            if chain.last_logl is None:
                return False
        return True

    def _do_exchange(self) -> dict[str, int]:
        attempted = 0
        accepted = 0
        for cid1, cid2 in self._pair_chain_ids():
            attempted += 1
            self._swap_attempts += 1
            if self._attempt_swap(cid1, cid2):
                accepted += 1
                self._swap_accepts += 1
        for chain in self._ensure_registry().all():
            chain.window_iter = 0
        self._logger.debug(
            "%s exchange: attempted=%d accepted=%d",
            self.method,
            attempted,
            accepted,
        )
        return {"attempted": attempted, "accepted": accepted}

    def _run_half_or_all(
        self,
        *,
        timeout: float,
        chain_ids: Sequence[int] | None,
    ) -> int:
        """Propose → barrier → absorb for one subset of chains; return submitted count."""
        submitted = 0
        stage = "step"
        while self._manager_mode() != "draining":
            batch = self._propose_for_stages(stages=stage, chain_ids=chain_ids)
            submitted += self._submit_sample_batch(batch)
            results = self.wait_for_generation(
                timeout=timeout, queues=self._pending_feedback_queues()
            )
            self.absorb_generation(results)
            if not self._needs_stage_followup(chain_ids):
                break
            stage = "followup"
        return submitted

    def _top_up_ready_chains(self) -> int:
        """Submit at most one evaluation for every chain without in-flight work.

        Order: delayed-rejection follow-ups first, then new Metropolis steps.
        Ready sets exclude chains that already have a pending Redis evaluation,
        so each chain stays strictly sequential while chains run in parallel.
        """
        ready = self._ready_chain_ids()
        if not ready:
            return 0
        submitted = 0
        followup = self._propose_for_stages(stages="followup", chain_ids=ready)
        if followup:
            submitted += self._submit_sample_batch(followup)
            if self._manager_mode() == "draining":
                return submitted
        # Recompute ready: follow-up submit marks those chains in-flight.
        ready = self._ready_chain_ids()
        if not ready:
            return submitted
        steps = self._propose_for_stages(stages="step", chain_ids=ready)
        if steps:
            submitted += self._submit_sample_batch(steps)
        return submitted

    def _sync_generation_from_chains(self) -> None:
        self._generation = max(
            (int(c.engine.iterations) for c in self._ensure_registry().all()),
            default=0,
        )

    def _run_async_independent_chains(self, *, timeout: float) -> int:
        """Base high-throughput driver for independent multi-chain MCMC.

        Pipeline shape::

            while work remains:
                top-up every idle chain  →  shared hep:task_queue
                wait for ANY feedback   →  per-chain shard
                absorb that one chain
                immediately allow that chain to re-enter top-up

        In-flight depth ≈ number of unfinished chains (≤ num_chains). Workers
        stay busy whenever evaluations dominate control-plane cost.
        """
        total_submitted = 0
        self._logger.info(
            "%s independent-chain pipeline: chains=%d iters=%d sharded_feedback=True",
            self.method,
            self._nchains,
            self._niters,
        )

        while True:
            if self._manager_mode() != "draining":
                total_submitted += self._top_up_ready_chains()

            if not self._pending_uuids:
                if self._management_draining or self._all_finished():
                    break
                # No pending and not finished: invariant broken (no proposals
                # can be made). Never mark the run successful.
                if not self._ready_chain_ids():
                    iters = [
                        (
                            int(c.chain_id),
                            int(c.engine.iterations),
                            int(c.engine.n_iterations),
                            c.open_stage,
                        )
                        for c in self._ensure_registry().all()
                    ]
                    raise RuntimeError(
                        f"{self.method}: async pipeline stalled with no pending "
                        f"feedback and no ready chains while work remains "
                        f"(chain_id, iterations, n_iterations, open_stage)={iters}"
                    )
                # Local rejections advanced the chains without Worker feedback.
                # Flush history only when the writer actually takes a snapshot.
                if self._pickle_writer is not None:
                    self._sync_generation_from_chains()
                    self._observed_progress()
                    self.save_checkpoint()
                continue

            record = self.wait_for_any_feedback(
                timeout=timeout,
                queues=self._pending_feedback_queues(),
            )
            self.absorb_generation([record])
            self._sync_generation_from_chains()
            self._on_generation_completed()
            self.save_checkpoint()

        return total_submitted

    def _run_barrier_generations(self, *, timeout: float) -> int:
        """Classical generation barrier path (ensemble half-steps / PT)."""
        total_submitted = 0
        # Resume mid-barrier: drain pending first.
        if self._pending_uuids:
            results = self.wait_for_generation(
                timeout=timeout, queues=self._pending_feedback_queues()
            )
            self.absorb_generation(results)
            self._on_generation_completed()

        while not self._all_finished():
            # Half 0 then half 1 — complementary partners stay fixed within a half.
            halves = (0, 1) if self._uses_half_ensemble() else (None,)
            for half in halves:
                total_submitted += self._run_half_or_all(
                    timeout=timeout,
                    chain_ids=None if half is None else self._half_chain_ids(half),
                )
                if self._management_draining:
                    return total_submitted

            if self._should_exchange():
                self._do_exchange()

            self._sync_generation_from_chains()
            self._on_generation_completed()
            self.save_checkpoint()
        return total_submitted

    def _finalize_run(self) -> None:
        self._sync_generation_from_chains()
        self._finished = True
        self._close_history_csv()
        self._summary = self._build_summary()
        # D13.6: additive DATABASE diagnostics (summary JSON + chain_history.csv).
        try:
            from jarvishep2.sampling.diagnostics_export import export_mcmc_diagnostics

            task_dir = self._task_result_dir()
            if task_dir:
                written = export_mcmc_diagnostics(
                    task_dir,
                    summary=self._summary,
                    registry=self._registry,
                )
                if written and self._summary is not None:
                    self._summary["diagnostics"] = written
                for key, path in written.items():
                    self._logger.info("%s diagnostics (%s) saved to %s", self.method, key, path, extra={"screen": True})
        except Exception as exc:
            self._logger.warning(
                "%s diagnostics were not written -> %s", self.method, exc, exc_info=True
            )
        self.save_checkpoint(force=True)
        self._maybe_log_step(force=True)

    # ----------------------------------------------------------------- driver
    def run_adaptive(
        self,
        *,
        generation_timeout: float = 3600.0,
        timeout: float | None = None,
    ) -> int:
        """Run the MCMC feedback loop (async template or generation barriers)."""
        if timeout is not None:
            generation_timeout = timeout
        timeout = generation_timeout
        self._require_redis(f"{self.method}.run_adaptive")
        self._ensure_seed_sequence()
        self._ensure_registry()
        self._on_run_started()
        if self._finished and self._all_finished() and not self._pending_uuids:
            return 0

        if self._uses_async_chain_pipeline():
            total_submitted = self._run_async_independent_chains(timeout=timeout)
        else:
            total_submitted = self._run_barrier_generations(timeout=timeout)

        if self._management_draining:
            self._close_history_csv()
        else:
            self._finalize_run()
        return total_submitted

    def _build_summary(self) -> dict[str, Any]:
        registry = self._ensure_registry()
        chains = []
        logl_series: list[list[float]] = []
        ess_values: list[float] = []
        for chain in registry.all():
            accept = int(chain.accepted)
            reject = int(chain.rejected)
            total = accept + reject
            # Each event records the state after the transition. A rejection
            # repeats the previous state and contributes to autocorrelation.
            series = [ev.logl if ev.logl is not None else np.nan for ev in chain.history.all()]
            ess = _effective_sample_size(series)
            # Tempered replicas target different distributions.
            if chain.temperature == 1.0:
                logl_series.append(series)
                if ess is not None:
                    ess_values.append(ess)
            chains.append(
                {
                    "chain_id": chain.chain_id,
                    "iterations": int(chain.engine.iterations),
                    "accepted": accept,
                    "rejected": reject,
                    "accept_rate": (accept / total) if total else 0.0,
                    "last_logl": chain.last_logl,
                    "ess_logl": ess,
                    "temperature": chain.temperature,
                    "diagnostic_steps": len(series) - len(series) // 2,
                }
            )
        rhat = _gelman_rubin_rhat(logl_series)
        payload: dict[str, Any] = {
            "method": self.method,
            "n_chains": self._nchains,
            "n_iters": self._niters,
            "total_proposed": self._total_proposed,
            "total_accepted": self._total_accepted,
            "accept_rate": (
                self._total_accepted / self._total_proposed
                if self._total_proposed
                else 0.0
            ),
            "rhat_logl": rhat,
            "diagnostic_tail_limit": CHAIN_HISTORY_RAM_TAIL,
            "ess_logl_mean": (
                float(sum(ess_values) / len(ess_values))
                if ess_values and len(ess_values) == len(logl_series) else None
            ),
            "failed_samples": self._total_failed,
            "chains": chains,
        }
        if self._uses_half_ensemble():
            payload["half_ensemble"] = True
        if self._uses_pt():
            payload["swap_attempts"] = int(self._swap_attempts)
            payload["swap_accepts"] = int(self._swap_accepts)
            payload["temperature_ladder"] = list(self._temperature_ladder)
        payload["async_chains"] = bool(self._uses_async_chain_pipeline())
        payload["sharded_feedback"] = bool(self._uses_sharded_feedback())
        return payload

    def summary(self) -> dict[str, Any]:
        if self._summary is None:
            self._summary = self._build_summary()
        return dict(self._summary)

    # ----------------------------------------------------------- checkpoint
    def repropose_unfinished(self) -> list[str]:
        if not self._pending_uuids:
            return []
        registry = self._ensure_registry()
        requeued: list[str] = []
        replayed = set()
        for key, record in getattr(self, "_checkpoint_feedback", ()):
            uid = record["uuid"]
            if uid not in self._pending_uuids or uid in replayed:
                raise ValueError("invalid pending checkpoint feedback")
            self.redis.publish_feedback(record, queue=key)
            replayed.add(uid)
        self._checkpoint_feedback = ()
        for uuid in sorted(self._pending_uuids - replayed):
            meta = self._uuid_to_meta[uuid]
            chain = registry.get(int(meta["chain_id"]))
            stage = int(meta["stage"])
            sample = self._build_sample(self._pending_coordinates(chain, stage))
            sample.uuid = uuid
            sample.chain_id = int(meta["chain_id"])
            sample.step = int(meta.get("step", 0))
            sample.stage = int(stage)
            if self._uses_sharded_feedback():
                sample.feedback_queue = self._feedback_queue_for_chain(
                    int(meta["chain_id"])
                )
            self._submit(sample)
            requeued.append(uuid)
        return requeued

    @staticmethod
    def _pending_coordinates(chain: ChainRuntime, stage: int) -> np.ndarray:
        engine = chain.engine
        stages = getattr(engine, "_stage_proposals", None)
        coords = engine.proposed_param if stages is None else stages.get(stage)
        if coords is None:
            raise ValueError(f"checkpoint has no proposal for chain {chain.chain_id}, stage {stage}")
        return np.asarray(coords, dtype=np.float64)

    def checkpoint_state(self) -> dict[str, Any]:
        """Copy only state owned by the sampler and its chain engines."""
        registry = self._ensure_registry()
        method_state = self._export_method_state()
        if self._uses_pt():
            method_state["exchange_rng_state"] = self._exchange_rng.bit_generator.state
        return deepcopy({
            "progress": {
                "method": self.method,
                "nchains": self._nchains,
                "niters": self._niters,
                "proposal_scales": self._normalize_scales(),
                "seed": self._seed,
                "generation": self._generation,
                "on_failure": self._on_failure,
                "finished": self._finished,
                "total_accepted": self._total_accepted,
                "total_proposed": self._total_proposed,
                "failed_uuids": list(self._failed_uuids),
                "total_failed": self._total_failed,
                "log_counters": dict(self._log_counters),
                "summary": self._summary,
            },
            "chains": [
                {
                    "chain_id": c.chain_id,
                    "temperature": c.temperature,
                    "is_cold": c.is_cold,
                    "iter": c.iter,
                    "accepted": c.accepted,
                    "rejected": c.rejected,
                    "window_iter": int(c.window_iter),
                    "last_logl": c.last_logl,
                    "open_stage": c.open_stage,
                    "history": c.history.__getstate__(),
                    "meta": c.meta,
                    "engine": c.engine.export_state(),
                }
                for c in registry.all()
            ],
            "pending": {uuid: self._uuid_to_meta[uuid] for uuid in sorted(self._pending_uuids)},
            "method_state": method_state,
        })

    def restore_checkpoint(self, state: Mapping[str, Any]) -> None:
        progress = state.get("progress")
        chains = state.get("chains")
        pending = state.get("pending")
        method_state = state.get("method_state")
        if (
            not isinstance(progress, dict) or not isinstance(chains, list)
            or not isinstance(pending, dict) or not isinstance(method_state, dict)
            or not {"method", "nchains", "niters", "seed", "generation", "finished"} <= progress.keys()
            or len(chains) != self._nchains
        ):
            raise ValueError(f"{self.method}: incomplete checkpoint state")
        if self._uses_pt() and (
            not isinstance(method_state.get("exchange_rng_state"), dict)
            or "exchange_offset" not in method_state
        ):
            raise ValueError(f"{self.method}: checkpoint has no PT exchange state")
        self.import_runtime_state({
            **method_state,
            **progress,
            "chains": chains,
            "pending_uuids": list(pending),
            "uuid_to_meta": pending,
        }, strict=True)
        self._validate_checkpoint_boundary()

    def export_runtime_state(self) -> dict[str, Any]:
        """Export the legacy Python state representation for existing callers."""
        snapshot = self.checkpoint_state()
        state = {
            **self._feedback_export_state(),
            **snapshot["progress"],
            **snapshot["method_state"],
            "chains": snapshot["chains"],
            "uuid_to_meta": dict(self._uuid_to_meta),
        }
        native_blob = self._export_native_mcmc_state()
        if native_blob is not None:
            state.update(
                {
                    "native_mcmc_state_blob": native_blob,
                    "native_mcmc_state_format": _MCMC_NATIVE_STATE_FORMAT,
                    "native_mcmc_state_version": _MCMC_NATIVE_STATE_VERSION,
                }
            )
        return state

    def _validate_checkpoint_against_config(self, state: Mapping[str, Any]) -> None:
        """Refuse resume when current Bounds no longer match the checkpoint.

        Prevents YAML edits (num_chains / num_iters / proposal_scale / seed)
        from silently continuing under an old runtime shape while summary still
        reports the new card.
        """
        method = str(state.get("method") or "").strip()
        if method and method != str(self.method):
            raise ValueError(
                f"{self.method}: checkpoint method {method!r} does not match "
                f"current Method {self.method!r}"
            )

        ck_nchains = state.get("nchains")
        if ck_nchains is not None and int(ck_nchains) != int(self._nchains):
            raise ValueError(
                f"{self.method}: checkpoint num_chains={int(ck_nchains)} does not "
                f"match current Bounds.num_chains={int(self._nchains)}"
            )

        ck_niters = state.get("niters")
        if ck_niters is not None and int(ck_niters) != int(self._niters):
            raise ValueError(
                f"{self.method}: checkpoint num_iters={int(ck_niters)} does not "
                f"match current Bounds.num_iters={int(self._niters)}"
            )

        ck_seed = state.get("seed")
        if ck_seed is not None and int(ck_seed) != int(self._seed):
            raise ValueError(
                f"{self.method}: checkpoint seed={int(ck_seed)} does not match "
                f"current Bounds.seed={int(self._seed)}"
            )

        raw_chains = list(state.get("chains") or [])
        if raw_chains and len(raw_chains) != int(self._nchains):
            raise ValueError(
                f"{self.method}: checkpoint has {len(raw_chains)} chain(s) but "
                f"current Bounds.num_chains={int(self._nchains)}"
            )

        ck_scales = state.get("proposal_scales")
        if ck_scales is not None:
            current = [float(x) for x in self._normalize_scales()]
            try:
                saved = [float(x) for x in list(ck_scales)]
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"{self.method}: checkpoint proposal_scales is not numeric"
                ) from exc
            if len(saved) != len(current) or any(
                abs(a - b) > 1e-12 for a, b in zip(saved, current)
            ):
                raise ValueError(
                    f"{self.method}: checkpoint proposal_scale {saved!r} does not "
                    f"match current Bounds.proposal_scale {current!r}"
                )

    def _assert_registry_matches_config(self) -> None:
        """Validate restored engines against the live Bounds shape."""
        if self._registry is None:
            return
        chains = self._registry.all()
        if self._registry.ids() != list(range(self._nchains)):
            raise ValueError(
                f"{self.method}: restored {len(chains)} chain(s) but "
                f"Bounds.num_chains={int(self._nchains)}"
            )
        for chain in chains:
            if np.shape(chain.engine.param) != (self._dim,):
                raise ValueError(f"{self.method}: checkpoint dimension differs for chain {chain.chain_id}")
            eng_niters = getattr(chain.engine, "n_iterations", None)
            if eng_niters is not None and int(eng_niters) != int(self._niters):
                raise ValueError(
                    f"{self.method}: restored chain {chain.chain_id} has "
                    f"n_iterations={int(eng_niters)} but "
                    f"Bounds.num_iters={int(self._niters)}"
                )

    def import_runtime_state(self, state: Mapping[str, Any], *, strict: bool = False) -> None:
        self._validate_checkpoint_against_config(state)
        try:
            # Avoid deep-copying chain engines into the legacy feedback cache.
            self._feedback_import_state({k: state[k] for k in self._feedback_export_state() if k in state})
            self._on_runtime_state_imported()
            self._finished = bool(state.get("finished", False))
            self._total_accepted = int(state.get("total_accepted", 0) or 0)
            self._total_proposed = int(state.get("total_proposed", 0) or 0)
            failures = list(state.get("failed_uuids") or [])
            self._failed_uuids = deque(failures, maxlen=256)
            self._total_failed = int(state.get("total_failed", len(failures)))
            self._log_counters = dict(_LOG_COUNTER_DEFAULTS)
            self._log_counters.update(
                {str(k): int(v) for k, v in dict(state.get("log_counters") or {}).items()}
            )
            self._uuid_to_meta = {
                str(k): dict(v)
                for k, v in dict(state.get("uuid_to_meta") or {}).items()
            }
            self._summary = state.get("summary")
            self._import_method_state(state)
            native_blob = state.get("native_mcmc_state_blob")
            if not strict and isinstance(native_blob, (bytes, bytearray)) and self._import_native_mcmc_state(
                bytes(native_blob)
            ):
                self._assert_registry_matches_config()
                return
            raw_chains = list(state.get("chains") or [])
            if not raw_chains:
                self._registry = None
                return
            scales = self._normalize_scales() if self._nchains else []
            n_spawn = max(1, len(raw_chains) + (1 if self._uses_pt() else 0))
            children = self._ensure_seed_sequence().spawn(n_spawn)
            chains: list[ChainRuntime] = []
            for item in raw_chains:
                if not isinstance(item, Mapping):
                    raise ValueError(f"{self.method}: invalid checkpoint chain record")
                cid = int(item.get("chain_id", 0))
                if not 0 <= cid < self._nchains:
                    raise ValueError(f"{self.method}: invalid checkpoint chain id {cid}")
                rng = np.random.default_rng(children[cid])
                engine = self._make_engine(cid, scales[cid], rng)
                eng_state = dict(item.get("engine") or {})
                if strict and (
                    eng_state.get("type") != type(engine).__name__
                    or engine.export_state().keys() - eng_state.keys()
                ):
                    raise ValueError(f"{self.method}: invalid checkpoint engine for chain {cid}")
                if eng_state:
                    engine.import_state(eng_state)
                history = ChainHistory()
                if isinstance(item.get("history"), dict):
                    history.__setstate__(item["history"])
                chains.append(
                    ChainRuntime(
                        chain_id=cid,
                        engine=engine,
                        temperature=float(item.get("temperature", 1.0)),
                        is_cold=bool(item.get("is_cold", cid == 0)),
                        iter=int(item.get("iter", 0) or 0),
                        accepted=int(item.get("accepted", 0) or 0),
                        rejected=int(item.get("rejected", 0) or 0),
                        window_iter=int(item.get("window_iter", 0) or 0),
                        last_logl=item.get("last_logl"),
                        open_stage=item.get("open_stage"),
                        history=history,
                        meta=dict(item.get("meta") or {}),
                    )
                )
            self._registry = ChainRegistry(chains)
            if self._uses_pt() and len(children) > len(raw_chains):
                self._exchange_rng = np.random.default_rng(children[len(raw_chains)])
                exchange_rng_state = state.get("exchange_rng_state")
                if exchange_rng_state is None and self._generation:
                    raise ValueError(f"{self.method}: checkpoint has no PT exchange RNG")
                if exchange_rng_state is not None:
                    self._exchange_rng.bit_generator.state = exchange_rng_state
            self._assert_registry_matches_config()
        except Exception:
            # Leave a clean sampler rather than a half-restored registry that
            # still reports the new YAML Bounds in summary().
            self._registry = None
            self._finished = False
            self._pending_uuids = set()
            self._uuid_to_meta = {}
            self._summary = None
            raise

    def _validate_checkpoint_boundary(self) -> None:
        self._validate_pending_proposals()
        chains = self._ensure_registry().all()
        if self._finished and (self._pending_uuids or not self._all_finished()):
            raise ValueError(f"{self.method}: finished checkpoint still has work")
        if not self._uses_async_chain_pipeline() and (
            self._pending_uuids or any(
                c.open_stage is not None or c.engine.iterations != self._generation for c in chains
            )
        ):
            raise ValueError(f"{self.method}: checkpoint is inside a coupled MCMC round")

    def _validate_pending_proposals(self) -> None:
        registry = self._ensure_registry()
        chain_ids = set(registry.ids())
        pending_chains: set[int] = set()
        for uuid in self._pending_uuids:
            meta = self._uuid_to_meta.get(uuid) or {}
            chain_id = meta.get("chain_id")
            if chain_id not in chain_ids or chain_id in pending_chains:
                raise ValueError(f"{self.method}: invalid pending chain for {uuid}")
            chain = registry.get(chain_id)
            step = meta.get("step")
            stage = meta.get("stage")
            if step != chain.engine.iterations or stage is None or stage != chain.open_stage:
                raise ValueError(f"{self.method}: invalid pending step or stage for {uuid}")
            expected_uuid = mcmc_sample_uuid(
                method=self.method, seed=self._seed, chain_id=chain_id, step=step, stage=stage,
            )
            coords = self._pending_coordinates(chain, stage)
            if uuid != expected_uuid or coords.shape != (self._dim,) or not np.isfinite(coords).all():
                raise ValueError(f"{self.method}: invalid pending proposal {uuid}")
            pending_chains.add(chain_id)
        for chain in registry.all():
            stage = chain.open_stage
            if chain.chain_id in pending_chains or stage is None:
                continue
            stages = getattr(chain.engine, "_stage_proposals", {})
            if stage <= 0 or stage in stages or stage - 1 not in stages:
                raise ValueError(f"{self.method}: missing pending proposal for chain {chain.chain_id}")


def _gelman_rubin_rhat(series: list[list[float]]) -> float | None:
    """Simple Gelman–Rubin R-hat on scalar logL traces (diagnostic only)."""
    cleaned = [np.asarray(s, dtype=float) for s in series]
    if len(cleaned) < 2:
        return None
    n = min(len(s) for s in cleaned)
    if n < 4:
        return None
    # Use second half (burn-in discard heuristic).
    start = n // 2
    chains = np.stack([s[-n:][start:] for s in cleaned], axis=0)
    if not np.isfinite(chains).all() or np.any(np.ptp(chains, axis=1) == 0):
        return None
    n_eff = chains.shape[1]
    chain_means = chains.mean(axis=1)
    chain_vars = chains.var(axis=1, ddof=1)
    if np.any(chain_vars <= 0):
        return None
    b = n_eff * float(np.var(chain_means, ddof=1))
    w = float(np.mean(chain_vars))
    var_hat = ((n_eff - 1) / n_eff) * w + b / n_eff
    return float(np.sqrt(var_hat / w))


def _effective_sample_size(series: Sequence[float] | list[float]) -> float | None:
    """Autocorrelation-time ESS on a scalar logL chain (D13.7d).

    Uses the positive initial sequence of lag autocorrelations:
    ``ESS ≈ N / (1 + 2 Σ ρ_t)`` until the first non-positive ρ. Diagnostic
    only — not a substitute for multi-parameter ESS tools (ArviZ/emcee).
    """
    x = np.asarray(list(series), dtype=float)
    n = int(x.size)
    if n < 4:
        return None
    # Burn-in heuristic aligned with R-hat (second half).
    x = x[n // 2 :]
    n = int(x.size)
    if n < 4 or not np.isfinite(x).all() or np.ptp(x) == 0:
        return None
    x = x - float(x.mean())
    var0 = float(np.dot(x, x) / n)
    if var0 <= 0:
        return None
    rho_sum = 0.0
    max_lag = n // 2
    for lag in range(1, max_lag + 1):
        cov = float(np.dot(x[:-lag], x[lag:]) / n)
        rho = cov / var0
        if rho <= 0.0:
            break
        rho_sum += rho
    tau = 1.0 + 2.0 * rho_sum
    tau = max(1.0, min(tau, float(n)))
    return float(n / tau)


__all__ = [
    "MCMCBaseSampler",
    "mcmc_sample_uuid",
]
