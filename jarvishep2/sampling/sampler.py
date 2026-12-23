#!/usr/bin/env python3
"""Sampler base with Redis submission path for Jarvis-HEP V2."""

from __future__ import annotations

from typing import Any, Mapping
from uuid import uuid4

import numpy as np

from jarvishep2.redis_queue import RedisQueue
from jarvishep2.expression import ExpressionContext
from jarvishep2.operas_functions import (
    build_operas_expression_context,
    operas_expression_functions_required,
)
from jarvishep2.runtime_config import get_runtime_block
from jarvishep2.sample import Sample
from jarvishep2.workflow import execution_plan_template


class SamplingVirtual:
    """Minimal sampler base: proposes Samples and submits to Redis in V2."""

    def __init__(self) -> None:
        self.config: dict[str, Any] = {}
        self.info: dict[str, Any] = {}
        self.redis: RedisQueue | None = None
        self.runtime_mode = "redis"
        self._execution_plan_template: list[dict[str, Any]] = []
        self._opera_modules: list[dict[str, Any]] = []
        self._calculator_modules: list[dict[str, Any]] = []
        self._sample_artifacts = "auto"
        self._expression_context = ExpressionContext()

    def set_config(self, config_info: Mapping[str, Any]) -> None:
        self.config = dict(config_info)
        runtime = get_runtime_block(self.config)
        self.runtime_mode = str(runtime.get("mode", "redis"))
        self._sample_artifacts = str(runtime.get("sample_artifacts", "auto"))
        if operas_expression_functions_required(self.config):
            self._expression_context = build_operas_expression_context(required=True)
        else:
            self._expression_context = ExpressionContext()

    def set_redis(self, redis: RedisQueue) -> None:
        self.redis = redis

    def feedback_return_spec(self) -> dict[str, Any]:
        """Flat hep:feedback policy for Workers (D13.8).

        Default is minimal ``{uuid, logL}``. Override on optimizers that need
        extra top-level fields.
        """
        return {"mode": "minimal", "include_logl": True, "fields": []}

    def set_execution_plan_template(
        self,
        opera_modules: list[dict[str, Any]] | None = None,
        *,
        calculator_modules: list[dict[str, Any]] | None = None,
        include_likelihood: bool = True,
        include_nuisance: bool = False,
    ) -> None:
        self._opera_modules = list(opera_modules or [])
        self._calculator_modules = list(calculator_modules or [])
        self._execution_plan_template = execution_plan_template(
            opera_modules=self._opera_modules,
            calculator_modules=self._calculator_modules,
            include_likelihood=include_likelihood,
            include_nuisance=include_nuisance,
            config=self.config,
        )

    def _build_sample(self, u_coords: np.ndarray | list[float] | None = None) -> Sample:
        coords = np.asarray(u_coords if u_coords is not None else [], dtype=np.float64)
        sample = Sample(
            uuid=str(uuid4()),
            u_coords=coords,
            execution_plan=[],
            sample_artifacts=self._sample_artifacts,
        )
        if self._execution_plan_template:
            from jarvishep2.sample import ExecutionStep

            sample.execution_plan = [
                ExecutionStep.from_dict(step) for step in self._execution_plan_template
            ]
        return sample

    def draw_check_samples(self, count: int) -> list[Sample]:
        """Probe feedback samplers' configured priors without advancing a chain."""
        from jarvishep2.mapper import MapperPipeline
        from jarvishep2.sampling.sampling_utils import evaluate_selection

        sampling = self.config["Sampling"]
        seed = int((sampling.get("Bounds") or {}).get("seed") or 0)
        rng = np.random.default_rng(seed or None)
        mapper = getattr(self, "_mapper_pipeline", None) or MapperPipeline.from_config(self.config)
        ndim = len(mapper.variable_names)
        selection = sampling.get("selection")
        samples = []
        for _ in range(count):
            coords = rng.random(ndim)
            if selection and not evaluate_selection(
                selection, mapper.map(coords), context=self._expression_context
            ):
                continue
            samples.append(self._build_sample(coords))
        return samples

    def _submit(self, sample: Sample) -> None:
        if self.runtime_mode != "redis":
            raise RuntimeError("redis submission requires Runtime.mode == 'redis'")
        if self.redis is None:
            raise RuntimeError("sampler redis queue is not configured")
        self.redis.push_task(sample.to_task_dict())

    def _submit_group(self, samples: list[Sample]) -> None:
        if self.runtime_mode != "redis":
            raise RuntimeError("redis submission requires Runtime.mode == 'redis'")
        if self.redis is None:
            raise RuntimeError("sampler redis queue is not configured")
        self.redis.push_many_tasks([sample.to_task_dict() for sample in samples])


SamplingVirtial = SamplingVirtual

__all__ = ["SamplingVirtual", "SamplingVirtial"]
