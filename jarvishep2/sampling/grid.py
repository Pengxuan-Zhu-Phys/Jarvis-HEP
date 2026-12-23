#!/usr/bin/env python3
"""Cartesian grid sampler for Jarvis-HEP V2."""

from __future__ import annotations

import math
import time
from collections.abc import Iterator, Mapping
from typing import Any

import numpy as np

from jarvishep2.sampling.completion_sampler import CompletionSampler
from jarvishep2.sampling.sampling_utils import evaluate_selection, physical_from_u
from jarvishep2.log_kv import PermilleProgress, format_duration
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.sample import Sample


def _iter_grid(shape: tuple[int, ...], start: int = 0) -> Iterator[np.ndarray]:
    """Seek directly to a candidate and keep the last axis fastest."""
    eps = float(np.finfo(np.float64).eps)
    steps = tuple(1.0 / (n - 1) if n > 1 else 0.0 for n in shape)
    for index in range(start, math.prod(shape)):
        row = np.empty(len(shape), dtype=np.float64)
        for axis in reversed(range(len(shape))):
            index, digit = divmod(index, shape[axis])
            # Match clipped linspace, including its exact final endpoint.
            if shape[axis] == 1:
                row[axis] = 0.5
            elif digit == shape[axis] - 1:
                row[axis] = 1.0 - eps
            else:
                row[axis] = max(eps, digit * steps[axis])
        yield row


def grid_sampling(dimensions: np.ndarray) -> np.ndarray:
    """Materialize an array only for callers explicitly requesting the full grid."""
    shape = tuple(max(1, int(n)) for n in dimensions)
    if not shape:
        return np.empty((1, 0), dtype=np.float64)
    return np.fromiter(_iter_grid(shape), dtype=(np.float64, (len(shape),)), count=math.prod(shape))


class Grid(CompletionSampler):
    method = "Grid"
    uuid_prefix = "grid"
    uses_point_indices = True

    def __init__(self) -> None:
        super().__init__()
        self._logger = get_jarvis_logger("sampler.grid")
        self._rows: Iterator[np.ndarray] | None = None
        self._submit_progress: PermilleProgress | None = None

    def initialize(self, *, reset: bool = True) -> None:
        t0 = time.time()
        dims = []
        for var in self.vars:
            if "num" not in var.parameters:
                raise ValueError(
                    f"Grid sampler requires distribution.parameters.num for variable '{var.name}'"
                )
            dims.append(max(1, int(var.parameters["num"])))
        if reset:
            self._index = 0
            self._accepted_index = 0
        self._shape = tuple(dims)
        self._maxp = math.prod(self._shape)
        if type(self._index) is not int or not 0 <= self._index <= self._maxp:
            raise ValueError("Grid cursor is outside the configured grid")
        self._rows = _iter_grid(self._shape, self._index)
        self.info["NSamples"] = self._maxp
        self.info["t0"] = time.time() - t0
        if reset or self._submit_progress is None:
            self._submit_progress = PermilleProgress(
                self._logger,
                total=int(self.info["NSamples"]),
                label="grid points sampled",
            )
            if self._index == 0 and not bool(
                getattr(self, "_suppress_submit_progress", False)
            ):
                self._submit_progress.update(0, force=True)
        self._logger.info(
            "Grid -> points -> %d | shape -> %s | initialized in -> %s",
            self.info["NSamples"],
            " × ".join(str(d) for d in dims),
            format_duration(self.info["t0"]),
        )

    def log_settings_rows(self) -> list[tuple[str, Any]]:
        shape = " × ".join(str(int(var.parameters.get("num", 0))) for var in self.vars)
        shape += " (" + ", ".join(str(var.name) for var in self.vars) + ")"
        return [("grid shape", shape), *super().log_settings_rows()]

    def _source_state(self) -> dict[str, int]:
        return {"index": self._index}

    def _restore_source_state(self, state: Mapping[str, Any]) -> None:
        self._index = state["index"]
        self.initialize(reset=False)

    def _point_uuid(self, index: int) -> str:
        return self._uuid_for_accepted_index(index)

    def _point_coords(self, index: int) -> np.ndarray:
        return next(_iter_grid(self._shape, index))

    def propose_next(self) -> Sample | None:
        if self._rows is None:
            self.initialize(reset=False)
        for row in self._rows:
            point_index = self._index
            self._index += 1
            self._submit_progress.update(self._index)
            physical = physical_from_u(row, self.vars, self._mapper_pipeline)
            if self._selectionexp and not evaluate_selection(
                self._selectionexp,
                physical,
                context=self._expression_context,
            ):
                if self._selection_rejected():
                    return None
                continue
            accepted_index = self._accepted_index
            self._accepted_index += 1
            sample = self._build_sample(row)
            sample.sample_index = accepted_index
            sample.uuid = self._point_uuid(point_index)
            return self._remember(sample, point_index=point_index)
        return None

    def _stream_exhausted(self) -> bool:
        return self._rows is not None and self._index >= self._maxp


__all__ = ["Grid", "grid_sampling"]
