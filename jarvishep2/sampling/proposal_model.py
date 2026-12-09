"""Evaluate proposed coordinates and predicted fields against the active scan card."""

from collections.abc import Mapping, Sequence
from typing import Any

from jarvis_hep_sampler.output import check_point

from jarvishep2.expression import ExpressionContext
from jarvishep2.likelihood import LogLikelihoodEvaluator
from jarvishep2.mapper import MapperPipeline
from jarvishep2.operas_functions import (
    build_operas_expression_context,
    operas_expression_functions_required,
)
from jarvishep2.sampling.sampling_utils import evaluate_selection


class CardProposalModel:
    """The worker's mapping and likelihood rules, evaluated locally on surrogate outputs."""

    def __init__(self, config: Mapping[str, Any]):
        self._context = (
            build_operas_expression_context(required=True)
            if operas_expression_functions_required(config)
            else ExpressionContext()
        )
        sampling = config["Sampling"]
        self._mapper = MapperPipeline.from_config(config, expression_context=self._context)
        self._selection = sampling.get("selection")
        self._likelihood = LogLikelihoodEvaluator(
            sampling["LogLikelihood"], expression_context=self._context, strict=True,
        )

    def to_physical(self, u: Sequence[float]) -> dict[str, float]:
        names = self._mapper.variable_names
        point = check_point(u, dimension=len(names), variable_names=names)
        return self._mapper.map(point)

    def selected(self, physical: Mapping[str, float]) -> bool:
        return not self._selection or evaluate_selection(self._selection, physical, context=self._context)

    def score(self, physical: Mapping[str, float], predicted_outputs: Mapping[str, float]) -> float:
        return self._likelihood.evaluate({**physical, **predicted_outputs})["LogL"]
