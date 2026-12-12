#!/usr/bin/env python3
"""Execution-plan helpers for Worker-side workflow dispatch."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from jarvishep2.calculator_modes import expand_calculator_modes, mode_info
from jarvishep2.sample import ExecutionStep
from jarvishep2.workflow_io import module_specs


def resolve_module_layers(modules: Sequence[Mapping[str, Any]] | None) -> dict[str, int]:
    """Resolve one list of workflow modules (without external library prerequisites)."""
    calculators, operas = [], []
    for module in modules or []:
        if isinstance(module, Mapping):
            (operas if "operator" in module else calculators).append(module)
    return resolve_workflow(calculators, operas).layers


def dependency_layers(
    deps: dict[str, set[str]], *, defer: frozenset[str] = frozenset()
) -> dict[str, int]:
    known = set(deps)
    for name, required in deps.items():
        unknown = sorted(required - known)
        if unknown:
            raise ValueError(f"Module {name!r} requires unknown module(s): {', '.join(unknown)}")
    layers: dict[str, int] = {}
    resolved: set[str] = set()
    remaining = set(deps)
    layer_idx = 0
    while remaining:
        ready = sorted(
            name for name in remaining if deps.get(name, set()).issubset(resolved)
        )
        # An Opera with no input bindings receives the whole sample. Preserve
        # its historical post-calculator position where the graph permits it.
        ready = [name for name in ready if name not in defer] or ready
        if not ready:
            raise ValueError(f"Module dependency cycle: {', '.join(sorted(remaining))}")
        for name in ready:
            layers[name] = layer_idx
            resolved.add(name)
            remaining.discard(name)
        layer_idx += 1
    return layers


def max_layer_width(layers: Mapping[str, int]) -> int:
    """Return the widest layer in a name→layer map."""
    if not layers:
        return 1
    counts: dict[int, int] = defaultdict(int)
    for layer in layers.values():
        counts[int(layer)] += 1
    return max(counts.values())


def concurrency_groups(steps: Sequence[ExecutionStep]) -> list[list[str]]:
    """Module names grouped by execution layer."""
    grouped = group_by_layer(steps)
    return [[step.name for step in layer] for layer in grouped]


@dataclass
class WorkflowGraph:
    modules: dict[str, dict[str, Any]]
    layers: dict[str, int]


def resolve_workflow(
    calculator_modules: Sequence[Mapping[str, Any]] | None,
    opera_modules: Sequence[Mapping[str, Any]] | None,
    *,
    config: Mapping[str, Any] | None = None,
) -> WorkflowGraph:
    """Resolve per-point IO and explicit order after calculator mode expansion."""
    from jarvishep2.cardload.task_config import sampling_parameter_names

    config = config or {}
    libraries = {
        lib["name"] for lib in ((config.get("LibDeps") or {}).get("Modules") or [])
        if isinstance(lib, Mapping) and lib.get("name")
    }
    parameters = set(sampling_parameter_names(config))
    modules = {}
    children = defaultdict(list)
    for kind, group in (
        ("Calculator", expand_calculator_modes(calculator_modules)),
        ("Operas", opera_modules or []),
    ):
        for index, module in enumerate(group):
            if not isinstance(module, Mapping):
                continue
            if "name" not in module:
                module = dict(module, name=f"{kind}{index}")
            spec = module_specs(module, module_type=kind)
            name = spec["name"]
            if name in modules or name == "Parameters":
                raise ValueError(f"Duplicate workflow module name {name!r}")
            modules[name] = spec
            mode = mode_info(module)
            if mode:
                parent, child = mode
                children[parent].append(name)
                spec["shared_runtime"] = {
                    "parent": parent, "mode": child, "pool": parent,
                    "execution_constraint": "serialized_with_sibling_modes",
                }
                spec["display_label"] = f"{name}\n(shared PackID: {parent}; serialized)"

    producers: dict[str, set[str]] = defaultdict(set)
    for name, spec in modules.items():
        for port in spec["outputs"]:
            for value in port["produced_names"]:
                producers[value].add(name)
            if port["kind"] == "file":
                producers[port["id"]].add(name)
        for port in spec["inputs"]:
            for value in port.get("published_names", []):
                if value not in parameters:
                    producers[value].add(name)

    deps = {}
    for name, spec in modules.items():
        upstream = set()
        for required in spec["required_modules"]:
            if required in children:
                upstream.update(children[required])
            elif required in modules:
                upstream.add(required)
            elif required != "Parameters" and required not in libraries:
                raise ValueError(f"Module {name!r} requires unknown module {required!r}")
        spec["library_prerequisites"] = sorted(set(spec["required_modules"]) & libraries)
        sources = {v for port in spec["inputs"] for v in port["source_names"]}
        sources.update((spec["selection"] or {}).get("variables", []))
        bindings = {}
        for value in sorted(sources):
            owners = producers.get(value, set()) - {name}
            if len(owners) > 1:
                raise ValueError(f"Module {name!r} reads {value!r} from ambiguous producers: "
                                 + ", ".join(sorted(owners)))
            if owners:
                (owner,) = owners
                bindings[value] = owner
                upstream.add(owner)
        spec["input_producers"] = bindings
        spec["upstream_modules"] = sorted(upstream)
        deps[name] = upstream
    implicit_inputs = frozenset(
        name for name, spec in modules.items() if spec["type"] == "Operas" and not spec["inputs"]
    ) if calculator_modules else frozenset()
    return WorkflowGraph(modules, dependency_layers(deps, defer=implicit_inputs))


def build_execution_plan(
    *,
    calculator_modules: Sequence[Mapping[str, Any]] | None = None,
    opera_modules: Sequence[Mapping[str, Any]] | None = None,
    include_likelihood: bool = True,
    include_nuisance: bool = False,
    config: Mapping[str, Any] | None = None,
) -> list[ExecutionStep]:
    """Build the per-point module DAG, followed by optional scoring steps."""
    graph = resolve_workflow(calculator_modules, opera_modules, config=config)
    steps = [
        ExecutionStep(type="calculator" if spec["type"] == "Calculator" else "opera",
                      name=name, layer=graph.layers[name])
        for name, spec in graph.modules.items()
    ]
    steps.sort(key=lambda step: step.layer)
    next_layer = max(graph.layers.values(), default=-1) + 1

    if include_nuisance and (steps or include_likelihood):
        steps.append(
            ExecutionStep(
                type="nuisance_optimize",
                name="NuisanceOptimize",
                layer=next_layer,
            )
        )
        next_layer += 1

    if include_likelihood and (steps or include_nuisance):
        steps.append(
            ExecutionStep(type="likelihood", name="LogLikelihood", layer=next_layer)
        )
    return steps


def build_opera_execution_plan(
    opera_modules: Sequence[Mapping[str, Any]],
    *,
    include_likelihood: bool = True,
) -> list[ExecutionStep]:
    """Build a per-point Operas plan followed by an optional likelihood step."""
    return build_execution_plan(
        opera_modules=opera_modules,
        include_likelihood=include_likelihood,
    )


def group_by_layer(steps: Sequence[ExecutionStep]) -> list[list[ExecutionStep]]:
    """Group execution steps by ascending layer index."""
    buckets: dict[int, list[ExecutionStep]] = defaultdict(list)
    for step in steps:
        buckets[int(step.layer)].append(step)
    return [buckets[layer] for layer in sorted(buckets)]


def execution_plan_template(
    opera_modules: Sequence[Mapping[str, Any]] | None = None,
    *,
    calculator_modules: Sequence[Mapping[str, Any]] | None = None,
    include_likelihood: bool = True,
    include_nuisance: bool = False,
    config: Mapping[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """JSON-serializable execution plan for Redis transport."""
    return [
        step.to_dict()
        for step in build_execution_plan(
            calculator_modules=calculator_modules,
            opera_modules=opera_modules,
            include_likelihood=include_likelihood,
            include_nuisance=include_nuisance,
            config=config,
        )
    ]


__all__ = [
    "build_execution_plan",
    "build_opera_execution_plan",
    "concurrency_groups",
    "execution_plan_template",
    "group_by_layer",
    "max_layer_width",
    "resolve_module_layers",
    "resolve_workflow",
]
