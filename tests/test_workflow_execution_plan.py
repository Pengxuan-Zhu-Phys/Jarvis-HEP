#!/usr/bin/env python3
"""Workflow execution-plan unit tests (WP-D2.2 extras)."""

from __future__ import annotations

from copy import deepcopy
import pickle
import unittest

from jarvishep2.flowchart import build_flowchart_scene_from_config
from jarvishep2.task_validation import validate_task_config
from jarvishep2.mp_context import get_spawn_context
from jarvishep2.runtime_config import workflow_has_calculator, workflow_references_sdir
from jarvishep2.workflow import (
    build_execution_plan,
    concurrency_groups,
    execution_plan_template,
    resolve_module_layers,
)

from test_layer_concurrency import SLOW_A_MODULE, SLOW_B_MODULE
from test_worker_calculator import EGGBOX_CALC_MODULE


class WorkflowExecutionPlanTests(unittest.TestCase):
    def test_plan_determinism(self) -> None:
        modules = [SLOW_A_MODULE, SLOW_B_MODULE]
        first = build_execution_plan(calculator_modules=modules, include_likelihood=False)
        second = build_execution_plan(calculator_modules=modules, include_likelihood=False)
        self.assertEqual(
            [(step.type, step.name, step.layer) for step in first],
            [(step.type, step.name, step.layer) for step in second],
        )

    def test_layering_correctness_fixture(self) -> None:
        dependent_b = dict(SLOW_B_MODULE)
        dependent_b["required_modules"] = ["SlowA"]
        layers = resolve_module_layers([SLOW_A_MODULE, dependent_b])
        plan = build_execution_plan(
            calculator_modules=[SLOW_A_MODULE, dependent_b],
            include_likelihood=False,
        )
        self.assertEqual(layers["SlowA"], 0)
        self.assertEqual(layers["SlowB"], 1)
        self.assertEqual(concurrency_groups(plan), [["SlowA"], ["SlowB"]])

    def test_concurrency_groups_match_layer_membership(self) -> None:
        modules = [SLOW_A_MODULE, SLOW_B_MODULE]
        plan = build_execution_plan(calculator_modules=modules, include_likelihood=False)
        layer_map = resolve_module_layers(modules)
        grouped = concurrency_groups(plan)
        layer_buckets: dict[int, list[str]] = {}
        for name, layer in layer_map.items():
            layer_buckets.setdefault(layer, []).append(name)
        expected = [sorted(layer_buckets[layer]) for layer in sorted(layer_buckets)]
        self.assertEqual([sorted(group) for group in grouped], expected)

    def test_file_handoff_from_mode_through_opera_uses_same_plan_and_chart(self):
        spectrum = {
            "name": "Generator", "required_modules": ["LoopTools"],
            "modes": [{"name": "spectrum", "execution": {"output": [
                {"name": "spectrum", "path": "out.slha", "type": "SLHA",
                 "variables": [{"name": "mh", "block": "MASS", "entry": 25}]}
            ]}}],
        }
        relic = {"name": "Relic", "selection": "mass > 0", "execution": {"input": [
            {"name": "relic_input", "path": "in.slha", "type": "SLHA",
             "actions": [{"type": "File", "source": "spectrum"}]}
        ]}}
        transform = {"name": "Transform", "operator": "helper.identity",
                     "input": [{"name": "x", "entry": "mh"}], "output": [{"name": "mass"}]}
        cfg = {"Calculators": {"Modules": [relic, spectrum, {"name": "Independent"}]},
               "Operas": {"Modules": [transform]}, "LibDeps": {"Modules": [{"name": "LoopTools"}]}}
        original = deepcopy(cfg)
        plan = build_execution_plan(calculator_modules=cfg["Calculators"]["Modules"],
                                    opera_modules=[transform], config=cfg, include_likelihood=False)
        self.assertEqual({s.name: s.layer for s in plan},
                         {"Generator.spectrum": 0, "Independent": 0, "Transform": 1, "Relic": 2})
        scene = build_flowchart_scene_from_config(cfg)
        nodes = {n["id"]: n for n in scene["nodes"]}
        for step in plan:
            self.assertEqual(nodes[step.name]["layer"], f"layer_{step.layer + 2}")
        self.assertEqual(nodes["Relic"]["metadata"]["input_producers"],
                         {"spectrum": "Generator.spectrum", "mass": "Transform"})
        self.assertIn(("lib::LoopTools", "Generator.spectrum"), {
            (edge["source"]["node"], edge["target"]["node"]) for edge in scene["edges"]
        })
        self.assertEqual(cfg, original)
        from jarvishep2.flowchart import build_flowchart_scene
        simple = {n["id"]: n["layer"] for n in build_flowchart_scene(plan)["nodes"]}
        self.assertEqual(simple["Relic"], nodes["Relic"]["layer"])

    def test_dependency_errors_are_shared_by_validation_plan_and_flowchart(self):
        def opera(name, reads, writes):
            return {"name": name, "operator": "helper.eggbox2d",
                    "input": [{"name": "x", "entry": reads}], "output": [{"name": writes}]}

        a, b = opera("A", "x", "y"), opera("B", "y", "x")
        for modules, diagnostic in [
            ([a, b], "cycle"),
            ([a, dict(a, name="Other"), opera("Reader", "y", "z")], "ambiguous producers"),
            ([dict(a, required_modules=["MissingLibrary"])], "unknown module"),
        ]:
            with self.subTest(diagnostic=diagnostic):
                cfg = {"Scan": {"name": "bindings"}, "EnvReqs": {},
                       "Sampling": {"Method": "Random", "Bounds": {"point_number": 1},
                                    "Variables": [{"name": "p", "distribution": {"type": "Flat",
                                                  "parameters": {"min": 0, "max": 1}}}]},
                       "Operas": {"Modules": modules}}
                issues = validate_task_config(cfg, strict=True).errors()
                if diagnostic == "ambiguous producers":
                    # Task validation catches the duplicate before building the workflow.
                    self.assertEqual([(i.code, i.path) for i in issues],
                                     [("JV2-VAR-013", "Operas.Modules[1].output[0].name")])
                    self.assertIn("Operas.Modules[0].output[0].name", issues[0].message)
                else:
                    self.assertTrue(any(diagnostic in i.message for i in issues), issues)
                with self.assertRaisesRegex(ValueError, diagnostic):
                    build_execution_plan(opera_modules=modules)
                with self.assertRaisesRegex(ValueError, diagnostic):
                    build_flowchart_scene_from_config(cfg)

    def test_literals_and_local_aliases_do_not_create_dependencies(self):
        calc = {"name": "Calc", "execution": {"input": [
            {"name": "alias", "path": "in", "actions": [{"type": "Dump", "variables": [
                {"name": "alias", "value": 7}, {"name": "v", "expression": "2"}
            ]}]}]}}
        reader = {"name": "Read", "operator": "op", "input": [
            {"name": "alias", "entry": "parameter"}, {"name": "scaled", "expression": "2 * alias"}]}
        producer = {"name": "Other", "operator": "other", "required_modules": ["Read", "Calc"],
                    "output": [{"name": "alias"}, {"name": "v"}]}
        plan = build_execution_plan(calculator_modules=[calc], opera_modules=[producer, reader])
        self.assertEqual(concurrency_groups(plan), [["Calc", "Read"], ["Other"], ["LogLikelihood"]])

    def test_opaque_opera_waits_for_calculators_and_can_feed_a_consumer(self):
        producer = {"name": "Spectrum", "execution": {"output": [{"name": "spectrum"}]}}
        opaque = {"name": "WholeSample", "operator": "op", "output": [{"name": "mass"}]}
        consumer = {"name": "Consumer", "selection": "mass > 0"}
        plan = build_execution_plan(calculator_modules=[consumer, producer], opera_modules=[opaque],
                                    include_likelihood=False)
        self.assertEqual(concurrency_groups(plan), [["Spectrum"], ["WholeSample"], ["Consumer"]])

    def test_workflow_flags_on_calculator_vs_opera_configs(self) -> None:
        calc_config = {
            "Calculators": {
                "Modules": [
                    {
                        "name": "EggBox",
                        "execution": {"commands": [{"cmd": "run", "cwd": "@Sdir"}]},
                    }
                ]
            }
        }
        opera_config = {
            "Operas": {
                "Modules": [{"name": "Trivial", "function": "lambda x: x"}],
            }
        }
        self.assertTrue(workflow_has_calculator(calc_config))
        self.assertFalse(workflow_has_calculator(opera_config))
        self.assertTrue(workflow_references_sdir(calc_config))
        self.assertFalse(workflow_references_sdir(opera_config))

    def test_execution_plan_template_pickles_under_spawn(self) -> None:
        template = execution_plan_template(
            calculator_modules=[EGGBOX_CALC_MODULE],
            include_likelihood=True,
        )
        blob = pickle.dumps(template, protocol=pickle.HIGHEST_PROTOCOL)
        restored = pickle.loads(blob)
        self.assertEqual(restored, template)
        self.assertEqual(get_spawn_context().get_start_method(), "spawn")

    def test_flowchart_export_from_execution_plan(self) -> None:
        """D12.3: plan-driven export stays jarvisplot.scene/v1 (no longer skipped)."""
        from jarvishep2.flowchart import build_flowchart_scene

        plan = build_execution_plan(
            calculator_modules=[{"name": "EggBox"}],
            opera_modules=[{"name": "Prep"}],
            include_likelihood=True,
        )
        scene = build_flowchart_scene(plan, scan_name="unit", project_name="t")
        self.assertEqual(scene["schema"], "jarvisplot.scene/v1")
        self.assertEqual(scene["scene_type"], "flowchart")
        ids = {node["id"] for node in scene["nodes"]}
        self.assertIn("Parameters", ids)
        self.assertIn("EggBox", ids)
        self.assertIn("Prep", ids)
        # Likelihood is not drawn on the flowchart by default.
        self.assertNotIn("LogLikelihood", ids)
        # Layer indices are 1-based like V1 (Parameters = layer_1).
        param = next(n for n in scene["nodes"] if n["id"] == "Parameters")
        self.assertEqual(param["layer"], "layer_1")


if __name__ == "__main__":
    unittest.main()
