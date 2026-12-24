#!/usr/bin/env python3
"""D14 task YAML validation gate."""

from __future__ import annotations

import contextlib
import io
import json
import os
import tempfile
import unittest
from copy import deepcopy

from jarvishep2.client import dispatch_run, dispatch_validate, main
from jarvishep2.task_config import TaskCardLoadError, load_task_yaml
from jarvishep2.task_validation import (
    ConfigValidationError,
    format_report,
    validate_or_raise,
    validate_task_config,
)


def _minimal_dynesty_config(**overrides) -> dict:
    base = {
        "Scan": {"name": "valtest"},
        "Sampling": {
            "Method": "Dynesty",
            "Variables": [
                {
                    "name": "x",
                    "description": "dim",
                    "distribution": {
                        "type": "Flat",
                        "parameters": {"min": 0.0, "max": 1.0},
                    },
                }
            ],
            "Bounds": {
                "nlive": 50,
                "seed": 1,
                "dlogz": 0.5,
                "run_nested": {"print_progress": True},
            },
        },
        "EnvReqs": {"V2": {"workers": 2, "batch_size": 16}},
        "Calculators": {},
    }
    cfg = deepcopy(base)
    for key, value in overrides.items():
        cfg[key] = value
    return cfg


class TaskValidationKernelTests(unittest.TestCase):
    def test_expression_constants_are_reserved_at_sample_definitions(self) -> None:
        cfg = _minimal_dynesty_config()
        for name in ("E", "pi", "PI", "Pi", "Inf", "I", "oo", "nan"):
            with self.subTest(name=name):
                cfg["Sampling"]["Variables"][0]["name"] = name
                error, = validate_task_config(cfg).errors()
                self.assertEqual((error.code, error.path), ("JV2-VAR-014", "Sampling.Variables[0].name"))

        cfg["Sampling"]["Variables"][0]["name"] = "energy"
        cfg["Sampling"]["LogLikelihood"] = [{"name": "LogL", "expression": "-energy/100 + log(E)"}]
        cfg["Operas"] = {"Modules": [{"name": "E", "operator": "fixture.read",
                                    "output": [{"name": "measured", "entry": "E"}]}]}
        validate_or_raise(cfg)
        cfg["Operas"]["Modules"][0]["output"][0]["name"] = "E"
        self.assertEqual(validate_task_config(cfg).errors()[0].path, "Operas.Modules[0].output[0].name")
        del cfg["Operas"]
        output = {"name": "file", "type": "JSON", "path": "out.json",
                  "variables": [{"name": "E", "entry": "energy"}]}
        cfg["Calculators"] = {"Modules": [{"name": "Calc", "execution": {"output": [output]}}]}
        error, = validate_task_config(cfg).errors()
        self.assertEqual(error.path, "Calculators.Modules[0].execution.output[0].variables[0].name")

    def test_likelihood_cannot_shadow_parser_names(self) -> None:
        cfg = _minimal_dynesty_config()
        for name in ("beta", "gamma", "S", "N"):
            with self.subTest(name=name):
                cfg["Sampling"]["Variables"][0]["name"] = name
                cfg["Sampling"]["LogLikelihood"] = [{"name": "LogL", "expression": f"-{name}/100"}]
                error, = validate_task_config(cfg).errors()
                self.assertIn(name, error.message)
                self.assertIn("rename", error.suggestion.lower())

    def test_duplicate_sample_definitions_report_both_paths(self) -> None:
        cfg = _minimal_dynesty_config()
        x = cfg["Sampling"]["Variables"][0]
        term = {"name": "rate", "expression": "x"}
        op = {"name": "Read", "operator": "fixture.read", "output": [{"name": "rate"}]}
        cases = [
            ({"Variables": [x, x]}, [], "Variables[0].name", "Sampling.Variables[1].name"),
            ({"Mapper": [term]}, [op], "Mapper[0].name", "Operas.Modules[0].output[0].name"),
            ({"LogLikelihood": [term, term]}, [], "LogLikelihood[0].name", "Sampling.LogLikelihood[1].name"),
            ({"Nuisance": {"variables": [x]}}, [], "Variables[0].name", "Sampling.Nuisance.variables[0].name"),
            ({}, [dict(op, output=[{"name": "x"}])], "Variables[0].name", "Operas.Modules[0].output[0].name"),
            ({}, [dict(op, output=op["output"] * 2)], "output[0].name", "Operas.Modules[0].output[1].name"),
        ]
        for sampling, modules, first, second in cases:
            with self.subTest(second=second, first=first):
                card = deepcopy(cfg)
                card["Sampling"].update(sampling)
                card["Operas"] = {"Modules": modules}
                errors = validate_task_config(card).errors()
                self.assertEqual([(e.code, e.path) for e in errors], [("JV2-VAR-013", second)])
                self.assertIn(first, errors[0].message)

    def test_calculator_mode_and_opera_share_one_output_namespace(self) -> None:
        output = {"name": "out", "type": "JSON", "path": "out.json",
                  "variables": [{"name": "rate", "entry": "rate"}]}
        mode = {"name": "fast", "execution": {"output": [output]}}
        card = _minimal_dynesty_config(
            Calculators={"Modules": [{"name": "Calc", "path": "runtime/Calc/@PackID",
                                      "clone_shadow": True, "modes": [mode]}]},
            Operas={"Modules": [{"name": "Next", "operator": "fixture.read",
                                 "output": [{"name": "rate"}]}]},
        )
        errors = validate_task_config(card).errors()
        self.assertEqual([e.code for e in errors], ["JV2-VAR-013"])
        self.assertIn("Calculators.Modules[0].modes[0].execution.output[0].variables[0].name",
                      errors[0].message)

    def test_input_aliases_and_parameter_references_can_repeat(self) -> None:
        card = _minimal_dynesty_config()
        dump = {"type": "Dump", "variables": [{"name": "x", "expression": "x * Pi"}]}
        source = {"type": "JSON", "name": "input", "path": "in.json", "actions": [dump]}
        card["Calculators"] = {"Modules": [{"name": "Calc", "execution": {"input": [source]}}]}
        card["Operas"] = {"Modules": [
            {"name": name, "operator": "fixture.read", "input": [{"name": "x", "entry": "x"}],
             "output": [{"name": name, "entry": "value"}]} for name in ("a", "b")
        ]}
        card["Sampling"]["LogLikelihood"] = [{"name": "LogL", "expression": "a + b + x"}]
        validate_or_raise(card)
        dump["variables"][0]["name"] = "a"
        errors = validate_task_config(card).errors()
        self.assertEqual([e.code for e in errors], ["JV2-VAR-013"])
        self.assertIn("input[0].actions[0].variables[0].name", errors[0].message)

    def test_explicit_csv_columns_are_checked_before_deduplication(self) -> None:
        bounds = {"path": "points.csv", "variables": ["x", "x"]}
        card = _minimal_dynesty_config(Sampling={"Method": "CSV", "Bounds": bounds})
        errors = validate_task_config(card).errors()
        self.assertEqual([e.code for e in errors], ["JV2-VAR-013"])
        self.assertIn("Sampling.Bounds.variables[0]", errors[0].message)
        self.assertEqual(errors[0].path, "Sampling.Bounds.variables[1]")

    def test_many_errors_render_reference_table_before_details(self) -> None:
        cfg = _minimal_dynesty_config()
        cfg["Scan"]["naem"] = "typo"
        cfg["Sampling"]["Variables"] = []
        report = validate_task_config(cfg)
        rendered = format_report(report)
        self.assertIn("Error summary (reference only):", rendered)
        self.assertIn("| Code", rendered)
        self.assertIn("Detailed diagnostics:", rendered)
        self.assertIn("This table is only a quick reference.", rendered)

    def test_empty_summary_table_is_safe_and_ascii_only(self) -> None:
        from jarvishep2.task_validation import _format_issue_summary_table
        rendered = _format_issue_summary_table([])
        self.assertIn("| YAML path", rendered)
        self.assertTrue(all(ord(char) < 128 for char in rendered))

    def test_non_ascii_key_is_an_encoding_error_before_schema(self) -> None:
        cfg = _minimal_dynesty_config()
        cfg["Scan"]["\u540d\u79f0"] = "scan"
        report = validate_task_config(cfg)
        self.assertEqual([issue.code for issue in report.errors()], ["JV2-ENC-001"])
        issue = report.errors()[0]
        self.assertIn("$.Scan.\\u540d\\u79f0", issue.path)
        self.assertIn("position(s) 1, 2", issue.message)
        self.assertIn("Chinese text in a # comment", issue.hint or "")

    def test_non_ascii_scan_name_and_description_are_encoding_errors(self) -> None:
        cfg = _minimal_dynesty_config()
        cfg["Scan"]["name"] = "\u6697\u7269\u8d28"
        cfg["Sampling"]["Variables"][0]["description"] = "\u4e2d\u6587\u8bf4\u660e"
        report = validate_task_config(cfg)
        self.assertEqual([issue.code for issue in report.errors()], ["JV2-ENC-001", "JV2-ENC-001"])
        self.assertEqual({issue.path for issue in report.errors()}, {
            "$.Sampling.Variables[0].description", "$.Scan.name",
        })
        self.assertTrue(all(ord(char) < 128 for char in format_report(report)))

    def test_non_ascii_comment_is_discarded_before_encoding_validation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "comment.yaml")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write(
                    "# \u8fd9\u662f\u5141\u8bb8\u7684\u4e2d\u6587\u6ce8\u91ca\n"
                    "Scan:\n  name: ascii-scan\n"
                    "Sampling:\n  Method: Random\n"
                    "  Bounds:\n    point_number: 1\n"
                    "  Variables:\n    - name: x\n"
                    "      distribution:\n        type: Flat\n"
                    "        parameters: {min: 0.0, max: 1.0}\n"
                    "EnvReqs: {}\n"
                    "Calculators: {}\n"
                )
            report = validate_task_config(load_task_yaml(path))
        self.assertFalse([issue for issue in report.errors() if issue.code == "JV2-ENC-001"])

    def test_cyrillic_homoglyph_is_an_encoding_error(self) -> None:
        cfg = _minimal_dynesty_config()
        cfg["Scan"]["n\u0430me"] = "scan"  # Cyrillic a, not ASCII a.
        report = validate_task_config(cfg)
        self.assertEqual([issue.code for issue in report.errors()], ["JV2-ENC-001"])

    def test_non_ascii_key_keeps_unrelated_schema_errors_in_one_report(self) -> None:
        cfg = _minimal_dynesty_config()
        cfg["Scan"].update({"\u540d\u79f0": "scan", "naem": "scan"})
        report = validate_task_config(cfg)
        encoding = [item for item in report.errors() if item.code == "JV2-ENC-001"]
        schema = [item for item in report.errors() if item.code == "JV2-SCH-001"]
        self.assertEqual(len(encoding), 1)
        self.assertEqual(len(schema), 1)
        self.assertEqual(schema[0].path, "$.Scan")
        self.assertIn("Did you mean 'name'?", schema[0].suggestion or "")
        self.assertNotIn("\\u540d\\u79f0", schema[0].message)

    def test_root_block_typos_are_closed_and_actionable(self) -> None:
        expected = {
            "Calculater": "Calculators",
            "Opera": "Operas",
            "EnvReq": "EnvReqs",
            "Scam": "Scan",
        }
        for typo, canonical in expected.items():
            with self.subTest(typo=typo):
                cfg = _minimal_dynesty_config()
                cfg["Calculators"] = {"Modules": []}
                cfg["Operas"] = {"Modules": []}
                value = cfg.pop(canonical)
                cfg[typo] = value
                schema = [
                    item for item in validate_task_config(cfg).errors()
                    if item.code == "JV2-SCH-001"
                ]
                matching = [
                    item for item in schema
                    if typo in item.message
                    and f"Did you mean {canonical!r}?" in (item.suggestion or "")
                ]
                self.assertEqual(len(matching), 1)
                self.assertEqual(matching[0].path, "$")

    def test_libdeps_is_a_declared_closed_top_level_block(self) -> None:
        cfg = _minimal_dynesty_config()
        cfg["LibDeps"] = {
            "path": "deps/library",
            "make_parallel": 2,
            "Modules": [{
                "name": "Tool",
                "installed": False,
                "installation": {
                    "path": "deps/library/Tool",
                    "source": "deps/source/tool.tar.gz",
                    "commands": ["make"],
                },
            }],
            "registered_executables": [{
                "name": "tool",
                "source": "deps/library/Tool/tool",
                "resolution": "direct_path",
            }],
        }
        self.assertFalse([item for item in validate_task_config(cfg).errors() if item.code == "JV2-SCH-001"])

        cfg["LibDeps"]["Moduels"] = []
        schema = [item for item in validate_task_config(cfg).errors() if item.code == "JV2-SCH-001"]
        self.assertEqual(len(schema), 1)
        self.assertIn("Did you mean 'Modules'?", schema[0].suggestion or "")

    def test_removed_v1_root_blocks_explain_the_required_migration(self) -> None:
        expected = {
            "Likelihood": "Move its expressions to Sampling.LogLikelihood",
            "Mapper": "not a V2 task-card interface",
            "project_name": "not a V2 task-card interface",
            "Utils": "Utils.interpolations_1D moved to Jarvis-Operas",
        }
        for key, expected_suggestion in expected.items():
            with self.subTest(key=key):
                cfg = _minimal_dynesty_config()
                cfg[key] = {} if key != "project_name" else "legacy-name"
                schema = [
                    item for item in validate_task_config(cfg).errors()
                    if item.code == "JV2-SCH-001"
                ]
                self.assertEqual(len(schema), 1)
                self.assertEqual(schema[0].path, "$")
                self.assertIn(expected_suggestion, schema[0].suggestion or "")

    def test_valid_dynesty_passes(self) -> None:
        report = validate_task_config(_minimal_dynesty_config())
        self.assertTrue(report.ok)
        self.assertEqual(report.errors(), [])

    def test_invalid_values_report_their_error_code(self) -> None:
        # Each row changes one field of the minimal Dynesty card. Checkpoint
        # settings live in EnvReqs.V2 only, not in Sampling.Bounds.run_nested.
        cases = (
            ({"Sampling.Method": "Dynestyy"}, "JV2-MTH-003"),
            ({"Sampling.Method": "  "}, "JV2-MTH-002"),
            ({"Sampling.Variables.0.distribution.type": "flat"}, "JV2-VAR-002"),
            ({"Sampling.Variables.0.name": ""}, "JV2-VAR-012"),
            ({"Sampling.Variables.0.distribution.parameters": {"min": 0.0}}, "JV2-VAR-031"),
            (
                {"Sampling.Variables.0.distribution.parameters": {"min": 1.0, "max": 0.0}},
                "JV2-VAR-034",
            ),
            ({"Sampling.Bounds.live": 50}, "JV2-BND-001"),
            ({"Sampling.Bounds.nlive": "auto"}, "JV2-BND-010"),
            ({"Sampling.Bounds.dynamic": True}, "JV2-BND-012"),
            ({"Sampling.Method": "MultiNest", "Sampling.Bounds.dynamic": True}, "JV2-BND-012"),
            (
                {
                    "Sampling.Bounds.run_nested": {
                        "dlogz": 0.5,
                        "checkpoint_every": 15,
                        "checkpoint_file": "foo.pkl",
                        "resume": True,
                    }
                },
                "JV2-BND-021",
            ),
            ({"EnvReqs.V2.archiver": {"mode": "turbo"}}, "JV2-ARC-010"),
            ({"EnvReqs.V2.archiver": {"mode": "process", "async_io": True}}, "JV2-ARC-002"),
            ({"EnvReqs.V2.archiver": {"max_hdf5_bytes": 0}}, "JV2-ARC-014"),
            ({"EnvReqs.V2.workers": "many"}, "JV2-ENV-010"),
            ({"EnvReqs.V2.checkpoint": {"heartbeat": 15}}, "JV2-ENV-012"),
            ({"EnvReqs.V2.checkpoint_heartbeat_sec": 30}, "JV2-ENV-014"),
            ({"EnvReqs.V2.checkpoint": {"history_tail": 256}}, "JV2-ENV-013"),
            (
                {"Operas": {"Modules": [{"name": "T", "operator": "x", "call_mode": "maybe"}]}},
                "JV2-OPR-001",
            ),
        )
        for changes, code in cases:
            with self.subTest(changes=changes):
                cfg = _minimal_dynesty_config()
                for dotted, value in changes.items():
                    *parents, leaf = dotted.split(".")
                    target = cfg
                    for key in parents:
                        target = target[int(key)] if isinstance(target, list) else target[key]
                    target[leaf] = value
                report = validate_task_config(cfg)
                self.assertFalse(report.ok)
                self.assertIn(code, {item.code for item in report.errors()})

    def test_sample_directory_compress_level(self) -> None:
        for level in (0, 1, 9, -1, 10, 9.8, -0.5, True):
            with self.subTest(level=level):
                cfg = _minimal_dynesty_config()
                cfg["EnvReqs"]["V2"]["sample_directory"] = {"compress_level": level}
                report = validate_task_config(cfg)
                if type(level) is int and 0 <= level <= 9:
                    self.assertTrue(report.ok, report.errors())
                else:
                    self.assertTrue(any(
                        item.code == "JV2-ENV-052" and item.path == "EnvReqs.V2.sample_directory.compress_level"
                        for item in report.errors()
                    ))

    def test_envreqs_boolean_fields_reject_strings(self) -> None:
        cases = (
            (
                "EnvReqs.V2.sample_directory.enabled",
                {"sample_directory": {"enabled": "false"}},
                "JV2-ENV-053",
            ),
            (
                "EnvReqs.V2.sample_directory.pack",
                {"sample_directory": {"pack": "false"}},
                "JV2-ENV-053",
            ),
            (
                "EnvReqs.V2.archiver.delete_after_archive",
                {"archiver": {"delete_after_archive": "false"}},
                "JV2-ARC-015",
            ),
            (
                "EnvReqs.V2.archiver.pack_buckets",
                {"archiver": {"pack_buckets": "false"}},
                "JV2-ARC-015",
            ),
            (
                "EnvReqs.V2.factory.archive_backpressure.enabled",
                {"factory": {"archive_backpressure": {"enabled": "false"}}},
                "JV2-ENV-038",
            ),
            (
                "EnvReqs.V2.factory.archive_backpressure.high_water_sec",
                {"factory": {"archive_backpressure": {"high_water_sec": float("inf")}}},
                "JV2-ENV-038",
            ),
            (
                "EnvReqs.V2.factory.archive_backpressure.low_water_sec",
                {"factory": {"archive_backpressure": {"low_water_sec": 11}}},
                "JV2-ENV-038",
            ),
        )
        for path, value, code in cases:
            with self.subTest(path=path):
                cfg = _minimal_dynesty_config()
                cfg["EnvReqs"]["V2"] = value
                report = validate_task_config(cfg)
                self.assertFalse(report.ok)
                self.assertTrue(
                    any(item.code == code and item.path == path for item in report.errors()),
                    [item.format_line() for item in report.errors()],
                )

    def test_bridson_requires_length_and_radius(self) -> None:
        cfg = {
            "Scan": {"name": "b"},
            "Sampling": {
                "Method": "Bridson",
                "Variables": [
                    {
                        "name": "x",
                        "description": "x",
                        "distribution": {
                            "type": "Flat",
                            "parameters": {"min": 0.0, "max": 1.0},
                        },
                    },
                    {
                        "name": "y",
                        "description": "y",
                        "distribution": {
                            "type": "Flat",
                            "parameters": {"min": 0.0, "max": 1.0, "length": 1.0},
                        },
                    },
                ],
            },
        }
        report = validate_task_config(cfg)
        self.assertFalse(report.ok)
        codes = {i.code for i in report.errors()}
        self.assertIn("JV2-VAR-031", codes)  # missing length on x
        self.assertIn("JV2-MTH-010", codes)  # missing radius

    def test_check_modules_accepts_csv_only_card(self) -> None:
        cfg = {
            "Scan": {"name": "cm"},
            "Sampling": {
                "Method": "NotARealMethod",
            },
            "EnvReqs": {"V2": {"check_modules": {"data": "points.csv"}}},
            "Calculators": {},
        }
        # Leftover invalid Method is OK when CSV path is configured.
        report = validate_task_config(cfg, check_modules=True)
        self.assertTrue(report.ok)
        report2 = validate_task_config(cfg)
        self.assertFalse(report2.ok)

    def test_check_command_without_method_uses_default_data(self) -> None:
        """Only the explicit Jarvis check validation path enables check mode."""
        cfg = {
            "Scan": {"name": "cm"},
            "Sampling": {},
            "EnvReqs": {},
            "Calculators": {},
        }
        report = validate_task_config(cfg, check_modules=True)
        self.assertTrue(report.ok, [i.format_line() for i in report.errors()])
        self.assertFalse(validate_task_config(cfg).ok)

    def test_check_flag_on_scan_card_allows_method_smoke(self) -> None:
        """CLI `check` on a normal Dynesty/MultiNest card may use sampler smoke points."""
        cfg = _minimal_dynesty_config()
        report = validate_task_config(cfg, check_modules=True)
        self.assertTrue(report.ok, [i.format_line() for i in report.errors()])

    def test_check_modules_settings_are_closed_and_typed(self) -> None:
        cases = (
            ({"unknown": True}, "JV2-ENV-061"),
            ({"data": ""}, "JV2-ENV-062"),
            ({"n_samples": 0}, "JV2-ENV-063"),
            ({"timeout_sec": 0}, "JV2-ENV-064"),
        )
        for block, code in cases:
            with self.subTest(block=block):
                cfg = _minimal_dynesty_config()
                cfg["EnvReqs"]["V2"]["check_modules"] = block
                report = validate_task_config(cfg, check_modules=True)
                self.assertTrue(any(item.code == code for item in report.errors()))

    def test_io_save_key_is_valid_in_strict_mode(self) -> None:
        cfg = _minimal_dynesty_config()
        cfg["Calculators"] = {
            "Modules": [
                {
                    "name": "X",
                    "execution": {
                        "path": ".",
                        "commands": ["true"],
                        "input": [{"name": "a", "path": "input.txt", "type": "Text", "save": True}],
                        "output": [],
                    },
                }
            ]
        }
        report = validate_task_config(cfg)
        self.assertTrue(report.ok)
        self.assertFalse(report.warnings())
        strict = validate_task_config(cfg, strict=True)
        self.assertTrue(strict.ok)

    def test_raise_if_errors(self) -> None:
        cfg = _minimal_dynesty_config()
        cfg["Sampling"]["Method"] = "Nope"
        with self.assertRaises(ConfigValidationError) as ctx:
            validate_or_raise(cfg)
        self.assertIn("JV2-MTH-003", str(ctx.exception))

    def test_author_prose_keeps_unicode_in_format_line(self) -> None:
        """D23.14: suggestion/example/hint keep Unicode; path/message still escape users."""
        from jarvishep2.task_validation import issue

        item = issue(
            "error",
            "JV2-MAP-007",
            "Sampling.Mapper[0]",
            "cannot compile Mapper expression",
            hint="See Operas docs → constants",
            suggestion="If this uses pdg.mZ, math.add, … check registration.",
            example='expression: "pdg.mZ * cos(t)"  # ≥ 0',
        )
        line = item.format_line()
        self.assertIn("…", line)
        self.assertIn("→", line)
        self.assertIn("≥", line)
        self.assertNotIn("\\u2026", line)
        self.assertNotIn("\\u2192", line)
        self.assertNotIn("\\u2265", line)
        # Path/message still escape user-provided non-ASCII.
        weird = issue("error", "JV2-X", "Sampling.变量", "value '测' is invalid")
        rendered = weird.format_line()
        self.assertIn("\\u", rendered)
        self.assertNotIn("测", rendered)

    def test_operas_constant_as_module_operator_rejected(self) -> None:
        """D23.4: operator must not name a namespace constant (JV2-OPR-002)."""
        try:
            from jarvis_operas import build_constant_dicts
        except ImportError:
            self.skipTest("Jarvis-Operas not installed")
        constants = build_constant_dicts()
        if "pdg.mZ" not in constants:
            self.skipTest("pdg.mZ not registered")

        cfg = _minimal_dynesty_config()
        cfg["Operas"] = {
            "Modules": [
                {
                    "name": "Const",
                    "operator": "pdg.mZ",
                    "call_mode": "call",
                    "input": [],
                    "output": [{"name": "m", "entry": "m"}],
                }
            ]
        }
        report = validate_task_config(cfg)
        self.assertFalse(report.ok)
        errors = [i for i in report.errors() if i.code == "JV2-OPR-002"]
        self.assertEqual(len(errors), 1)
        self.assertIn("pdg.mZ", errors[0].message)
        self.assertIn("expression", errors[0].message)
        # Guidance should point at bare constant form.
        suggestion = (errors[0].suggestion or "").lower()
        example = errors[0].example or ""
        self.assertTrue(
            "constant" in suggestion or "pdg" in example,
            msg=f"suggestion={errors[0].suggestion!r} example={example!r}",
        )


class TaskValidationCliTests(unittest.TestCase):
    def test_duplicate_output_stops_validate_run_and_check_before_bootstrap(self) -> None:
        card = _minimal_dynesty_config(Operas={"Modules": [
            {"name": "First", "operator": "fixture.limit",
             "output": [{"name": "rate", "entry": "value", "unit": "fb"}]},
            {"name": "Second", "operator": "fixture.limit", "required_modules": ["First"],
             "selection": False, "output": [{"name": "rate", "entry": "value"}]},
        ]})
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "task.yaml")
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(card, handle)
            for command in ("validate", "run", "check"):
                with self.subTest(command=command), contextlib.redirect_stderr(io.StringIO()) as err:
                    code = main([command, path])
                    self.assertEqual(code, 2)
                    for text in ("JV2-VAR-013", "rate", "Operas.Modules[0].output[0].name",
                                 "Operas.Modules[1].output[0].name"):
                        self.assertIn(text, err.getvalue())
                    self.assertFalse(os.path.exists(os.path.join(tmp, "outputs")))

    def test_validate_exit_codes(self) -> None:
        dynesty_card = (
            "Scan:\n  name: v\n"
            "Sampling:\n"
            "  Method: Dynesty\n"
            "  Variables:\n"
            "    - name: x\n"
            "      description: d\n"
            "      distribution:\n"
            "        type: {type}\n"
            "        parameters: {{min: 0.0, max: 1.0}}\n"
        )
        random_card = (
            "Scan:\n  name: v\n"
            "Sampling:\n"
            "  Method: Random\n"
            "  Bounds:\n"
            "    point_number: 10\n"
            "  Variables:\n"
            "    - name: x\n"
            "      description: d\n"
            "      distribution:\n"
            "        type: Flat\n"
            "        parameters: {min: 0.0, max: 1.0}\n"
            "EnvReqs: {}\n"
            "Calculators: {}\n"
        )
        valid_dynesty = (
            dynesty_card.format(type="Flat")
            + "  Bounds:\n    nlive: 20\nEnvReqs: {}\nCalculators: {}\n"
        )
        cases = (
            ("valid card", valid_dynesty, lambda path: dispatch_validate(path, as_json=True), 0),
            (
                "distribution typo",
                dynesty_card.format(type="flat"),
                lambda path: dispatch_validate(path, as_json=True),
                2,
            ),
            ("main validate", random_card, lambda path: main(["validate", path, "--json"]), 0),
        )
        for label, text, call, expected in cases:
            with self.subTest(label), tempfile.TemporaryDirectory() as tmp:
                path = os.path.join(tmp, "task.yaml")
                with open(path, "w", encoding="utf-8") as handle:
                    handle.write(text)
                self.assertEqual(call(path), expected)

    def test_dispatch_validate_json_contains_actionable_guidance(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "task.yaml")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("Sampling:\n  Method: Random\n  Variables: []\n")
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                code = dispatch_validate(path, as_json=True)
            self.assertEqual(code, 2)
            issues = json.loads(stdout.getvalue())["issues"]
            random_issue = next(item for item in issues if item["code"] == "JV2-MTH-020")
            self.assertIn("point_number", random_issue["suggestion"])
            self.assertIn("point_number: 100", random_issue["example"])

    def test_dispatch_validate_reports_yaml_syntax_with_guidance(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "broken.yaml")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("Sampling:\n  Method: Random\n    point_number: 10\n")
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                code = dispatch_validate(path, as_json=True)
            self.assertEqual(code, 2)
            issue = json.loads(stdout.getvalue())["issues"][0]
            self.assertEqual(issue["code"], "JV2-YAML-001")
            self.assertIn("indentation", issue["suggestion"])
            self.assertIn("Method: Random", issue["example"])

    def test_dispatch_run_rejects_invalid_cards_before_creating_outputs(self) -> None:
        random_card = (
            "Sampling:\n  Method: Random\n"
            "  Bounds:\n    point_number: 1\n"
            "  Variables:\n    - name: x\n"
            "      distribution:\n        type: Flat\n"
            "        parameters: {min: 0.0, max: 1.0}\n"
        )
        cases = (
            (
                "YAML syntax",
                "Sampling:\n  Method: Random\n    point_number: 10\n",
                ("JV2-YAML-001", "suggestion:"),
                False,
            ),
            (
                "non-ASCII scan name",
                "Scan:\n  name: \u6697\u7269\u8d28\n" + random_card
                + "EnvReqs: {}\nCalculators: {}\n",
                ("JV2-ENC-001",),
                True,
            ),
            (
                "top-level calculator typo",
                "Scan:\n  name: typo-scan\n" + random_card
                + "Calculater:\n  Modules: []\nEnvReqs: {}\n",
                ("JV2-SCH-001", "Did you mean 'Calculators'?"),
                False,
            ),
        )
        # once: the code appears exactly once in stderr, not once per field.
        for label, text, fragments, once in cases:
            with self.subTest(label), tempfile.TemporaryDirectory() as tmp:
                path = os.path.join(tmp, "task.yaml")
                with open(path, "w", encoding="utf-8") as handle:
                    handle.write(text)
                stderr = io.StringIO()
                with contextlib.redirect_stderr(stderr):
                    code = dispatch_run(path)
                self.assertEqual(code, 2)
                for fragment in fragments:
                    self.assertIn(fragment, stderr.getvalue())
                if once:
                    self.assertEqual(stderr.getvalue().count(fragments[0]), 1)
                self.assertFalse(os.path.exists(os.path.join(tmp, "outputs")))

    def test_referenced_default_yaml_syntax_has_the_same_diagnostic(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            task_path = os.path.join(tmp, "task.yaml")
            default_path = os.path.join(tmp, "environment.yaml")
            with open(default_path, "w", encoding="utf-8") as handle:
                handle.write("EnvReqs:\n  V2:\n    workers: 2\n      batch_size: 1\n")
            with open(task_path, "w", encoding="utf-8") as handle:
                handle.write(
                    "EnvReqs:\n"
                    "  Check_default_dependencies:\n"
                    "    required: true\n"
                    "    default_yaml_path: environment.yaml\n"
                )
            with self.assertRaises(TaskCardLoadError) as ctx:
                load_task_yaml(task_path)
            self.assertEqual(ctx.exception.code, "JV2-YAML-001")
            self.assertIn("default environment YAML", str(ctx.exception))

    def test_load_task_yaml_then_gate_on_core(self) -> None:
        from jarvishep2.core import Jarvis2Core

        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "task.yaml")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write(
                    "Scan:\n  name: v\n"
                    "Sampling:\n"
                    "  Method: Dynestyy\n"
                    "  Variables:\n"
                    "    - name: x\n"
                    "      description: d\n"
                    "      distribution:\n"
                    "        type: Flat\n"
                    "        parameters: {min: 0.0, max: 1.0}\n"
                )
            core = Jarvis2Core()
            with self.assertRaises(ConfigValidationError):
                core.load_task_yaml(path)


class SamplingTemplateGateTests(unittest.TestCase):
    """Golden sampling templates must pass when embedded in a minimal task."""

    TEMPLATE_DIR = os.path.join(
        os.path.dirname(__file__),
        "..",
        "jarvishep2",
        "project_template",
        "bin",
        "sampling",
    )

    def test_simple_templates_pass(self) -> None:
        import yaml

        for name in (
            "Sampling_Dynesty_Simple.yaml",
            "Sampling_MultiNest_Simple.yaml",
        ):
            path = os.path.join(self.TEMPLATE_DIR, name)
            if not os.path.isfile(path):
                self.skipTest(f"missing template {name}")
            with open(path, "r", encoding="utf-8") as handle:
                fragment = yaml.safe_load(handle)
            cfg = {
                "Scan": {"name": "tpl"},
                "Sampling": fragment.get("Sampling") or fragment,
                "Calculators": {},
                "Operas": {},
                "EnvReqs": {},
                "LibDeps": {},
            }
            report = validate_task_config(cfg)
            self.assertTrue(
                report.ok,
                msg=f"{name} failed: {[i.format_line() for i in report.errors()]}",
            )


if __name__ == "__main__":
    unittest.main()
