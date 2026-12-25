#!/usr/bin/env python3
"""Acceptance tests for Jarvis man (DESIGN_YAML_MAN_2.0, D24)."""

from __future__ import annotations

import io
import json
import re
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest import mock

from jarvishep2.Sampling.dynesty_sampler import NESTED_CONSTRUCTOR_USER_KEYS
from jarvishep2.client import main
from jarvishep2.contracts.nested import BOUNDS_TOP_ALLOWED
from jarvishep2.contracts.variables import PARAMS_REQUIRED
from jarvishep2.core import Jarvis2Core
from jarvishep2.man import normalize_yaml_path, resolve_man_request
from jarvishep2.man_codes import known_diagnostic_codes, man_command_for, man_target_for_code
from jarvishep2.task_schema import schema_by_id, schema_manifest
from jarvishep2.task_validation import issue, validate_task_config
from jarvishep2.runtime_config import SUPPORTED_ENVREQS_V2_KEYS


class ManPathTests(unittest.TestCase):
    def test_normalize_path_prefixes(self) -> None:
        self.assertEqual(normalize_yaml_path("Sampling.Bounds"), "$.Sampling.Bounds")
        self.assertEqual(normalize_yaml_path("$.Sampling.Bounds"), "$.Sampling.Bounds")
        self.assertEqual(
            normalize_yaml_path("$.Calculators.Modules.execution.input"),
            "$.Calculators.Modules.execution.input",
        )
        with self.assertRaises(ValueError):
            normalize_yaml_path("$.Calculators.Modules[0].execution.input[0]")

    def test_list_pages_expose_their_item_schema(self) -> None:
        sampling_page = resolve_man_request(["yaml.Sampling"])
        log_likelihood_row = next(
            row for row in sampling_page["keys"] if row["name"] == "LogLikelihood"
        )
        self.assertTrue(log_likelihood_row["nav"])
        self.assertEqual(
            log_likelihood_row["man"],
            "Jarvis man yaml.Sampling.LogLikelihood",
        )
        cases = (
            ("yaml.Sampling.LogLikelihood", "$.Sampling.LogLikelihood", ["name", "expression"]),
            ("yaml.EnvReqs.OS", "$.EnvReqs.OS", ["name", "version"]),
        )
        for topic, path, fields in cases:
            with self.subTest(topic):
                page = resolve_man_request([topic])
                self.assertEqual(page["path"], path)
                self.assertEqual(page["keys"], [])
                self.assertEqual([row["name"] for row in page["list_rows"]], fields)
                self.assertEqual(page["item_schema"]["required"], fields)
                self.assertFalse(page["item_schema"]["additionalProperties"])

    def test_envreqs_pages_are_closed(self) -> None:
        for topic in ("yaml.EnvReqs", "yaml.EnvReqs.V2", "yaml.EnvReqs.V2.check_modules"):
            with self.subTest(topic):
                self.assertEqual(resolve_man_request([topic])["zone"], "closed")
        page = resolve_man_request(["yaml.EnvReqs"])
        self.assertIn("OS", {key["name"] for key in page["keys"]})
        self.assertIn("preflight", page["summary"])


class ManCliTests(unittest.TestCase):
    def test_rendered_pages_show_their_panels(self) -> None:
        cases = (
            (
                ["man", "-h"],
                [
                    "╭",
                    "Jarvis man",
                    "Options",
                    "Examples · one dotted path",
                    "Coding agents",
                    "--json",
                ],
                ["positional arguments:"],
            ),
            # Page panels wrap long text.
            (
                ["man", "calculator.execution"],
                [
                    "Keys · $.Calculators.Modules.execution",
                    "Use --type TYPE --direction",
                    "input|output",
                    "file-type",
                ],
                [],
            ),
            (["man"], ["• Purpose:", "• Topic syntax:"], []),
            # Non-YAML catalogs use list tables.
            (["man", "tokens"], ["Tokens · $"], ["Keys · $"]),
            (["man", "calculator"], ["Topics · $.Calculators"], ["Keys · $"]),
            (["man", "example"], ["Examples · $"], ["Keys · $"]),
        )
        for argv, present, absent in cases:
            with self.subTest(argv=argv):
                out = io.StringIO()
                with redirect_stdout(out):
                    code = main(argv)
                self.assertEqual(code, 0)
                rendered = out.getvalue()
                for fragment in present:
                    self.assertIn(fragment, rendered)
                for fragment in absent:
                    self.assertNotIn(fragment, rendered)
                if argv == ["man"]:
                    self.assertGreaterEqual(rendered.count("•"), 8)

    def test_portal_io_actions_are_direction_and_format_specific(self) -> None:
        json_input = resolve_man_request(
            ["calculator.execution.input"], io_type="JSON"
        )
        self.assertTrue(any("Dump:" in line for line in json_input["action_help"]))
        self.assertIn("actions:", json_input["examples"][0])
        variable_schema = json_input["item_schema"]["properties"]["actions"]["items"]["properties"]["variables"]["items"]
        self.assertEqual(len(variable_schema["oneOf"]), 4)
        self.assertIn(
            "entry",
            next(key for key in json_input["keys"] if key["name"] == "actions")["description"],
        )

        json_output = resolve_man_request(
            ["calculator.execution.output"], io_type="JSON"
        )
        self.assertEqual(json_output["action_help"], [])
        output_variable_schema = json_output["item_schema"]["properties"]["variables"]["items"]
        self.assertEqual(len(output_variable_schema["oneOf"]), 2)
        self.assertIn(
            "dotted JSON path",
            next(key for key in json_output["keys"] if key["name"] == "variables")["description"],
        )
        for fmt in ("JSON", "CSV", "DAT", "TSV", "Wolfram", "SLHA", "xSLHA"):
            output_page = resolve_man_request(
                ["calculator.execution.output"], io_type=fmt
            )
            self.assertEqual(len(output_page["examples"]), 1)
            self.assertEqual(output_page["action_rows"], [])
            self.assertTrue(
                all("- {name:" in example for example in output_page["examples"]),
                msg=f"{fmt} output examples should use inline dict variables",
            )

        csv_input = resolve_man_request(
            ["calculator.execution.input"], io_type="CSV"
        )
        csv_key_types = {(key["name"], key["type"]) for key in csv_input["keys"]}
        self.assertIn(("actions", "list"), csv_key_types)
        self.assertIn("column", " ".join(csv_input["action_help"]))

        text_input = resolve_man_request(
            ["calculator.execution.input"], io_type="Text"
        )
        self.assertEqual(len(text_input["action_help"]), 2)
        self.assertIn("Replace", text_input["action_help"][0])
        self.assertIn("File", text_input["action_help"][1])

        slha_input = resolve_man_request(
            ["calculator.execution.input"], io_type="SLHA"
        )
        self.assertIn("SLHA:", " ".join(slha_input["action_help"]))
        self.assertNotIn("operations", {key["name"] for key in slha_input["keys"]})
        self.assertGreaterEqual(len(slha_input["examples"]), 2)
        self.assertIn("{name: M1", slha_input["examples"][0])
        self.assertIn("{name: mix", slha_input["examples"][0])
        self.assertIn("type: File", slha_input["examples"][1])

        text_input = resolve_man_request(
            ["calculator.execution.input"], io_type="Text"
        )
        self.assertNotIn("content", {key["name"] for key in text_input["keys"]})

        with self.assertRaises(KeyError):
            resolve_man_request(["calculator.execution.output"], io_type="Text")
        with self.assertRaises(KeyError):
            resolve_man_request(["calculator.execution.input"], io_type="xSLHA")

    def test_portal_action_table_is_rendered_after_keys(self) -> None:
        out = io.StringIO()
        with redirect_stdout(out):
            code = main(["man", "calculator.execution.input", "--type", "JSON"])
        self.assertEqual(code, 0)
        rendered = out.getvalue()
        self.assertIn("Keys · $.Calculators.Modules.execution.input", rendered)
        self.assertIn("Actions · $.Calculators.Modules.execution.input", rendered)
        self.assertIn("Dump", rendered)
        self.assertIn("variables list", rendered)
        self.assertLess(
            rendered.index("Keys · $.Calculators.Modules.execution.input"),
            rendered.index("Actions · $.Calculators.Modules.execution.input"),
        )

        out = io.StringIO()
        with redirect_stdout(out):
            code = main(["man", "calculator.execution.output", "--type", "JSON"])
        self.assertEqual(code, 0)
        rendered = out.getvalue()
        self.assertNotIn("Actions · $.Calculators.Modules.execution.output", rendered)
        self.assertNotIn("No input actions on output", rendered)

    def test_execution_direction_lists_file_types_and_type_commands(self) -> None:
        page = resolve_man_request(["calculator.execution.input"])
        file_types = [row["type"] for row in page["type_rows"]]
        self.assertEqual(
            file_types,
            ["CSV", "DAT", "JSON", "SLHA", "TSV", "Text", "Wolfram"],
        )
        self.assertIn(
            "Jarvis man calculator.execution.input --type JSON",
            {row["command"] for row in page["type_rows"]},
        )
        self.assertIn("• Purpose:", page["summary"])
        self.assertIn("• File types:", page["summary"])
        self.assertIn("• Details:", page["summary"])
        self.assertIn("--type TYPE", page["summary"])

        out = io.StringIO()
        with redirect_stdout(out):
            code = main(["man", "calculator.execution.input"])
        self.assertEqual(code, 0)
        rendered = out.getvalue()
        self.assertIn("File types · $.Calculators.Modules.execution.input · input", rendered)
        self.assertIn("Type", rendered)
        self.assertIn("Description", rendered)
        self.assertNotIn("Open with --type", rendered)
        self.assertIn("calculator.execution.input --type TYPE", rendered)

    def test_center_page_lists_domains(self) -> None:
        out = io.StringIO()
        with redirect_stdout(out):
            code = main(["man", "--json"])
        self.assertEqual(code, 0)
        payload = json.loads(out.getvalue())
        names = {k["name"] for k in payload["list_rows"]}
        self.assertTrue(
            {"yaml", "sampler", "calculator", "operas", "tokens", "example"} <= names
        )

    def test_optional_prefixes_resolve_to_the_same_page(self) -> None:
        cases = (
            ("yaml.Sampling.Bounds", "$.Sampling.Bounds", "summary"),
            ("calculator.execution", "yaml.calculator.execution", "keys"),
        )
        for first, second, field in cases:
            with self.subTest(first):
                a = resolve_man_request([first])
                b = resolve_man_request([second])
                self.assertEqual(a["path"], b["path"])
                self.assertEqual(a[field], b[field])

    def test_yaml_root_blocks_are_required(self) -> None:
        page = resolve_man_request(["yaml"])
        required = {key["name"] for key in page["keys"] if key["required"]}
        self.assertEqual(
            required,
            {"Scan", "Sampling", "EnvReqs"},
        )
        conditional = {
            key["name"]: key["requirement"]
            for key in page["keys"]
            if key.get("requirement")
        }
        self.assertEqual(
            conditional,
            {
                "Calculators": "one of Calculators / Operas",
                "Operas": "one of Calculators / Operas",
            },
        )
        self.assertFalse(
            next(key for key in page["keys"] if key["name"] == "LibDeps")["required"]
        )
        sampling = resolve_man_request(["yaml.Sampling"])
        self.assertTrue(next(key for key in sampling["keys"] if key["name"] == "Method")["required"])

    def test_generic_yaml_path_summary_keeps_jsonpath_dot(self) -> None:
        page = resolve_man_request(["yaml.Scan"])
        self.assertEqual(page["path"], "$.Scan")
        self.assertEqual(page["summary"], "YAML path $.Scan")
        self.assertNotIn(".$Scan", page["summary"])
        name = next(key for key in page["keys"] if key["name"] == "name")
        self.assertTrue(name["required"])
        self.assertEqual({key["name"] for key in page["keys"]}, {"name"})

    def test_bad_topics_exit_2_with_a_hint(self) -> None:
        with self.assertRaises(KeyError) as ctx:
            resolve_man_request(["calculator", "execution", "input"], io_type="JSON")
        self.assertIn("calculator.execution.input", str(ctx.exception))
        cases = (
            (["man", "calculator", "execution"], ["calculator.execution", "dotted path"]),
            (["man", "yaml.Samplng"], ["did you mean"]),
            (["man", "yaml.Calculators.Modules[].execution"], ["brackets are no longer supported"]),
        )
        for argv, fragments in cases:
            with self.subTest(argv=argv):
                err = io.StringIO()
                with mock.patch("sys.stderr", err):
                    code = main(argv)
                self.assertEqual(code, 2)
                for fragment in fragments:
                    self.assertIn(fragment, err.getvalue().lower())

    def test_sampler_bridson_has_keys_and_descriptions(self) -> None:
        page = resolve_man_request(["sampler.Bridson"])
        self.assertEqual(page["status"], "stable")
        names = {k["name"] for k in page["keys"]}
        self.assertIn("radius", names)
        radius = next(k for k in page["keys"] if k["name"] == "radius")
        self.assertTrue(radius["description"])
        self.assertTrue(radius["description"].isascii())
        self.assertEqual(radius["type"], "number >0")

    def test_sampler_index_defaults_to_stable_and_full_includes_all(self) -> None:
        stable = resolve_man_request(["sampler"])
        stable_names = {row["method"] for row in stable["methods"]}
        self.assertIn("Bridson", stable_names)
        self.assertIn("AMMCMC", stable_names)
        self.assertIn("EnsembleMCMC", stable_names)
        self.assertNotIn("AM", stable_names)
        self.assertNotIn("Ensemble", stable_names)
        self.assertIn("DRAM", stable_names)
        self.assertTrue(all("status" not in row for row in stable["methods"]))
        self.assertTrue(all("resume" not in row for row in stable["methods"]))
        stable_types = {row["method"]: row["type"] for row in stable["methods"]}
        self.assertEqual(stable_types["CSV"], "simple")
        self.assertEqual(stable_types["Grid"], "simple")
        self.assertEqual(stable_types["AdaptiveBridson"], "adaptive")
        self.assertEqual(stable_types["Dynesty"], "nested")
        self.assertEqual(stable_types["MultiNest"], "nested")
        stable_order = [(row["type"], row["method"]) for row in stable["methods"]]
        self.assertEqual(stable_order, sorted(stable_order, key=lambda item: (item[0].casefold(), item[1].casefold())))
        self.assertIn("Jarvis man sampler --full", stable["see_also"])
        for row in stable["methods"]:
            summary = str(row.get("summary") or "")
            self.assertTrue(summary, msg=row["method"])
            self.assertNotIn("\n", summary, msg=row["method"])
            self.assertLessEqual(len(summary), 50, msg=row["method"])
            self.assertNotIn("hep:", summary, msg=row["method"])
            self.assertNotIn("mcmc-runtime", summary, msg=row["method"])
        self.assertEqual(
            next(row for row in stable["methods"] if row["method"] == "EnsembleMCMC")[
                "summary"
            ],
            "Stretch-move ensemble MCMC.",
        )
        self.assertIn("Open a method with Jarvis man sampler.<Method>.", stable["summary"])

        full = resolve_man_request(["sampler"], full=True)
        full_names = {row["method"] for row in full["methods"]}
        self.assertIn("AMMCMC", full_names)
        self.assertNotIn("AM", full_names)
        self.assertNotIn("Ensemble", full_names)
        self.assertGreaterEqual(len(full_names), len(stable_names))
        self.assertTrue(all("status" in row for row in full["methods"]))
        self.assertTrue(all("resume" not in row for row in full["methods"]))
        full_types = {row["method"]: row["type"] for row in full["methods"]}
        self.assertEqual(full_types["AMMCMC"], "MCMC")
        self.assertEqual(full_types["PTMCMC"], "MCMC")
        full_order = [(row["type"], row["method"]) for row in full["methods"]]
        self.assertEqual(full_order, sorted(full_order, key=lambda item: (item[0].casefold(), item[1].casefold())))
        self.assertNotIn("Jarvis man sampler --full", full["see_also"])

        csv = resolve_man_request(["sampler.CSV"])
        columns = next(row for row in csv["keys"] if row["name"] == "variables")
        self.assertIn("sample_index", columns["description"])
        mcmc_page = resolve_man_request(["sampler.MCMC"])
        self.assertEqual(mcmc_page["capabilities"]["type"], "MCMC")
        self.assertNotIn("stateless", mcmc_page["capabilities"])

        toy_page = resolve_man_request(["sampler.ToyMCMC"])
        toy_keys = {key["name"]: key for key in toy_page["keys"]}
        self.assertEqual(toy_keys["num_chains"]["type"], "integer")
        self.assertEqual(toy_keys["num_chains"]["minimum"], 1)
        self.assertEqual(toy_keys["seed"]["minimum"], 0)
        self.assertEqual(
            toy_page["capabilities"]["pipeline"],
            "async_independent",
        )
        self.assertEqual(
            toy_page["capabilities"]["feedback_queue"],
            "hep:feedback:chain:{chain_id}",
        )
        self.assertIn("Jarvis man sampler.mcmc-runtime", toy_page["see_also"])
        self.assertIn("JV2-MTH-050", toy_page["diagnostics"])

        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(main(["man", "sampler", "--json"]), 0)
        listed = {row["method"] for row in json.loads(out.getvalue())["methods"]}
        self.assertIn("AMMCMC", listed)
        self.assertNotIn("AM", listed)
        self.assertNotIn("Ensemble", listed)

        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(main(["man", "sampler"]), 0)
        self.assertNotIn("Status", out.getvalue())
        self.assertNotIn("Resume", out.getvalue())

        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(main(["man", "sampler", "--full", "--json"]), 0)
        full_json_methods = json.loads(out.getvalue())["methods"]
        self.assertIn("AMMCMC", {row["method"] for row in full_json_methods})
        self.assertNotIn("AM", {row["method"] for row in full_json_methods})
        self.assertNotIn("Ensemble", {row["method"] for row in full_json_methods})
        self.assertEqual(
            next(row for row in full_json_methods if row["method"] == "MCMC")["status"],
            "stable",
        )

        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(main(["man", "sampler", "--full"]), 0)
        self.assertIn("Status", out.getvalue())
        self.assertNotIn("Resume", out.getvalue())

    def test_mcmc_family_stable_pages_list_bounds_keys(self) -> None:
        page = resolve_man_request(["sampler.AMMCMC"])
        self.assertEqual(page["status"], "stable")
        keys = {key["name"] for key in page["keys"]}
        self.assertTrue(
            {"num_chains", "num_iters", "proposal_scale", "adapt_enabled", "seed"}
            <= keys
        )
        self.assertEqual(page["capabilities"]["pipeline"], "async_independent")
        self.assertIn("Jarvis man sampler.mcmc-runtime", page["see_also"])
        self.assertIn("JV2-MTH-090", page["diagnostics"])

        ensemble = resolve_man_request(["sampler.EnsembleMCMC"])
        self.assertEqual(ensemble["status"], "stable")
        ensemble_keys = {key["name"] for key in ensemble["keys"]}
        self.assertTrue(
            {"num_chains", "num_iters", "proposal_scale", "stretch_a", "seed"}
            <= ensemble_keys
        )
        self.assertEqual(ensemble["capabilities"]["pipeline"], "barrier_coupled")
        self.assertIn("JV2-MTH-110", ensemble["diagnostics"])

        dram = resolve_man_request(["sampler.DRAM"])
        self.assertIn("dr_steps", {key["name"] for key in dram["keys"]})
        self.assertIn("JV2-MTH-100", dram["diagnostics"])

        demcmc = resolve_man_request(["sampler.DEMCMC"])
        self.assertTrue(
            {"de_gamma", "de_noise", "de_crossover"}
            <= {key["name"] for key in demcmc["keys"]}
        )

        ptensemble = resolve_man_request(["sampler.PTEnsemble"])
        self.assertEqual(ptensemble["status"], "stable")
        pt_keys = {key["name"] for key in ptensemble["keys"]}
        self.assertTrue(
            {"temperature_ladder", "exchange_interval", "stretch_a"} <= pt_keys
        )
        self.assertIn("JV2-MTH-072", ptensemble["diagnostics"])

    def test_ptmcmc_man_page_is_stable_barrier_coupled(self) -> None:
        page = resolve_man_request(["sampler.PTMCMC"])
        self.assertEqual(page["status"], "stable")
        self.assertEqual(page["capabilities"]["pipeline"], "barrier_coupled")
        self.assertEqual(page["capabilities"]["feedback_queue"], "hep:feedback")
        keys = {key["name"] for key in page["keys"]}
        self.assertTrue(
            {
                "num_chains",
                "num_iters",
                "proposal_scale",
                "temperature_ladder",
                "exchange_interval",
                "seed",
            }
            <= keys
        )
        self.assertIn("JV2-MTH-060", page["diagnostics"])
        self.assertIn("Jarvis man sampler.mcmc-runtime", page["see_also"])

        stable = resolve_man_request(["sampler"])
        stable_names = {row["method"] for row in stable["methods"]}
        self.assertIn("PTMCMC", stable_names)
        self.assertNotIn("PT", stable_names)

    def test_mcmc_runtime_design_page(self) -> None:
        for topic in ("sampler.mcmc-runtime", "sampler.mcmc_family"):
            page = resolve_man_request([topic])
            self.assertEqual(page["status"], "stable")
            self.assertEqual(page["context"].get("topic"), "mcmc-runtime")
            self.assertEqual(
                page["capabilities"]["pipeline"],
                "async_independent",
            )
            self.assertIn("hep:task_queue", page["summary"])
            self.assertIn("hep:feedback:chain:{chain_id}", page["summary"])
            self.assertTrue(page.get("chain"))
            self.assertIn("Jarvis man sampler.ToyMCMC", page["see_also"])

        ensemble = resolve_man_request(["sampler.EnsembleMCMC"])
        self.assertEqual(ensemble["capabilities"]["pipeline"], "barrier_coupled")
        self.assertEqual(ensemble["capabilities"]["feedback_queue"], "hep:feedback")

        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(main(["man", "sampler.mcmc-runtime"]), 0)
        text = out.getvalue()
        self.assertIn("async_independent", text)
        self.assertIn("hep:feedback:chain", text)

    def test_sampler_example_links_only_point_to_complete_cards(self) -> None:
        for method in schema_manifest()["sampling_methods"]:
            page = resolve_man_request([f"sampler.{method}"])
            links = [
                str(item)
                for item in page.get("see_also") or []
                if str(item).startswith("Jarvis man example.")
            ]
            for link in links:
                topic = link.removeprefix("Jarvis man ")
                linked = resolve_man_request([topic])
                self.assertEqual(linked.get("status"), "stable", msg=link)
                self.assertTrue(linked.get("body"), msg=link)
                self.assertEqual(linked["artifact"]["kind"], "complete_task_card", msg=link)

        for method in ("Grid", "MCMC"):
            page = resolve_man_request([f"sampler.{method}"])
            self.assertIn(f"Jarvis man example.{method.lower()}", page["see_also"])

    def test_random_sampler_exposes_complete_example_refs(self) -> None:
        page = resolve_man_request(["sampler.Random"])
        refs = page.get("example_refs") or []
        self.assertEqual(
            {ref["topic"] for ref in refs},
            {
                "example.random",
                "example.random-operas",
                "example.random-calculator",
            },
        )
        self.assertTrue(all(ref["kind"] == "complete_task_card" for ref in refs))

    def test_all_methods_have_page(self) -> None:
        methods = schema_manifest()["sampling_methods"]
        for name in methods:
            page = resolve_man_request([f"sampler.{name}"])
            if page["status"] == "unstable":
                self.assertIn("not finalised", page["summary"].lower().replace("finalized", "finalised"))
            else:
                self.assertTrue(page["keys"] or page["examples"] or page["summary"])

    def test_dynesty_bounds_cover_constructor_keys(self) -> None:
        page = resolve_man_request(["sampler.Dynesty"])
        self.assertEqual(page["status"], "stable")
        names = {k["name"] for k in page["keys"]}
        self.assertTrue(NESTED_CONSTRUCTOR_USER_KEYS <= names)
        # Schema allow-list matches contracts surface (top-level).
        nested = schema_by_id(
            "https://jarvis-hep.org/schema/v2/core/common.json"
        )["$defs"]["nestedBounds"]["properties"]
        self.assertEqual(set(nested), set(BOUNDS_TOP_ALLOWED))

    def test_variables_distribution_params(self) -> None:
        page = resolve_man_request(["yaml.Sampling.Variables"])
        self.assertEqual(page["keys"], [])
        self.assertEqual(page["list_title"], "Distributions")
        text = " ".join(k["description"] for k in page["list_rows"])
        for dtype, req in PARAMS_REQUIRED.items():
            for key in req:
                self.assertIn(key, text, msg=f"{dtype} missing {key}")
        item_schema = page["item_schema"]
        self.assertEqual(item_schema["required"], ["name", "distribution"])
        self.assertEqual(
            set(item_schema["properties"]["distribution"]["properties"]["type"]["enum"]),
            set(PARAMS_REQUIRED),
        )
        for row in page["list_rows"]:
            for method, key in (("Grid", "num"), ("Bridson", "length")):
                self.assertIn(key, row["examples_by_method"][method])
                self.assertIn(key, row["required_by_method"][method])
        variants = {variant["type"]: variant for variant in item_schema["distribution_variants"]}
        self.assertEqual(set(variants), set(PARAMS_REQUIRED))
        for dtype, req in PARAMS_REQUIRED.items():
            params = variants[dtype]["parameters"]
            self.assertEqual(set(params["required"]), set(req), msg=dtype)
            self.assertTrue(set(req) <= set(params["allowed"]), msg=dtype)
            self.assertTrue(params["example"], msg=dtype)
        self.assertEqual(
            item_schema["method_parameter_overrides"]["Bridson"]["required_parameters"],
            ["length"],
        )
        self.assertEqual(
            item_schema["method_parameter_overrides"]["Grid"]["required_parameters"],
            ["num"],
        )

    def test_calculator_execution_type_json_self_contained(self) -> None:
        # Default --type without --direction shows both vocabularies.
        both = resolve_man_request(["calculator.execution"], io_type="JSON")
        both_names = {k["name"] for k in both["keys"]}
        self.assertTrue(
            any(n.startswith("input.") for n in both_names)
            or {"name", "path", "type"} <= both_names
        )
        inp = resolve_man_request(["calculator.execution.input"], io_type="JSON")
        out = resolve_man_request(["calculator.execution.output"], io_type="JSON")
        self.assertEqual((inp.get("context") or {}).get("direction"), "input")
        self.assertEqual((out.get("context") or {}).get("direction"), "output")
        self.assertTrue({"name", "path", "type"} <= {k["name"] for k in inp["keys"]})
        self.assertTrue({"name", "path", "type"} <= {k["name"] for k in out["keys"]})
        # Output vocabulary uses variables/entry, not Load actions.
        out_names = {k["name"] for k in out["keys"]}
        self.assertIn("variables", out_names)
        self.assertTrue(inp["examples"] or out["examples"] or both["examples"])
        blob = json.dumps(inp).lower()
        # A9: field table present; portal CLI is supplementary further_reading only.
        self.assertNotIn("run `jarvis portal man`", blob)
        self.assertTrue(all(str(k.get("description") or "").isascii() for k in inp["keys"]))

    def test_runtime_format_without_schema_is_honest(self) -> None:
        with mock.patch(
            "jarvishep2.io_portal.available_io_formats",
            return_value=["JSON", "FakeFmt"],
        ):
            page = resolve_man_request(
                ["calculator.execution"],
                io_type="FakeFmt",
                direction="input",
            )
        self.assertIn("FakeFmt", page.get("runtime_types") or [])
        self.assertIn("no bundled field schema", page["summary"].lower())
        self.assertTrue(page.get("further_reading"))

    def test_tokens_and_operas_pages(self) -> None:
        tokens = resolve_man_request(["tokens"])
        self.assertEqual(tokens["keys"], [])
        self.assertEqual(tokens["list_title"], "Tokens")
        self.assertGreaterEqual(len(tokens["list_rows"]), 5)
        operas = resolve_man_request(["operas"])
        names = {k["name"] for k in operas["keys"]}
        self.assertIn("operator", names)
        self.assertIn("name", names)
        # Executable mapping-returning example (not math.add scalar).
        example = "\n".join(operas["examples"])
        self.assertIn("helper.eggbox2d", example)
        self.assertIn("entry: z", example)
        self.assertNotIn("math.add", example)
        self.assertTrue(all(str(k.get("description") or "").strip() for k in operas["keys"]))
        operator_example = operas["operator_example"]
        self.assertEqual(operator_example["call_mode"], "call")
        self.assertIn("signature", operator_example)
        self.assertIn("yaml", operator_example)
        self.assertEqual(operator_example["output"], [{"name": "z", "entry": "z"}])

    def test_calculator_yaml_paths_resolve(self) -> None:
        modules = resolve_man_request(["yaml.Calculators.Modules"])
        self.assertTrue(modules["keys"], msg=modules)
        names = {k["name"] for k in modules["keys"]}
        self.assertIn("name", names)
        self.assertIn("execution", names)
        execution = resolve_man_request(["yaml.Calculators.Modules.execution"])
        self.assertEqual(execution["path"], "$.Calculators.Modules.execution")
        self.assertTrue(execution["keys"])
        # Example must be valid YAML tokens (quoted &J/...) and output variables/entry.
        ex = "\n".join(execution["examples"])
        self.assertIn('path: "&J/', ex)
        self.assertIn("variables:", ex)
        self.assertNotIn("type: Load", ex)
        input_page = resolve_man_request(["yaml.Calculators.Modules.execution.input"])
        self.assertEqual(input_page["path"], "$.Calculators.Modules.execution.input")
        self.assertEqual(input_page["keys"][0]["name"], "type")

    def test_yaml_calculator_paths_preserve_portal_type_details(self) -> None:
        for direction in ("input", "output"):
            with self.subTest(direction=direction):
                direct = resolve_man_request(
                    [f"calculator.execution.{direction}"], io_type="JSON"
                )
                yaml_path = resolve_man_request(
                    [f"yaml.Calculators.Modules.execution.{direction}"],
                    io_type="JSON",
                )
                self.assertEqual(yaml_path["path"], direct["path"])
                self.assertEqual(yaml_path["context"], direct["context"])
                self.assertEqual(yaml_path["keys"], direct["keys"])
                self.assertEqual(
                    yaml_path.get("action_rows"), direct.get("action_rows")
                )

    def test_calculator_module_fields_have_descriptions(self) -> None:
        page = resolve_man_request(["calculator.module"])
        self.assertTrue(page["keys"])
        empty = [k["name"] for k in page["keys"] if not str(k.get("description") or "").strip()]
        self.assertEqual(empty, [])

    def test_keys_nav_marks_expandable_rows(self) -> None:
        """▸ rows carry nav+man; leaf fields like path do not."""
        page = resolve_man_request(["calculator.module"])
        by_name = {k["name"]: k for k in page["keys"]}
        self.assertTrue(by_name["execution"].get("nav"))
        self.assertEqual(
            by_name["execution"].get("man"),
            "Jarvis man calculator.execution",
        )
        # Prefer dotted path (not space-separated).
        self.assertNotIn("calculator execution", by_name["execution"].get("man") or "")
        self.assertTrue(by_name["modes"].get("nav"))
        self.assertFalse(by_name["path"].get("nav"))
        self.assertNotIn("man", by_name["path"])

        center = resolve_man_request([])
        self.assertIn("nav_legend", center)
        self.assertEqual(center["keys"], [])
        self.assertTrue(all(k.get("nav") for k in center["list_rows"]))
        self.assertTrue(all(k.get("man") for k in center["list_rows"]))

    def test_leaf_topics_explain_that_the_parent_page_is_required(self) -> None:
        for topic in ("calculator.module.path", "yaml.Calculators.Modules.path"):
            with self.assertRaises(KeyError) as raised:
                resolve_man_request([topic])
            self.assertIn("leaf field", str(raised.exception))
            self.assertIn("calculator.module", str(raised.exception))

        err = io.StringIO()
        with mock.patch("sys.stderr", err):
            code = main(["man", "calculator.module.path"])
        self.assertEqual(code, 2)
        self.assertIn("Man topic is a leaf field", err.getvalue())
        self.assertNotIn("Unknown man topic: '", err.getvalue())

    def test_example_catalog_and_calculator_card_validate(self) -> None:
        page = resolve_man_request(["example"])
        names = {k["name"] for k in page["list_rows"]}
        self.assertIn("calculator", names)
        self.assertIn("bridson", names)
        self.assertTrue(
            {
                "random",
                "random-operas",
                "random-calculator",
            } <= names
        )
        calc = resolve_man_request(["example.calculator"])
        self.assertIn("Calculators:", calc["examples"][0])
        random = resolve_man_request(["example.random"])
        self.assertIn("Scan:", random["examples"][0])
        self.assertIn("Operas:", random["examples"][0])
        self.assertEqual(random["artifact"]["kind"], "complete_task_card")
        root = Path(__file__).resolve().parents[1] / "jarvishep2" / "project_template"
        for key, rel in {
            "random": "bin/quickstart_random.yaml",
            "random-operas": "bin/quickstart_random_operas.yaml",
            "random-calculator": "bin/quickstart_random_calculator.yaml",
            "bridson": "bin/quickstart_bridson_operas.yaml",
            "csv": "bin/quickstart_csv_operas.yaml",
            "calculator": "bin/quickstart_calculator.yaml",
            "dynesty": "bin/sampling/Sampling_Dynesty_Simple.yaml",
        }.items():
            path = root / rel
            self.assertTrue(path.is_file(), msg=rel)
            if key == "dynesty":
                # Sampling files are fragments copied into a full task card.
                continue
            core = Jarvis2Core()
            check = key in {"calculator", "random-calculator"}
            core.load_task_yaml(str(path), validate=True, check_modules=check if check else None)

    def test_code_lookup_and_index_coverage(self) -> None:
        page = resolve_man_request([], code="JV2-MTH-012")
        self.assertEqual(page["context"].get("method"), "Bridson")
        page2 = resolve_man_request([], code="JV2-OPR-002")
        self.assertEqual(page2["path"], "$.Operas.Modules")
        env_page = resolve_man_request([], code="JV2-ENV-019")
        self.assertEqual(env_page["path"], "$.EnvReqs.V2.worker")
        self.assertEqual(env_page["diagnostics"][0], "JV2-ENV-019")
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(main(["man", "--code", "JV2-ENV-019", "--json"]), 0)
        payload = json.loads(out.getvalue())
        self.assertEqual(payload["diagnostics"], [])
        self.assertEqual(payload["related_diagnostics"][0], "JV2-ENV-019")
        for code, topic in (
            ("JV2-ENV-054", "$.EnvReqs.V2"),
            ("JV2-ENV-033", "$.EnvReqs.V2.factory.watchdog"),
            ("JV2-ENV-042", "$.EnvReqs.V2.redis"),
            ("JV2-MAP-003", "$.Sampling.Mapper"),
        ):
            with self.subTest(code=code):
                self.assertEqual(resolve_man_request([], code=code)["path"], topic)
        for code in known_diagnostic_codes():
            self.assertIsNotNone(man_target_for_code(code), msg=code)
            cmd = man_command_for(code)
            self.assertTrue(cmd.startswith("Run: Jarvis man"), msg=f"{code} -> {cmd}")

    def test_unknown_diagnostic_code_is_explicit(self) -> None:
        with self.assertRaises(KeyError) as raised:
            resolve_man_request([], code="JV2-ENV-999")
        self.assertEqual(str(raised.exception.args[0]), "unknown diagnostic code: JV2-ENV-999")

        out = io.StringIO()
        with redirect_stdout(out):
            code = main(["man", "--code", "JV2-ENV-999", "--json"])
        self.assertEqual(code, 2)
        error_payload = json.loads(out.getvalue())
        self.assertFalse(error_payload["ok"])
        self.assertEqual(error_payload["diagnostics"][0]["code"], "JV2-MAN-001")
        self.assertIn("JV2-ENV-999", error_payload["summary"])

    def test_validate_hints_are_executable_man_commands(self) -> None:
        iss = issue("error", "JV2-VAR-001", "Sampling.Variables", "missing variables")
        self.assertIsNotNone(iss.hint)
        self.assertIn("Jarvis man", iss.hint or "")
        self.assertNotIn("docs/", iss.hint or "")
        hint = man_command_for("JV2-SCH-001", "$.Sampling.Variables[0].distribution.type")
        self.assertEqual(hint, "Run: Jarvis man yaml.Sampling.Variables")
        self.assertEqual(man_command_for("JV2-SCH-001", "$.unknown"), "Run: Jarvis man yaml")
        # Schema path also rewritten
        report = validate_task_config(
            {
                "Scan": {"name": "t"},
                "Sampling": {
                    "Method": "Bridson",
                    "Bounds": {"radius": 0.1, "max_attempt": 30, "totally_bogus": 1},
                    "Variables": [
                        {
                            "name": "x",
                            "distribution": {
                                "type": "Flat",
                                "parameters": {"min": 0.0, "max": 1.0, "length": 1.0},
                            },
                        }
                    ],
                },
            }
        )
        sch = [i for i in report.issues if i.code == "JV2-SCH-001"]
        self.assertTrue(sch)
        for item in sch:
            self.assertIn("Jarvis man", item.hint or "")
            self.assertNotIn("docs/", item.hint or "")

    def test_envreqs_pages_describe_project_defaults_and_overlays(self) -> None:
        top = resolve_man_request(["yaml.EnvReqs"])
        self.assertEqual(top["path"], "$.EnvReqs")
        self.assertIn("project create", top["summary"])
        self.assertIn("default_yaml", top)
        self.assertIn("EnvReqs:", top["default_yaml"])
        self.assertIn("V2:", top["default_yaml"])
        names = {key["name"] for key in top["keys"]}
        self.assertTrue({"Check_default_dependencies", "V2", "Python", "CERN_ROOT", "OS"} <= names)

        v2 = resolve_man_request(["yaml.EnvReqs.V2"])
        self.assertEqual(v2["path"], "$.EnvReqs.V2")
        self.assertIn("deep-merges", v2["summary"])
        v2_names = {key["name"] for key in v2["keys"]}
        self.assertEqual(v2_names, set(SUPPORTED_ENVREQS_V2_KEYS))
        self.assertEqual(next(key for key in v2["keys"] if key["name"] == "redis")["type"], "mapping")

        check = resolve_man_request(["yaml.EnvReqs.V2.check_modules"])
        self.assertEqual(check["path"], "$.EnvReqs.V2.check_modules")
        self.assertEqual(
            {key["name"] for key in check["keys"]},
            {"data", "n_samples", "timeout_sec"},
        )

        for topic in (
            "sample_directory",
            "archiver",
            "redis",
            "factory",
            "worker",
            "check_modules",
            "checkpoint",
        ):
            nested = resolve_man_request([f"yaml.EnvReqs.V2.{topic}"])
            self.assertTrue(nested["keys"], msg=topic)
            self.assertTrue(all(key.get("description") for key in nested["keys"]))
        checkpoint = resolve_man_request(["yaml.EnvReqs.V2.checkpoint"])
        self.assertIn("checkpoint.sqlite", checkpoint["summary"])
        self.assertIn("Jarvis agent results", checkpoint["summary"])
        self.assertEqual(
            {key["name"] for key in checkpoint["keys"]},
            {"enabled", "heartbeat"},
        )
        heartbeat = next(key for key in checkpoint["keys"] if key["name"] == "heartbeat")
        self.assertIn("sec", heartbeat["description"])
        self.assertEqual(
            checkpoint["diagnostics"],
            ["JV2-ENV-012", "JV2-ENV-013", "JV2-ENV-014"],
        )

    def test_man_uses_list_words_without_array_suffixes(self) -> None:
        nuisance = resolve_man_request(["yaml.Sampling.Nuisance"])
        fields = {row["name"]: row for row in nuisance["keys"]}
        self.assertTrue(all(row["description"] for row in fields.values()))
        self.assertEqual(fields["max_attempt"]["default"], 50)
        self.assertEqual(fields["target_mode"]["default"], "min")
        self.assertIs(fields["rerun_physics"]["default"], True)
        self.assertIn("NuisanceLogL", fields["log_likelihood"]["description"])
        pages = [
            resolve_man_request(["calculator.execution"]),
            resolve_man_request(["calculator.module"]),
            resolve_man_request(["operas"]),
            resolve_man_request(["yaml.EnvReqs.V2"]),
        ]
        for page in pages:
            prose = " ".join(
                [
                    str(page.get("path")),
                    str(page.get("summary")),
                    " ".join(str(item) for item in page.get("see_also") or []),
                    " ".join(str(item) for item in page.get("examples") or []),
                    str(page.get("default_yaml") or ""),
                    " ".join(
                        f"{key.get('name')} {key.get('description')}"
                        for key in page.get("keys") or []
                    ),
                ]
            )
            self.assertNotIn("[]", prose)
        execution = resolve_man_request(["calculator.execution"])
        self.assertEqual(
            {key["name"]: key["type"] for key in execution["keys"]}["input"],
            "list",
        )

    def test_json_contract_stable_keys(self) -> None:
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(main(["man", "sampler.Bridson", "--json"]), 0)
        payload = json.loads(out.getvalue())
        for key in (
            "path",
            "context",
            "zone",
            "status",
            "summary",
            "keys",
            "examples",
            "diagnostics",
            "related_diagnostics",
            "see_also",
            "further_reading",
        ):
            self.assertIn(key, payload)

    def test_man_output_is_ascii_prose(self) -> None:
        out = io.StringIO()
        with redirect_stdout(out):
            main(["man", "sampler.Bridson"])
        text = out.getvalue()
        # Allow box-drawing from Rich; prose letters must be ASCII.
        letters = re.findall(r"[^\x00-\x7F]", text)
        # Rich may emit unicode box chars; filter to letters only
        non_ascii_letters = [c for c in letters if c.isalpha()]
        self.assertEqual(non_ascii_letters, [])


if __name__ == "__main__":
    unittest.main()
