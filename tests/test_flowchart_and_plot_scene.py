#!/usr/bin/env python3
"""D11.5 flowchart export + plot scene emitters."""

from __future__ import annotations

import contextlib
import io
import json
import os
import tempfile
import unittest
from unittest import mock

import yaml

from jarvishep2.flowchart import (
    build_flowchart_scene_from_config,
    export_flowchart_semantics,
)
from jarvishep2.plot_scene import (
    emit_levelset_overlay_scene,
    emit_scan_scatter_scene_from_hdf5,
)
from jarvishep2.database import SimpleHDF5Writer


class FlowchartExportTests(unittest.TestCase):
    def test_csv_parameters_connect_only_selected_data_columns(self) -> None:
        config = {
            "Sampling": {
                "Method": "CSV",
                "Bounds": {
                    "path": "unopened.csv",
                    "uuid_column": "point_id",
                    "variables": ["m0", "POINT_ID", "m12"],
                },
            }
        }
        scene = build_flowchart_scene_from_config(config)
        connections = [
            (edge["source"]["port"], edge["target"]["node"])
            for edge in scene["edges"]
            if edge["source"]["node"] == "Parameters" and edge["role"] == "parameterflow"
        ]
        self.assertEqual(connections, [("m0", "var::m0"), ("m12", "var::m12")])

    def test_build_scene_from_config_has_layers_and_modules(self) -> None:
        config = {
            "project_name": "demo",
            "Scan": {"name": "demo-scan"},
            "Operas": {
                "Modules": [
                    {
                        "name": "TrivialEggbox",
                        "operator": "jarvishep2.testing.eggbox.eggbox2d_numpy",
                    }
                ]
            },
        }
        scene = build_flowchart_scene_from_config(config)
        self.assertEqual(scene["schema"], "jarvisplot.scene/v1")
        self.assertEqual(scene["scene_type"], "flowchart")
        self.assertTrue(any(n["id"] == "Parameters" for n in scene["nodes"]))
        self.assertTrue(any(n["id"] == "TrivialEggbox" for n in scene["nodes"]))
        # Likelihood is not drawn on the flowchart by default.
        self.assertFalse(any(n["id"] == "LogLikelihood" for n in scene["nodes"]))

    def test_export_writes_json(self) -> None:
        config = {
            "Scan": {"name": " cons"},
            "Operas": {"Modules": [{"name": "A", "operator": "x.y"}]},
        }
        scene = build_flowchart_scene_from_config(config, include_likelihood=False)
        with tempfile.TemporaryDirectory() as tmp:
            path = export_flowchart_semantics(scene, os.path.join(tmp, "flowchart.json"))
            self.assertTrue(os.path.isfile(path))
            payload = json.loads(open(path, encoding="utf-8").read())
            self.assertEqual(payload["scene_type"], "flowchart")

    def test_eggbox_calculator_io_ports_match_v1_shape(self) -> None:
        """D12.3: Calculator Dump free-symbols + JSON file ports (V1 Eggbox shape)."""
        config = {
            "Scan": {"name": "EggBox_Bridson_V2"},
            "Sampling": {
                "Method": "Bridson",
                "Variables": [
                    {"name": "x", "distribution": {"type": "Flat"}},
                    {"name": "y", "distribution": {"type": "Flat"}},
                ],
                "LogLikelihood": [
                    {"name": "LogL_Z", "expression": "LogGauss(z, 100, 10)"},
                ],
            },
            "Calculators": {
                "Modules": [
                    {
                        "name": "EggBox",
                        "required_modules": [],
                        "execution": {
                            "input": [
                                {
                                    "name": "inpjson",
                                    "path": "input.json",
                                    "type": "JSON",
                                    "actions": [
                                        {
                                            "type": "Dump",
                                            "variables": [
                                                {"name": "xx", "expression": "x * Pi"},
                                                {"name": "yy", "expression": "y * Pi"},
                                            ],
                                        }
                                    ],
                                }
                            ],
                            "output": [
                                {
                                    "name": "oupjson",
                                    "path": "output.json",
                                    "type": "JSON",
                                    "variables": [{"name": "z"}],
                                }
                            ],
                        },
                    }
                ]
            },
        }
        scene = build_flowchart_scene_from_config(config)
        ids = {node["id"]: node for node in scene["nodes"]}
        self.assertIn("Parameters", ids)
        self.assertIn("var::x", ids)
        self.assertIn("var::y", ids)
        self.assertIn("EggBox", ids)
        self.assertIn("file::EggBox::input::inpjson", ids)
        self.assertIn("file::EggBox::output::oupjson", ids)
        self.assertIn("var::z", ids)
        self.assertNotIn("LogLikelihood", ids)

        egg = ids["EggBox"]
        self.assertEqual(egg["kind"], "module")
        self.assertEqual(egg["role"], "calculator")
        self.assertEqual(egg["layer"], "layer_2")
        self.assertEqual(ids["Parameters"]["layer"], "layer_1")

        edge_pairs = {
            (
                e["source"]["node"],
                e["target"]["node"],
                e["role"],
            )
            for e in scene["edges"]
        }
        self.assertIn(("Parameters", "var::x", "parameterflow"), edge_pairs)
        self.assertIn(("var::x", "file::EggBox::input::inpjson", "fileflow"), edge_pairs)
        self.assertIn(("var::y", "file::EggBox::input::inpjson", "fileflow"), edge_pairs)
        self.assertIn(
            ("file::EggBox::input::inpjson", "EggBox", "fileflow"), edge_pairs
        )
        self.assertIn(
            ("file::EggBox::output::oupjson", "var::z", "fileflow"), edge_pairs
        )

    def test_multimode_calculators_are_logical_nodes_with_shared_runtime_metadata(self) -> None:
        """The diagram must use the same logical nodes as the execution plan."""
        config = {
            "Scan": {"name": "modes"},
            "Calculators": {
                "Modules": [
                    {
                        "name": "Prospino",
                        "path": "runtime/Prospino/@PackID",
                        "clone_shadow": True,
                        "modes": [
                            {
                                "name": "ng",
                                "execution": {
                                    "output": [
                                        {"name": "ng_result", "path": "ng.json", "type": "JSON", "variables": [{"name": "ng_x"}]}
                                    ]
                                },
                            },
                            {
                                "name": "ns",
                                "execution": {
                                    "output": [
                                        {"name": "ns_result", "path": "ns.json", "type": "JSON", "variables": [{"name": "ns_x"}]}
                                    ]
                                },
                            },
                        ],
                    }
                ]
            },
        }
        scene = build_flowchart_scene_from_config(config)
        nodes = {node["id"]: node for node in scene["nodes"]}
        self.assertNotIn("Prospino", nodes)
        self.assertIn("Prospino.ng", nodes)
        self.assertIn("Prospino.ns", nodes)
        self.assertEqual(nodes["Prospino.ng"]["layer"], nodes["Prospino.ns"]["layer"])
        self.assertEqual(
            nodes["Prospino.ng"]["label"],
            "Prospino.ng\n(shared PackID: Prospino; serialized)",
        )
        self.assertEqual(
            nodes["Prospino.ng"]["metadata"]["shared_runtime"],
            {
                "parent": "Prospino",
                "mode": "ng",
                "pool": "Prospino",
                "execution_constraint": "serialized_with_sibling_modes",
            },
        )
        self.assertIn("file::Prospino.ng::output::ng_result", nodes)
        self.assertIn("file::Prospino.ns::output::ns_result", nodes)
        self.assertEqual(
            scene["groups"],
            [
                {
                    "id": "shared_runtime::Prospino",
                    "kind": "shared_runtime",
                    "label": "Prospino · shared PackID pool · modes serialize",
                    "nodes": ["Prospino.ng", "Prospino.ns"],
                    "metadata": {
                        "parent": "Prospino",
                        "pool": "Prospino",
                        "execution_constraint": "serialized_with_sibling_modes",
                    },
                }
            ],
        )
        # Stock renderers may ignore optional group metadata; it must remain
        # safe and retain the individual mode data-flow nodes.
        from jarvisplot import render_flowchart

        with tempfile.TemporaryDirectory() as tmp:
            output = os.path.join(tmp, "multimode-flowchart.png")
            rendered = render_flowchart(scene, output_path=output)
            self.assertTrue(os.path.isfile(str(rendered)))
            self.assertGreater(os.path.getsize(str(rendered)), 1000)

    def test_operas_expression_sources_match_v1_eggbox_05(self) -> None:
        """Operas ports {name:x, expression:xx*Pi} must edge from var::xx, not invent var::x."""
        config = {
            "Scan": {"name": "Example_Bridson_Operas"},
            "Sampling": {
                "Method": "Bridson",
                "Variables": [
                    {"name": "xx", "distribution": {"type": "Log"}},
                    {"name": "yy", "distribution": {"type": "Flat"}},
                ],
            },
            "Operas": {
                "Modules": [
                    {
                        "name": "EggBox",
                        "operator": "helper.eggbox2d",
                        "call_mode": "call",
                        "required_modules": [],
                        "input": [
                            {"name": "x", "expression": "xx * Pi"},
                            {"name": "y", "expression": "yy * Pi"},
                        ],
                        "output": [{"name": "z", "entry": "z"}],
                    }
                ]
            },
        }
        scene = build_flowchart_scene_from_config(config)
        ids = {n["id"] for n in scene["nodes"]}
        self.assertEqual(
            ids,
            {
                "Parameters",
                "var::xx",
                "var::yy",
                "EggBox",
                "var::z",
            },
        )
        # Must not invent port-name observables.
        self.assertNotIn("var::x", ids)
        self.assertNotIn("var::y", ids)

        edge_pairs = {
            (e["source"]["node"], e["target"]["node"], e["role"]) for e in scene["edges"]
        }
        self.assertIn(("Parameters", "var::xx", "parameterflow"), edge_pairs)
        self.assertIn(("Parameters", "var::yy", "parameterflow"), edge_pairs)
        self.assertIn(("var::xx", "EggBox", "dataflow"), edge_pairs)
        self.assertIn(("var::yy", "EggBox", "dataflow"), edge_pairs)
        self.assertIn(("EggBox", "var::z", "dataflow"), edge_pairs)
        # Port ids stay x/y on the module.
        egg = next(n for n in scene["nodes"] if n["id"] == "EggBox")
        self.assertEqual([p["id"] for p in egg["in_ports"]], ["x", "y"])

    def test_jarvisplot_renders_exported_scene_without_v2_adapter(self) -> None:
        """Stock jarvisplot.render_flowchart must accept V2-exported scenes."""
        try:
            from jarvisplot import render_flowchart
        except ImportError:
            self.skipTest("JarvisPLOT not installed")

        config = {
            "Scan": {"name": "render-demo"},
            "Sampling": {
                "Variables": [{"name": "x"}, {"name": "y"}],
            },
            "Calculators": {
                "Modules": [
                    {
                        "name": "EggBox",
                        "execution": {
                            "input": [
                                {
                                    "name": "inpjson",
                                    "path": "in.json",
                                    "type": "JSON",
                                    "actions": [
                                        {
                                            "type": "Dump",
                                            "variables": [
                                                {"name": "xx", "expression": "x"},
                                            ],
                                        }
                                    ],
                                }
                            ],
                            "output": [
                                {
                                    "name": "oupjson",
                                    "path": "out.json",
                                    "type": "JSON",
                                    "variables": [{"name": "z"}],
                                }
                            ],
                        },
                    }
                ]
            },
        }
        scene = build_flowchart_scene_from_config(config, include_likelihood=False)
        with tempfile.TemporaryDirectory() as tmp:
            png = os.path.join(tmp, "flowchart.png")
            rendered = render_flowchart(scene, output_path=png)
            self.assertTrue(os.path.isfile(str(rendered)))
            self.assertGreater(os.path.getsize(str(rendered)), 1000)


class PlotSceneEmitTests(unittest.TestCase):
    def test_levelset_overlay_scene(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            levelset = {
                "dim": 2,
                "target_expression": "z",
                "target_value": 1.0,
                "polylines_x": [[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]]],
            }
            src = os.path.join(tmp, "levelset.json")
            with open(src, "w", encoding="utf-8") as handle:
                json.dump(levelset, handle)
            out = emit_levelset_overlay_scene(
                src, output_yaml=os.path.join(tmp, "overlay.yaml")
            )
            self.assertIsNotNone(out)
            self.assertTrue(os.path.isfile(str(out)))

    def test_scatter_scene_from_hdf5(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            db = os.path.join(tmp, "samples.hdf5")
            writer = SimpleHDF5Writer(db)
            writer.add_record({"x": 0.1, "y": 0.2, "LogL": -1.0})
            writer.add_record({"x": 0.3, "y": 0.4, "LogL": -2.0})
            out = emit_scan_scatter_scene_from_hdf5(
                db, output_yaml=os.path.join(tmp, "scatter.yaml")
            )
            self.assertIsNotNone(out)
            self.assertTrue(os.path.isfile(str(out)))

    def test_jplot_levelset_overlay_hook(self) -> None:
        """D10.3: stock jplot YAML; CSV beside HDF5; images under project/images/scan."""
        from jarvishep2.plot_scene import emit_jplot_scan_levelset_yaml, emit_plot_scenes_from_run

        with tempfile.TemporaryDirectory() as project:
            # Layout: project/outputs/scan/DATABASE + project/images/scan
            scan_dir = os.path.join(project, "outputs", "als_demo")
            db_dir = os.path.join(scan_dir, "DATABASE")
            os.makedirs(db_dir)
            db = os.path.join(db_dir, "samples.hdf5")
            writer = SimpleHDF5Writer(db)
            writer.add_record(
                {
                    "x": 0.1,
                    "y": 0.2,
                    "LogL": -1.0,
                    "z": 3.5,
                    "uuid": "u1",
                    "product_list": ["a.log", "b.json"],
                }
            )
            writer.add_record(
                {
                    "x": 0.9,
                    "y": 0.8,
                    "LogL": -2.0,
                    "z": 4.0,
                    "uuid": "u2",
                    "extra": 1,
                }
            )

            levelset = {
                "dim": 2,
                "variable_names": ["x", "y"],
                "target_expression": "r2",
                "target_value": 0.25,
                "polylines_x": [
                    [[0.0, 0.5], [0.5, 0.0], [1.0, 0.5], [0.5, 1.0], [0.0, 0.5]]
                ],
            }
            with open(os.path.join(scan_dir, "levelset.json"), "w", encoding="utf-8") as handle:
                json.dump(levelset, handle)

            jplot_path = emit_jplot_scan_levelset_yaml(
                scan_dir, scan_name="als_demo", project_root=project
            )
            self.assertIsNotNone(jplot_path)
            self.assertTrue(os.path.isfile(str(jplot_path)))
            # Plot YAML lives under project/images/<scan>/
            self.assertTrue(
                str(jplot_path).startswith(os.path.join(project, "images", "als_demo"))
            )
            # CSV sits next to HDF5 and carries full HDF5 columns
            csv_path = os.path.join(db_dir, "samples.csv")
            self.assertTrue(os.path.isfile(csv_path))
            with open(csv_path, encoding="utf-8") as handle:
                header = handle.readline().strip().split(",")
            for col in ("x", "y", "LogL", "uuid", "z", "product_list", "extra"):
                self.assertIn(col, header)

            with open(str(jplot_path), encoding="utf-8") as handle:
                doc = yaml.safe_load(handle)
            self.assertIn("DataSet", doc)
            self.assertIn("Figures", doc)
            layers = doc["Figures"][0]["layers"]
            methods = {layer.get("method") for layer in layers}
            self.assertIn("scatter", methods)
            self.assertIn("plot", methods)
            scatter = next(layer for layer in layers if layer.get("name") == "scatter")
            self.assertEqual(scatter["coordinates"]["x"]["expr"], "x")
            self.assertEqual(scatter["coordinates"]["y"]["expr"], "y")

            written = emit_plot_scenes_from_run(
                scan_dir,
                scan_name="als_demo",
                project_root=project,
                auto_render=False,
            )
            self.assertEqual(written["plot_yaml"], jplot_path)
            self.assertEqual(os.listdir(os.path.dirname(jplot_path)), ["plot.yaml"])

    def test_jplot_levelset_uses_real_parameter_names(self) -> None:
        """iDM-style scans: MChi/Y must appear in scatter expr, not bare x/y."""
        from jarvishep2.plot_scene import emit_jplot_scan_levelset_yaml

        with tempfile.TemporaryDirectory() as project:
            scan_dir = os.path.join(project, "outputs", "idm_demo")
            db_dir = os.path.join(scan_dir, "DATABASE")
            os.makedirs(db_dir)
            db = os.path.join(db_dir, "samples.hdf5")
            writer = SimpleHDF5Writer(db)
            writer.add_record(
                {"MChi": 50.0, "Y": 1e-6, "LogL": -1.0, "Omega_h2": 0.12, "uuid": "u1"}
            )
            writer.add_record(
                {"MChi": 80.0, "Y": 2e-6, "LogL": -2.0, "Omega_h2": 0.15, "uuid": "u2"}
            )
            levelset = {
                "dim": 2,
                "variable_names": ["MChi", "Y"],
                "target_expression": "Omega_h2",
                "target_value": 0.12,
                "polylines_x": [[[10.0, 1e-7], [90.0, 5e-6]]],
            }
            with open(os.path.join(scan_dir, "levelset.json"), "w", encoding="utf-8") as handle:
                json.dump(levelset, handle)

            def variable(name, kind, **parameters):
                return {"name": name, "distribution": {"type": kind, "parameters": parameters}}

            bounded = [variable("MChi", "Flat", min="10", max="100"),
                       variable("Y", "Log", min="1e-7", max="1e-4")]
            raw = [variable("mass", "Flat", min=10, max=100),
                   variable("coupling", "Log", min=1e-7, max=1e-4)]
            cases = [
                ("unknown-priors", {"Variables": [{"name": "MChi"}, {"name": "Y"}]},
                 {}),
                ("bounded-priors", {"Variables": bounded},
                 {"xlim": [10.0, 100.0], "ylim": [1e-7, 1e-4], "yscale": "log"}),
                ("unbounded-priors", {"Variables": [variable("MChi", "Normal", mean=50, stddev=10),
                                                     variable("Y", "Log-Normal", mean=-14, stddev=1)]},
                 {"yscale": "log"}),
                ("mapper-aliases", {"Variables": raw, "Mapper": [
                    {"name": "MChi", "expression": "mass"}, {"name": "Y", "expression": "coupling"}]},
                 {"xlim": [10.0, 100.0], "ylim": [1e-7, 1e-4], "yscale": "log"}),
                ("derived-axis", {"Variables": raw, "Mapper": [
                    {"name": "MChi", "expression": "mass ** 2"}, {"name": "Y", "expression": "coupling"}]},
                 {"ylim": [1e-7, 1e-4], "yscale": "log"}),
            ]
            for name, sampling, expected in cases:
                with self.subTest(name=name):
                    jplot_path = emit_jplot_scan_levelset_yaml(
                        scan_dir, scan_name="idm_demo", project_root=project,
                        config={"Sampling": sampling},
                    )
                    self.assertIsNotNone(jplot_path)
                    with open(str(jplot_path), encoding="utf-8") as handle:
                        doc = yaml.safe_load(handle)
                    scatter = next(layer for layer in doc["Figures"][0]["layers"]
                                   if layer.get("name") == "scatter")
                    self.assertEqual(scatter["coordinates"]["x"]["expr"], "MChi")
                    self.assertEqual(scatter["coordinates"]["y"]["expr"], "Y")
                    axis = doc["Figures"][0]["frame"]["ax"]
                    self.assertEqual(axis, {"labels": {"x": "MChi", "y": "Y"}, **expected})

    def test_jplot_uses_multiple_csv_shards_without_merging(self) -> None:
        from jarvishep2.database import convert_hdf5_to_csv
        from jarvishep2.plot_scene import emit_jplot_scan_levelset_yaml

        with tempfile.TemporaryDirectory() as project:
            scan_dir = os.path.join(project, "outputs", "sharded")
            db_dir = os.path.join(scan_dir, "DATABASE")
            os.makedirs(db_dir)
            sealed = os.path.join(db_dir, "samples.0001.hdf5")
            live = os.path.join(db_dir, "samples.hdf5")
            SimpleHDF5Writer(sealed).add_record({"x": 0.1, "y": 0.2, "LogL": -1.0})
            SimpleHDF5Writer(live).add_record({"x": 0.3, "y": 0.4, "LogL": -2.0})
            convert_hdf5_to_csv(sealed)

            path = emit_jplot_scan_levelset_yaml(
                scan_dir, scan_name="sharded", project_root=project
            )
            self.assertIsNotNone(path)
            with open(str(path), encoding="utf-8") as handle:
                doc = yaml.safe_load(handle)
            self.assertEqual(
                doc["DataSet"],
                [{"name": "samples", "type": "csv", "path": [
                    "../../outputs/sharded/DATABASE/samples.0001.csv",
                    "../../outputs/sharded/DATABASE/samples.csv",
                ]}],
            )
            scatter = next(layer for layer in doc["Figures"][0]["layers"] if layer["name"] == "scatter")
            self.assertEqual(scatter["data"], [{"source": "samples"}])
            self.assertTrue(os.path.isfile(os.path.join(db_dir, "samples.0001.csv")))
            self.assertTrue(os.path.isfile(os.path.join(db_dir, "samples.csv")))

    def test_jplot_dynesty_runplot_hook(self) -> None:
        """V1 Jarvis-PLOT path: dynesty_result.csv → dynesty_runplot jplot YAML."""
        from jarvishep2.plot_scene import (
            emit_jplot_dynesty_runplot_yaml,
            emit_plot_scenes_from_run,
        )

        with tempfile.TemporaryDirectory() as project:
            scan_dir = os.path.join(project, "outputs", "dynesty_demo")
            db_dir = os.path.join(scan_dir, "DATABASE")
            os.makedirs(db_dir)
            dynesty_csv = os.path.join(db_dir, "dynesty_result.csv")
            # Minimal columns accepted by Jarvis-PLOT dynesty_runplot aliases.
            with open(dynesty_csv, "w", encoding="utf-8", newline="") as handle:
                handle.write(
                    "uuid,log_weight,log_Like,log_PriorVolume,log_Evidence,"
                    "log_Evidence_err,samples_nlive,ncall,samples_it,"
                    "samples_id,information\n"
                )
                handle.write("u1,-1.0,-2.0,0.0,-3.0,0.1,20,5,0,0,0.5\n")
                handle.write("u2,-0.5,-1.0,-0.5,-2.5,0.1,20,8,1,1,0.6\n")

            jplot_path = emit_jplot_dynesty_runplot_yaml(
                scan_dir, scan_name="dynesty_demo", project_root=project
            )
            self.assertIsNotNone(jplot_path)
            self.assertTrue(os.path.isfile(str(jplot_path)))
            self.assertTrue(
                str(jplot_path).startswith(
                    os.path.join(project, "images", "dynesty_demo")
                )
            )
            with open(str(jplot_path), encoding="utf-8") as handle:
                doc = yaml.safe_load(handle)
            datasets = doc.get("DataSet") or []
            self.assertEqual(len(datasets), 1)
            self.assertEqual(datasets[0].get("name"), "dynesty")
            self.assertEqual(datasets[0].get("path"), os.path.abspath(dynesty_csv))
            figures = doc.get("Figures") or []
            self.assertEqual(len(figures), 1)
            self.assertEqual(
                figures[0],
                {
                    "name": "dynesty_runplot",
                    "enable": True,
                    "style": ["a4paper_2x1", "dynesty_runplot"],
                },
            )

            written = emit_plot_scenes_from_run(
                scan_dir,
                scan_name="dynesty_demo",
                project_root=project,
                auto_render=False,
            )
            with open(written["plot_yaml"], encoding="utf-8") as handle:
                combined = yaml.safe_load(handle)
            self.assertEqual(combined["DataSet"][0]["path"], os.path.relpath(dynesty_csv, os.path.dirname(written["plot_yaml"])))
            self.assertEqual(combined["Figures"][0]["style"], ["a4paper_2x1", "dynesty_runplot"])

    def test_jplot_multinest_runplot_hook(self) -> None:
        """V1 path: multinest_result.csv → dynesty_runplot jplot (DataSet name dynesty)."""
        from jarvishep2.plot_scene import (
            emit_jplot_dynesty_runplot_yaml,
            emit_plot_scenes_from_run,
        )

        with tempfile.TemporaryDirectory() as project:
            scan_dir = os.path.join(project, "outputs", "multinest_demo")
            db_dir = os.path.join(scan_dir, "DATABASE")
            os.makedirs(db_dir)
            multinest_csv = os.path.join(db_dir, "multinest_result.csv")
            with open(multinest_csv, "w", encoding="utf-8", newline="") as handle:
                handle.write(
                    "uuid,log_weight,log_Like,log_PriorVolume,log_Evidence,"
                    "log_Evidence_err,samples_nlive,ncall,samples_it,"
                    "samples_id,information\n"
                )
                handle.write("u1,-1.0,-2.0,0.0,-3.0,0.1,20,5,0,0,0.5\n")

            jplot_path = emit_jplot_dynesty_runplot_yaml(
                scan_dir,
                scan_name="multinest_demo",
                project_root=project,
                dynesty_csv=multinest_csv,
                source_label="multinest",
            )
            self.assertIsNotNone(jplot_path)
            with open(str(jplot_path), encoding="utf-8") as handle:
                doc = yaml.safe_load(handle)
            self.assertEqual(doc["DataSet"][0]["name"], "dynesty")
            self.assertEqual(
                doc["DataSet"][0]["path"], os.path.abspath(multinest_csv)
            )
            self.assertEqual(
                doc["Figures"][0]["style"], ["a4paper_2x1", "dynesty_runplot"]
            )

            written = emit_plot_scenes_from_run(
                scan_dir,
                scan_name="multinest_demo",
                project_root=project,
                auto_render=False,
            )
            with open(written["plot_yaml"], encoding="utf-8") as handle:
                combined = yaml.safe_load(handle)
            self.assertEqual(combined["DataSet"][0]["path"], os.path.relpath(multinest_csv, os.path.dirname(written["plot_yaml"])))
            self.assertEqual(combined["Figures"][0]["style"], ["a4paper_2x1", "dynesty_runplot"])

    def test_projections_share_default_style_and_overlay_only_its_own_plane(self) -> None:
        from pathlib import Path

        from jarvishep2.plot_scene import emit_plot_scenes_from_run

        with tempfile.TemporaryDirectory() as tmp:
            scan = Path(tmp) / "outputs" / "scan"
            db = scan / "DATABASE"
            db.mkdir(parents=True)
            SimpleHDF5Writer(str(db / "samples.0001.hdf5")).add_record(
                {"m0": 10, "m12": 20, "LogL": -2}
            )
            SimpleHDF5Writer(str(db / "samples.hdf5")).add_record(
                {"m0": 12, "m12": 22, "mu": 30, "LogL": -1, "mh": 125}
            )
            (scan / "levelset.json").write_text(json.dumps({
                "variable_names": ["mu", "m12"], "polylines_x": [[[30, 20], [35, 22]]],
            }))
            config = {"Sampling": {"Method": "CSV", "Bounds": {
                "variables": ["point_id", "m0", "m12", "mu"], "uuid_column": "point_id",
            }}}
            path = Path(emit_plot_scenes_from_run(str(scan), config=config)["plot_yaml"])
            card = yaml.safe_load(path.read_text())
            self.assertEqual(list(path.parent.glob("*.yaml")), [path])
            self.assertEqual(card["output"], {"dir": "."})
            self.assertEqual(len(card["DataSet"]), 1)
            for shard in card["DataSet"][0]["path"]:
                self.assertFalse(os.path.isabs(shard))
                self.assertTrue((path.parent / shard).is_file())

            figures = card["Figures"]
            self.assertEqual(len(figures), 3)
            self.assertEqual(len({fig["name"] for fig in figures}), 3)
            planes = []
            for fig in figures:
                self.assertEqual(fig["style"], ["a4paper_2x1", "rectcmap"])
                layer = fig["layers"][0]
                coords = layer["coordinates"]
                pair = (coords["x"]["expr"], coords["y"]["expr"])
                planes.append(pair)
                self.assertEqual(coords["c"], {"expr": "LogL"})
                self.assertEqual(layer["data"], [{"source": "samples"}])
                self.assertEqual(layer["style"], {"marker": "."})
                self.assertTrue(all("style" not in item for item in fig["layers"][1:]))
                self.assertEqual(len(fig["layers"]), 2 if pair == ("mu", "m12") else 1)
            self.assertEqual(planes, [("mu", "m12"), ("m0", "m12"), ("m0", "mu")])

    def test_single_card_contains_samples_and_matching_nested_diagnostics(self) -> None:
        from jarvishep2.plot_scene import emit_plot_scenes_from_run

        with tempfile.TemporaryDirectory() as project:
            scan = os.path.join(project, "outputs", "scan")
            database = os.path.join(scan, "DATABASE")
            os.makedirs(database)
            SimpleHDF5Writer(os.path.join(database, "samples.hdf5")).add_record(
                {"x": 0.1, "y": 0.2, "LogL": -1.0}
            )
            for name in ("dynesty", "multinest"):
                with open(os.path.join(database, f"{name}_result.csv"), "w") as handle:
                    handle.write("log_Like\n-1\n")
            config = {"Sampling": {"Method": "MultiNest", "Variables": [
                {"name": "x"}, {"name": "y"}
            ]}}
            written = emit_plot_scenes_from_run(scan, project_root=project, config=config)
            path = written["plot_yaml"]
            with open(path, encoding="utf-8") as handle:
                doc = yaml.safe_load(handle)
            self.assertEqual([f["name"] for f in doc["Figures"]], ["samples", "runplot"])
            self.assertEqual(doc["DataSet"][-1]["path"], "../../outputs/scan/DATABASE/multinest_result.csv")
            self.assertEqual(os.listdir(os.path.dirname(path)), ["plot.yaml"])
            config["Sampling"]["Method"] = "Grid"
            emit_plot_scenes_from_run(scan, project_root=project, config=config)
            with open(path, encoding="utf-8") as handle:
                doc = yaml.safe_load(handle)
            self.assertEqual([f["name"] for f in doc["Figures"]], ["samples"])

    def test_one_variable_plots_likelihood(self) -> None:
        from jarvishep2.plot_scene import emit_plot_scenes_from_run

        with tempfile.TemporaryDirectory() as project:
            scan = os.path.join(project, "outputs", "scan")
            database = os.path.join(scan, "DATABASE")
            os.makedirs(database)
            SimpleHDF5Writer(os.path.join(database, "samples.hdf5")).add_record(
                {"mass": 1.0, "observable": 4.0, "LogL": -2.0}
            )
            written = emit_plot_scenes_from_run(scan, project_root=project,
                config={"Sampling": {"Method": "Random", "Variables": [{"name": "mass",
                    "distribution": {"type": "Log", "parameters": {"min": 0.1, "max": 10}}}]}})
            with open(written["plot_yaml"], encoding="utf-8") as handle:
                figure = yaml.safe_load(handle)["Figures"][0]
            self.assertEqual(figure["layers"][0]["coordinates"],
                             {"x": {"expr": "mass"}, "y": {"expr": "LogL"}})
            self.assertEqual(figure["style"], ["a4paper_2x1", "rect"])
            self.assertEqual(figure["frame"]["ax"], {"labels": {"x": "mass", "y": "LogL"},
                             "xlim": [0.1, 10.0], "xscale": "log"})

    def test_manual_and_automatic_generation_use_same_card(self) -> None:
        from jarvishep2.cli.client import dispatch_gen_plot_yaml
        from jarvishep2.plot_scene import emit_plot_scenes_from_run

        with tempfile.TemporaryDirectory() as project:
            scan = os.path.join(project, "outputs", "scan")
            database = os.path.join(scan, "DATABASE")
            os.makedirs(database)
            SimpleHDF5Writer(os.path.join(database, "samples.hdf5")).add_record(
                {"x": 0.1, "y": 0.2, "LogL": -1.0}
            )
            with open(os.path.join(database, "dynesty_result.csv"), "w") as handle:
                handle.write("log_Like\n-1\n")
            config = {"task_result_dir": scan, "project_root": project, "scan_name": "scan",
                      "Sampling": {"Method": "Dynesty", "Variables": [
                          {"name": "x", "distribution": {"type": "Flat", "parameters": {"min": 0, "max": 1}}},
                          {"name": "y", "distribution": {"type": "Log", "parameters": {"min": 1e-3, "max": 1}}}]}}
            with mock.patch("jarvishep2.plot_scene._try_render_jplot", return_value=True) as render:
                automatic = emit_plot_scenes_from_run(scan, project_root=project,
                                                       config=config, auto_render=True)
            render.assert_called_once_with(automatic["plot_yaml"])
            with open(automatic["plot_yaml"], encoding="utf-8") as handle:
                expected = yaml.safe_load(handle)
            self.assertEqual(expected["Figures"][0]["frame"]["ax"], {
                "labels": {"x": "x", "y": "y"}, "xlim": [0.0, 1.0], "ylim": [1e-3, 1.0],
                "yscale": "log",
            })
            self.assertNotIn("frame", expected["Figures"][1])  # Native nested-diagnostic axes.
            fake_core = mock.Mock(config=config)
            with mock.patch("jarvishep2.core.Jarvis2Core", return_value=fake_core), \
                 mock.patch("jarvishep2.plot_scene._try_render_jplot") as render, \
                 contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(dispatch_gen_plot_yaml("task.yaml"), 0)
            render.assert_not_called()
            with open(automatic["plot_yaml"], encoding="utf-8") as handle:
                self.assertEqual(yaml.safe_load(handle), expected)


if __name__ == "__main__":
    unittest.main()
