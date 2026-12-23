"""Units through persisted JO sources, real Redis/spawn, DATABASE and restore."""

from collections import Counter
import csv
import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
from uuid import uuid4

import pytest
import yaml

from jarvishep2.operas_units import DATABASE_KEY
from jarvishep2.io.database import SimpleHDF5Writer
from jarvishep2.sampling.sample_checkpoint import read_pickle

FIXTURE = Path(__file__).parent / "fixtures/unit_ops.py"


class _RuntimeEnv(dict):
    def __repr__(self):
        return "<inherited runtime environment>"


DRIVER = """
import json,os,sys
from pathlib import Path
from jarvis_operas import persist_user_ops
from jarvishep2.runtime.core import Jarvis2Core
from jarvishep2.operas_units import UnitBridgeError
card,fixture,output,phase=sys.argv[1:]
persist_user_ops(fixture,namespace="hep_unit_fixture")
if phase=="interrupt" and os.environ.get("JHS_UNIT_TEST_SOURCE"):
    from jarvis_hep_sampler.registry import SamplerRegistry
    SamplerRegistry().load(os.environ["JHS_UNIT_TEST_SOURCE"])
core=Jarvis2Core()
core.load_task_yaml(card)
core.config.update(skip_draw_flowchart=True,skip_render_plots=True)
method=core.config["Sampling"]["Method"]
from jarvishep2.runtime import checkpoint_policy
checkpoint_policy.START_AFTER = -1
if phase=="interrupt" and method in {"Grid", "Random", "Bridson", "CSV"}:
    from jarvishep2.distributor import Distributor
    Random=type(Distributor.set_method(method))
    original=Random.propose_next
    def propose(self):
        if self._accepted_index>=2:
            assert self._pickle_writer.wait()
            raise KeyboardInterrupt
        return original(self)
    Random.propose_next=propose
elif phase=="interrupt":
    from jarvishep2.runtime.checkpoint_process import CheckpointProcess
    from jarvishep2.sampling.dynesty_sampler import DynestySampler

    original_config=DynestySampler.set_config
    # Save after every engine iteration, and wait for the checkpoint process
    # instead of skipping a save while it is busy. Otherwise a fast engine
    # can finish before a save lands, and the interrupt comes after the
    # engine is complete.
    def fast_engine_saves(self, config):
        original_config(self, config)
        self._checkpoint_every_sec=0.0
    DynestySampler.set_config=fast_engine_saves
    if method in {"Dynesty", "MultiNest"}:
        original_available=CheckpointProcess.available
        def available_after_wait(self):
            self.wait()
            return original_available(self)
        CheckpointProcess.available=available_after_wait

    def request_snapshot(self):
        assert self.wait()
        return True
    CheckpointProcess.requested=request_snapshot
    original_submit=CheckpointProcess.submit
    def submit(self, payload):
        submitted=original_submit(self, payload)
        state=payload["sampler_state"]
        progress=state.get("progress", {})
        if submitted and (progress.get("generation", 0)>=2 or state.get("next_sample_index", 0)>0):
            assert self.wait()
            raise KeyboardInterrupt
        return submitted
    CheckpointProcess.submit=submit
try:
    result=core.run(resume=phase=="resume",check_modules=phase=="check",write_run_summary=False)
    if phase == "resume" and "_archive_boundary" in (core._resume_checkpoint_payload or {}):
        assert "sampler_state" not in core._resume_checkpoint_payload
        assert "replay_feedback" not in core._resume_checkpoint_payload
    Path(output).write_text(json.dumps(result.to_dict()))
    raise SystemExit(result.exit_code)
except UnitBridgeError as exc:
    Path(output).write_text(json.dumps(dict(code=exc.code,error=str(exc))))
    raise SystemExit(2)
"""


def _records(directory):
    return [row for path in sorted(directory.glob("samples*.hdf5"))
            for row in SimpleHDF5Writer(str(path)).read_records()]


def _assert_unique_indices(rows, expected):
    assert Counter(int(r["sample_index"]) for r in rows) == Counter(range(expected))


def _setup(tmp_path, *, store=False, mode="call"):
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        port = sock.getsockname()[1]
    cfg = {
        "Scan": {"name": f"unit-{uuid4().hex[:12]}"},
        "EnvReqs": {
            "Check_default_dependencies": {"required": False},
            "V2": {
                "workers": 2,
                "batch_size": 1,
                "store_samples": store,
                "redis": {"host": "127.0.0.1", "port": port, "db": 0},
            },
        },
        "Sampling": {
            "Method": "Random",
            "Bounds": {"point_number": 4, "seed": 31},
            "Variables": [
                {
                    "name": "mass",
                    "distribution": {
                        "type": "Flat",
                        "parameters": {"min": 0.199, "max": 0.201},
                    },
                }
            ],
        },
        "Operas": {
            "Modules": [
                {
                    "name": "Limit",
                    "operator": "hep_unit_fixture.limit",
                    "call_mode": mode,
                    "input": [{"name": "mass_GeV", "entry": "mass", "unit": "TeV"}],
                    "output": [
                        {"name": "rate_fb", "entry": "value", "unit": "fb"},
                        {"name": "record", "entry": ""},
                    ],
                }
            ]
        },
    }
    path = tmp_path / "task.yaml"
    path.write_text(yaml.safe_dump(cfg))
    (tmp_path / ".jarvis-project.json").write_text("{}")
    env = _RuntimeEnv(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        JARVIS_SCAN_REF_REGISTRY=str(tmp_path / "refs.json"),
        JARVIS_OPERAS_SOURCES_FILE=str(tmp_path / "jo/sources.json"),
        JARVIS_OPERAS_PERSIST_FILE=str(tmp_path / "jo/ops.json"),
        JARVIS_OPERAS_OVERRIDES_FILE=str(tmp_path / "jo/overrides.json"),
        JARVIS_OPERAS_USER_SOURCE_DIR=str(tmp_path / "jo/sources"),
        JARVIS_OPERAS_CURVE_CACHE_ROOT=str(tmp_path / "curves"),
        JARVIS_SAMPLERS_HOME=str(tmp_path / "samplers"),
    )
    return path, cfg, env


def _run(tmp_path, path, env, phase):
    output = tmp_path / (phase + ".json")
    process = subprocess.run(
        [
            sys.executable,
            "-c",
            DRIVER,
            str(path),
            str(FIXTURE.resolve()),
            str(output),
            phase,
        ],
        cwd=tmp_path,
        env=env,
        text=True,
        capture_output=True,
        timeout=100,
    )
    (tmp_path / (phase + ".log")).write_text(process.stdout + process.stderr)
    assert output.exists(), (process.stdout + process.stderr)[-7000:]
    return process, json.loads(output.read_text())


@pytest.mark.slow
@pytest.mark.skipif(shutil.which("redis-server") is None, reason="real Redis required")
@pytest.mark.parametrize("store,mode", [(False, "call"), (True, "acall")])
def test_real_units_yaml_spawn_archive_and_resume(tmp_path, store, mode):
    path, cfg, env = _setup(tmp_path, store=store, mode=mode)
    scan = cfg["Scan"]["name"]
    process, result = _run(tmp_path, path, env, "run")
    assert process.returncode == 0, result
    directory = tmp_path / "outputs" / scan / "DATABASE"
    rows = _records(directory)
    assert len(rows) == 4
    for row in rows:
        assert row["rate_fb"] == pytest.approx(38.332)
        assert row["record"]["mass_received"] == pytest.approx(row["mass"] * 1000)
        assert row["record"]["unit"] == "pb"
        assert DATABASE_KEY not in row and "unit_execution" not in row
    manifest = json.loads((directory / "unit_execution.json").read_text())
    assert manifest["observable_units"] == {"rate_fb": "fb", "mass": "TeV"}
    assert "identity_payload" not in manifest
    exported = [row for file in sorted(directory.glob("samples*.csv")) for row in csv.DictReader(file.open())]
    assert len(exported) == 4 and DATABASE_KEY not in exported[0]
    if not store:
        assert not (directory.parent / "SAMPLE").exists()
    from jarvishep2.runtime.checkpoint_store import load
    final = load(tmp_path / "checkpoints" / scan / "Random/checkpoint.sqlite")
    assert final["_archive_boundary"]["rows"] == 4
    assert final["integrity"]["unit_execution"] == manifest["execution_identity"]
    process, result = _run(tmp_path, path, env, "resume")
    assert process.returncode == 0, result
    _assert_unique_indices(_records(directory), 4)
    before = (directory / "samples.hdf5").read_bytes()
    cfg["Operas"]["Modules"][0]["output"][0]["unit"] = "pb"
    path.write_text(yaml.safe_dump(cfg))
    process, result = _run(tmp_path, path, env, "resume")
    assert process.returncode == 2 and result["code"] == "JV2-UNIT-004"
    assert (directory / "samples.hdf5").read_bytes() == before
    # check is an independent diagnostic batch, even after the formal unit
    # policy changed. It must leave the formal manifest untouched.
    process, result = _run(tmp_path, path, env, "check")
    assert process.returncode == 0, result
    assert json.loads((directory / "unit_execution.json").read_text()) == manifest
    tests = SimpleHDF5Writer(str(directory / "test/samples.hdf5")).read_records()
    assert tests and tests[0]["rate_fb"] == pytest.approx(0.038332)
    check = json.loads((directory / "test/unit_execution.json").read_text())
    assert check["batches"][0]["observable_units"]["rate_fb"] == "pb"
    assert DATABASE_KEY not in tests[0]


@pytest.mark.slow
@pytest.mark.skipif(shutil.which("redis-server") is None, reason="real Redis required")
@pytest.mark.parametrize("method", ["Random", "Grid", "CSV", "Bridson"])
def test_real_unit_interrupt_resume(tmp_path, method):
    path, cfg, env = _setup(tmp_path)
    scan = cfg["Scan"]["name"]
    cfg["Sampling"]["Method"] = method
    if method == "Grid":
        cfg["Sampling"]["Bounds"] = {"seed": 31}
        cfg["Sampling"]["Variables"][0]["distribution"]["parameters"]["num"] = 4
    elif method == "CSV":
        source = tmp_path / "points.csv"
        source.write_text("uuid,mass\npoint0,0.2\npoint1,0.2\n000001,0.2\ntest,0.2\n")
        cfg["Sampling"]["Bounds"] = {"path": str(source)}
        cfg["EnvReqs"]["V2"].update(store_samples=True, sample_directory={"enabled": False})
    elif method == "Bridson":
        cfg["Sampling"]["Bounds"] = {"seed": 31, "radius": 0.2, "max_attempt": 20}
        cfg["Sampling"]["Variables"][0]["distribution"]["parameters"]["length"] = 1.0
        cfg["Sampling"]["Variables"].append(
            {
                "name": "aux",
                "distribution": {
                    "type": "Flat",
                    "parameters": {"min": 0.0, "max": 1.0, "length": 1.0},
                },
            }
        )
    path.write_text(yaml.safe_dump(cfg))
    process, result = _run(tmp_path, path, env, "interrupt")
    assert process.returncode == 130, result
    if method == "CSV":
        root = tmp_path / "outputs" / scan / "SAMPLE"
        # Both new UUIDs collide with existing directory names after resume.
        products = [root / "000001" / "prior" / "keep.dat", root / "test" / "keep.dat"]
        for product in products:
            product.parent.mkdir(parents=True, exist_ok=True)
            product.write_text("preserve")
    process, result = _run(tmp_path, path, env, "resume")
    assert process.returncode == 0, result
    rows = _records(tmp_path / "outputs" / scan / "DATABASE")
    if method == "CSV":
        assert all(product.read_text() == "preserve" for product in products)
        assert {row["uuid"] for row in rows} == {"point0", "point1", "000001", "test"}
        assert not list(root.glob(".retry-*"))
    expected = 4
    if method == "Bridson":
        expected = len(read_pickle(str(next((tmp_path / "checkpoints" / scan / "Bridson").glob("points-*.pickle"))))["coordinates"])
    assert len(rows) == expected
    _assert_unique_indices(rows, expected)
    assert all(r["rate_fb"] == pytest.approx(38.332) for r in rows)


@pytest.mark.slow
@pytest.mark.skipif(shutil.which("redis-server") is None, reason="real Redis required")
@pytest.mark.parametrize(
    "method", ["ToyMCMC", "PTEnsemble", "AdaptiveBridson", "Dynesty", "MultiNest", "LatinHypercube", "SliceMCMC"],
)
def test_real_unit_shared_checkpoint_interrupt_resume(tmp_path, method):
    path, cfg, env = _setup(tmp_path)
    scan = cfg["Scan"]["name"]
    sampling = cfg["Sampling"]
    sampling["Method"] = method
    sampling["LogLikelihood"] = [{"name": "LogL", "expression": "-((rate_fb + mass - 38.532)/0.001)**2"}]
    sampling["Variables"].append({
        "name": "aux", "distribution": {"type": "Flat", "parameters": {"min": 0.0, "max": 1.0}},
    })
    if method in {"ToyMCMC", "PTEnsemble"}:
        sampling["Bounds"] = {"seed": 31, "num_chains": 4, "num_iters": 7, "proposal_scale": 0.1}
        if method == "PTEnsemble":
            sampling["Bounds"]["temperature_ladder"] = [1.0, 2.0, 4.0, 8.0]
    elif method == "AdaptiveBridson":
        sampling["Bounds"] = {
            "seed": 31, "target_expression": "rate_fb + mass", "target_value": 38.532,
            "threshold": 0.001, "initial_radius": 0.25, "max_points": 100,
            "max_generations": 2, "max_new_per_generation": 12,
        }
    elif method in {"Dynesty", "MultiNest"}:
        sampling["Bounds"] = {
            "seed": 31, "nlive": 8, "dlogz": 0.5,
            "run_nested": {"maxiter": 60, "print_progress": False},
        }
        if method == "Dynesty":
            sampling["Bounds"]["run_nested"]["maxbatch"] = 1
    else:
        examples = Path(__file__).resolve().parents[2] / "Jarvis-HEP-Sampler" / "examples"
        env["JHS_UNIT_TEST_SOURCE"] = str(examples / f"{method}.py")
        if method == "LatinHypercube":
            sampling["Bounds"] = {"seed": 31, "point_number": 17}
        else:
            sampling["Bounds"] = {"seed": 31, "chains": 2, "max_evaluations": 20, "burn_in": 0, "steps": 1000}
    path.write_text(yaml.safe_dump(cfg))

    checkpoint = tmp_path / "checkpoints" / scan / method / "runtime.pickle"
    directory = tmp_path / "outputs" / scan / "DATABASE"
    database = SimpleHDF5Writer(str(directory / "samples.hdf5"))
    process, result = _run(tmp_path, path, env, "interrupt")
    assert process.returncode == 130, result
    internal = method in {"ToyMCMC", "PTEnsemble", "AdaptiveBridson", "Dynesty", "MultiNest"}
    reader = read_pickle
    if internal:
        from jarvishep2.runtime.checkpoint_store import load as reader
        checkpoint = checkpoint.with_name("checkpoint.sqlite")
    before = reader(str(checkpoint))
    if "progress" in before["sampler_state"]:
        assert 2 <= before["sampler_state"]["progress"]["generation"] < 7
    else:
        assert before["sampler_state"]["next_sample_index"] > 0
    if method in {"Dynesty", "MultiNest"}:
        assert not before["sampler_state"]["finished"]
    rows_before = (_records(directory)[:before["_archive_boundary"]["rows"]]
                   if internal else database.read_records())
    assert rows_before

    cfg["EnvReqs"]["V2"]["workers"] = 1
    path.write_text(yaml.safe_dump(cfg))
    process, result = _run(tmp_path, path, env, "resume")
    assert process.returncode == 0, result
    after = reader(str(checkpoint))
    manifest = json.loads((directory / "unit_execution.json").read_text())
    identity = manifest["execution_identity"]
    assert before["integrity"]["unit_execution"] == after["integrity"]["unit_execution"] == identity
    rows = _records(directory) if internal else database.read_records()
    if internal:
        assert len(rows) == len({row["uuid"] for row in rows})
    assert rows[:len(rows_before)] == rows_before
    assert len(rows) > len(rows_before)
    assert all(DATABASE_KEY not in row for row in rows)
    assert manifest["observable_units"]["rate_fb"] == "fb"
    assert all(row["rate_fb"] == pytest.approx(38.332) for row in rows)
    if "progress" in after["sampler_state"]:
        assert after["sampler_state"]["progress"]["finished"]
        assert all(chain["iter"] == 7 for chain in after["sampler_state"]["chains"])
    else:
        assert after["sampler_state"]["next_sample_index"] > before["sampler_state"]["next_sample_index"]
