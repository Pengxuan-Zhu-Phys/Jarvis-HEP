"""Refusal must precede recovery, resource allocation and any DATABASE mutation."""

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from jarvishep2.io.database import SimpleHDF5Writer
from jarvishep2.operas_units import UnitBridgeError
from jarvishep2.sampling.sample_checkpoint import load_runtime
from jarvishep2.unit_runtime import preflight_units, publish_unit_manifest, publish_check_units


@pytest.fixture
def core(tmp_path):
    from jarvis_operas import get_global_operas_registry, load_user_ops

    load_user_ops(
        str(Path(__file__).parent / "fixtures/unit_ops.py"),
        get_global_operas_registry(),
        namespace="hep_unit_fixture",
        refresh_sympy=False,
    )
    config = dict(
        task_result_dir=str(tmp_path),
        Sampling={"Method": "Random"},
        Operas={
            "Modules": [
                dict(
                    name="Limit",
                    operator="hep_unit_fixture.limit",
                    input=[dict(name="mass_GeV", entry="mass", unit="TeV")],
                    output=[dict(name="rate", entry="value", unit="fb")],
                )
            ]
        },
    )
    return SimpleNamespace(
        config=config, info={}, checkpoint_file=lambda: str(tmp_path / "checkpoint.sqlite")
    )


def _checkpoint(core, *, cursor=1):
    from jarvishep2.sampling.sample_checkpoint import (
        FORMAT, VERSION, config_identity,
    )

    descriptor = core.config.get("_unit_execution") or {}
    from jarvishep2.runtime.checkpoint_store import publish
    publish(
        core.checkpoint_file(),
        dict(
            format=FORMAT, version=VERSION,
            method=core.config["Sampling"]["Method"].lower(),
            config_id=config_identity(core.config),
            sampler_state={"next_sample_index": cursor},
            integrity={"unit_execution": descriptor.get("execution_identity")},
        ), dict(scan_id="test", rows=cursor, failed=0, shards=[{}]),
    )


def _row(index=0):
    return dict(
        uuid=f"u{index}",
        sample_index=index,
        status="Completed",
        rate=38.332,
    )


def _database(core, rows):
    path = Path(core.config["task_result_dir"]) / "DATABASE/samples.0001.hdf5"
    SimpleHDF5Writer(str(path)).add_records(rows)
    return path


@pytest.mark.parametrize(
    "change", ["unit", "policy", "binding", "removed", "contract", "jo_version"]
)
def test_semantic_changes_refuse_without_writing(core, change, monkeypatch):
    preflight_units(core)
    publish_unit_manifest(core)
    _checkpoint(core)
    database = _database(core, [_row()])
    original = database.read_bytes()
    mod = core.config["Operas"]["Modules"][0]
    if change == "unit":
        mod["output"][0]["unit"] = "pb"
    if change == "policy":
        mod["unit_policy"] = "strict"
    if change == "binding":
        mod["output"][0]["name"] = "other"
    if change == "removed":
        core.config.pop("Operas")
    if change == "contract":
        from jarvis_operas import get_global_operas_registry, OperaFunction

        declaration = get_global_operas_registry().get("hep_unit_fixture.limit")
        metadata = {
            "unit_contract": get_global_operas_registry().info(
                "hep_unit_fixture.limit"
            )["unit_contract"]
        }
        metadata["unit_contract"]["inputs"]["mass_GeV"]["unit"] = "MeV"
        get_global_operas_registry().register(
            OperaFunction(
                namespace="hep_unit_fixture",
                name="limit",
                arity=None,
                return_dtype=None,
                numpy_impl=declaration.numpy_impl,
                metadata=metadata,
            ),
            replace=True,
        )
    if change == "jo_version":
        from importlib import metadata
        from packaging.version import Version

        original_version = metadata.version
        changed_version = f"{Version(original_version('Jarvis-Operas')).major + 1}.0.0"
        monkeypatch.setattr(
            metadata,
            "version",
            lambda name: changed_version if name == "Jarvis-Operas" else original_version(name),
        )
    with pytest.raises(UnitBridgeError, match="JV2-UNIT-004"):
        preflight_units(core, resume=True)
    assert database.read_bytes() == original


@pytest.mark.parametrize(
    "damage",
    [
        "missing_manifest",
        "bad_manifest",
        "missing_checkpoint",
        "missing_checkpoint_without_rows",
        "wrong_table",
        "bad_schema",
    ],
)
def test_missing_or_mixed_identity_refuses(core, damage):
    preflight_units(core)
    publish_unit_manifest(core)
    _checkpoint(core)
    row = _row()
    manifest = Path(core._unit_manifest_path)
    if damage == "missing_manifest":
        manifest.unlink()
    if damage == "bad_manifest":
        manifest.write_text("{}")
    if damage in {"missing_checkpoint", "missing_checkpoint_without_rows"}:
        Path(core.checkpoint_file()).unlink()
    if damage in {"wrong_table", "bad_schema"}:
        value = json.loads(manifest.read_text())
        if damage == "wrong_table":
            value["observable_units"]["rate"] = "pb"
        else:
            value["schema_version"] = 99
        manifest.write_text(json.dumps(value))
    has_rows = damage != "missing_checkpoint_without_rows"
    path = _database(core, [row]) if has_rows else None
    before = path.read_bytes() if path else None
    with pytest.raises(UnitBridgeError, match="JV2-UNIT-004"):
        preflight_units(core, resume=True)
    if path:
        assert path.read_bytes() == before


def test_unit_resume_identity_applies_to_every_builtin_sampler(core, subtests):
    from jarvishep2.sampler_catalog import builtin_specs
    from jarvishep2.runtime.checkpoint_store import load, publish

    preflight_units(core)
    publish_unit_manifest(core)
    _database(core, [_row()])
    for spec in builtin_specs():
        with subtests.test(method=spec.name):
            core.config["Sampling"]["Method"] = spec.name
            _checkpoint(core)
            preflight_units(core, resume=True)
            load_runtime(core.checkpoint_file(), core.config)

            payload = load(core.checkpoint_file())
            payload["integrity"]["unit_execution"] = "other"
            publish(core.checkpoint_file(), payload, payload.pop("_archive_boundary"))
            with pytest.raises(UnitBridgeError, match="checkpoint and unit manifest disagree"):
                load_runtime(core.checkpoint_file(), core.config)


def test_missing_manifest_and_removed_units_still_rejected_by_checkpoint(core):
    preflight_units(core)
    publish_unit_manifest(core)
    _checkpoint(core)
    Path(core._unit_manifest_path).unlink()
    core.config.pop("Operas")
    preflight_units(core, resume=True)
    with pytest.raises(UnitBridgeError, match="JV2-UNIT-004"):
        load_runtime(core.checkpoint_file(), core.config)


def test_failed_worker_row_needs_no_units_or_row_scan(core, monkeypatch):
    preflight_units(core)
    publish_unit_manifest(core)
    _database(core, [_row(), dict(uuid="retired", sample_index=1, status="Failed")])
    _checkpoint(core, cursor=2)
    monkeypatch.setattr("jarvishep2.io.database._open_hdf5_readonly",
                        lambda *a, **kw: pytest.fail("scanned HDF5 for units"))
    preflight_units(core, resume=True)
    load_runtime(core.checkpoint_file(), core.config)


def test_unit_table_uses_declared_or_canonical_units_without_guessing_expressions(core):
    mod = core.config["Operas"]["Modules"][0]
    mod["input"] = [dict(name="mass_GeV", expression="mass * 1000", unit="GeV")]
    mod["output"] += [dict(name="canonical", entry="value"), dict(name="raw", entry="")]
    preflight_units(core)
    publish_unit_manifest(core)
    table = json.loads(Path(core._unit_manifest_path).read_text())
    assert table["observable_units"] == {"rate": "fb", "canonical": "pb"}
    assert "identity_payload" not in table


def test_check_units_append_only_on_unit_change(core, tmp_path):
    check = tmp_path / "DATABASE" / "test"
    preflight_units(core, check=True)
    publish_check_units(check, core.config, 0)
    publish_check_units(check, core.config, 10)
    core.config["Operas"]["Modules"][0]["output"][0]["unit"] = "pb"
    preflight_units(core, check=True)
    publish_check_units(check, core.config, 20)
    batches = json.loads((check / "unit_execution.json").read_text())["batches"]
    assert [(b["first_sample_index"], b["observable_units"]["rate"]) for b in batches] == [
        (0, "fb"), (20, "pb")
    ]
    assert not (check.parent / "unit_execution.json").exists()


def test_explicit_fresh_can_replace_unit_policy_and_manifest(core):
    preflight_units(core)
    publish_unit_manifest(core)
    _checkpoint(core)
    core.config.pop("Operas")
    preflight_units(core, resume=False)
    publish_unit_manifest(core)
    assert json.loads(Path(core._unit_manifest_path).read_text())["mode"] == "legacy"


def test_unit_schema_validation_does_not_discover_user_functions(core):
    from unittest.mock import patch
    from jarvishep2.task_validation import validate_task_config

    with patch(
        "jarvishep2.cardload.task_validation._operas_constant_full_names",
        side_effect=AssertionError("discovery"),
    ):
        report = validate_task_config(core.config, check_modules=True)
    assert not any("discovery" in item.message for item in report.issues)
