"""Scan-wide unit table and resume checks. No unit I/O on the sample path."""

from __future__ import annotations

import json
import os
from collections.abc import Mapping
from pathlib import Path

from jarvishep2.operas_units import UnitBridgeError, execution_identity
from jarvishep2.sampling.sample_checkpoint import atomic_write_bytes


def _refuse(reason):
    raise UnitBridgeError(
        reason + "; preserve the original DATABASE and use a new scan name",
        code="JV2-UNIT-004",
        path="$.Operas",
    )


def _table(descriptor):
    if not descriptor:
        return dict(schema_version=2, mode="legacy", execution_identity=None, observable_units={})
    # The full operator contracts are needed only by preflight and Workers.
    return {k: v for k, v in descriptor.items() if k != "identity_payload"}


def _write(path, value):
    atomic_write_bytes(str(path), (json.dumps(value, sort_keys=True, indent=2) + "\n").encode())


def preflight_units(core, *, resume=False, check=False):
    """Verify the table before touching outputs. The checkpoint reader checks
    its unit identity, and verify_prefix checks the sealed HDF5 files.
    """
    try:
        _preflight_units(core, resume=resume, check=check)
    except UnitBridgeError as exc:
        logger = getattr(core, "_logger", None)
        if exc.code == "JV2-UNIT-004" and logger is not None:
            logger.critical("%s", exc)
            exc.logged = True
        raise


def _preflight_units(core, *, resume=False, check=False):
    config = core.config
    if not isinstance(config, Mapping):
        return
    descriptor = execution_identity(config)
    if descriptor:
        config["_unit_execution"] = descriptor
    else:
        config.pop("_unit_execution", None)
    core._unit_manifest_path = None
    if check:
        return
    directory = Path(core.info.get("task_result_dir") or config.get("task_result_dir")
                     or os.getcwd()) / "DATABASE"
    path = directory / "unit_execution.json"
    if not descriptor and not path.exists():
        return
    table = _table(descriptor)
    previous = None
    if path.exists():
        try:
            previous = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            _refuse(f"unit manifest cannot be verified: {exc}")
    if resume and descriptor and not os.path.isfile(core.checkpoint_file()):
        _refuse("unit scan has no verifiable checkpoint")
    if previous == table:
        return
    if resume or any(directory.glob("samples*.hdf5")):
        _refuse("unit table is missing or the unit policy, bindings, contract or JO version changed")
    core._unit_manifest_path = str(path)
    core._unit_manifest_value = table


def publish_unit_manifest(core):
    path = getattr(core, "_unit_manifest_path", None)
    if isinstance(path, str) and path and not core.config.get("_check_modules_sample_layout"):
        _write(path, core._unit_manifest_value)


def publish_check_units(directory, config, first_index):
    """Check batches append to DATABASE/test and may change units between runs."""
    path = Path(directory) / "unit_execution.json"
    descriptor = config.get("_unit_execution")
    if not descriptor and not path.exists():
        return
    previous = json.loads(path.read_text(encoding="utf-8"))["batches"] if path.exists() else []
    # A previous check may have stopped before writing its first row.
    batches = [b for b in previous if b["first_sample_index"] < first_index]
    table = _table(descriptor)
    if not batches or batches[-1]["execution_identity"] != table["execution_identity"]:
        batches.append(dict(first_sample_index=first_index, **table))
    if batches != previous:
        _write(path, {"batches": batches})
