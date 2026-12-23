#!/usr/bin/env python3
"""check-modules helpers (golden verify + CSV → Sample coords)."""

from __future__ import annotations

import glob
import os
from collections.abc import Mapping, Sequence
from typing import Any

from jarvishep2.database import SimpleHDF5Writer
from jarvishep2.operas_units import DATABASE_KEY
from jarvishep2.sample import Sample
from jarvishep2.sampling.csv_sampler import CSVSampler
from jarvishep2.Sampling.variables import load_variables


def _files_under(root: str) -> list[str]:
    files = sorted(
        os.path.relpath(path, root)
        for path in glob.glob(os.path.join(root, "**", "*"), recursive=True)
        if os.path.isfile(path)
    )
    # Portal may leave `.temp/` copies when save:false; ignore for golden parity.
    return [path for path in files if not path.startswith(".temp" + os.sep) and path != ".temp"]


def sample_tree_file_sets(sample_root: str) -> list[list[str]]:
    """Collect per-sample relative file lists under SAMPLE/ (or SAMPLE/test/).

    Supports as-built layouts:
    - check-modules: ``SAMPLE/test/000001/<uuid>/…`` (unpacked; no tar)
    - flat ``SAMPLE/<uuid>/…`` (legacy)
    - bucketed ``SAMPLE/000001/<uuid>/…``
    - packed ``SAMPLE/000001.tar.gz`` containing ``000001/<uuid>/…``
    """
    import tarfile
    from collections import defaultdict

    manifests: list[list[str]] = []
    if not os.path.isdir(sample_root):
        return manifests
    # Prefer check-modules layout when SAMPLE/test exists under the given root.
    test_root = os.path.join(sample_root, "test")
    if os.path.basename(os.path.abspath(sample_root)) != "test" and os.path.isdir(test_root):
        return sample_tree_file_sets(test_root)
    for child in sorted(os.listdir(sample_root)):
        child_path = os.path.join(sample_root, child)
        if child.endswith(".tar.gz") and os.path.isfile(child_path):
            by_uuid: dict[str, list[str]] = defaultdict(list)
            with tarfile.open(child_path, "r:gz") as tar:
                for member in tar.getmembers():
                    if not member.isfile():
                        continue
                    parts = member.name.split("/")
                    # <bucket>/<uuid>/rel...
                    if len(parts) >= 3:
                        by_uuid[parts[1]].append("/".join(parts[2:]))
                    elif len(parts) == 2:
                        by_uuid[parts[0]].append(parts[1])
            for files in by_uuid.values():
                cleaned = sorted(
                    path
                    for path in files
                    if not path.startswith(".temp/") and path != ".temp"
                )
                manifests.append(cleaned)
            continue
        if not os.path.isdir(child_path):
            continue
        subdirs = [
            os.path.join(child_path, name)
            for name in sorted(os.listdir(child_path))
            if os.path.isdir(os.path.join(child_path, name))
        ]
        # Bucket directory: SAMPLE/000001/<uuid>/...
        if child.isdigit() and subdirs:
            for sample_dir in subdirs:
                manifests.append(_files_under(sample_dir))
            continue
        # Flat legacy SAMPLE/<uuid>/...
        manifests.append(_files_under(child_path))
    return sorted(manifests)


def normalize_check_module_records(
    records: list[dict[str, Any]],
    *,
    keys: Sequence[str] | None = None,
) -> list[dict[str, float]]:
    key_list = list(keys) if keys else ("x", "y", "z", "LogL")
    normalized: list[dict[str, float]] = []
    for row in records:
        item = {key: round(float(row[key]), 12) for key in key_list if key in row}
        normalized.append(item)
    sort_keys = [key for key in key_list if key in (normalized[0] if normalized else {})]
    if not sort_keys:
        return normalized
    return sorted(normalized, key=lambda item: tuple(item.get(key, 0.0) for key in sort_keys))


def verify_check_modules_golden(
    *,
    task_result_dir: str,
    golden: Mapping[str, Any],
    record_keys: Sequence[str] | None = None,
) -> None:
    test_db = os.path.join(task_result_dir, "DATABASE", "test", "samples.hdf5")
    db_path = (
        test_db
        if os.path.isfile(test_db)
        else os.path.join(task_result_dir, "DATABASE", "samples.hdf5")
    )
    records = SimpleHDF5Writer(db_path).read_records()
    expected_records = list(golden.get("records") or [])
    expected_files = golden.get("sample_files")
    if expected_records:
        normalized = normalize_check_module_records(records, keys=record_keys)
        expected_normalized = normalize_check_module_records(expected_records, keys=record_keys)
        if normalized != expected_normalized:
            raise RuntimeError("check-modules DATABASE parity mismatch")
    if expected_files:
        sample_root = os.path.join(task_result_dir, "SAMPLE")
        test_root = os.path.join(sample_root, "test")
        # check-modules policy: artifacts live under SAMPLE/test/
        root = test_root if os.path.isdir(test_root) else sample_root
        tree = sample_tree_file_sets(root)
        if not tree:
            raise RuntimeError(
                f"check-modules SAMPLE parity mismatch: no sample dirs under {root}"
            )
        for files in tree:
            if list(files) != list(expected_files):
                raise RuntimeError("check-modules SAMPLE parity mismatch")


def coordinate_columns_for_check_modules(
    config: Mapping[str, Any],
    csv_fieldnames: Sequence[str] | None,
) -> list[str]:
    """Use Sampling.Variables or CSV data columns without internal metadata."""
    try:
        variables = load_variables(config)
        names = [str(var.name) for var in variables if str(getattr(var, "name", "")).strip()]
        if names:
            return names
    except Exception:
        pass
    if csv_fieldnames:
        return [name for name in csv_fieldnames if str(name).strip() not in ("", "uuid", DATABASE_KEY)]
    return ["x", "y"]


def build_check_module_u_coords(
    row: Mapping[str, Any],
    columns: Sequence[str],
) -> list[float]:
    missing = [name for name in columns if name not in row]
    if missing:
        raise KeyError(f"check-modules CSV row missing columns: {missing}")
    return [float(row[name]) for name in columns]


def _build_csv_replay_check_samples(
    sampler: CSVSampler,
    rows: Sequence[Mapping[str, Any]],
    csv_fieldnames: Sequence[str] | None,
) -> list[Sample]:
    fieldnames = csv_fieldnames or (list(rows[0]) if rows else [])
    fields = [name.strip() for name in fieldnames if name.strip()]
    uuid_column = sampler._resolve_uuid_column(fields)
    columns = sampler.input_columns(fields, uuid_column)

    samples: list[Sample] = []
    for row in rows:
        cells = {name.strip(): value for name, value in row.items() if name is not None}
        sample = sampler._build_sample()
        # CSV replay workers have no unit-cube mapper and read physical inputs here.
        sample.opera_params = {name: sampler._coerce_cell(cells[name]) for name in columns}
        if uuid_column is not None:
            source_uuid = str(cells.get(uuid_column) or "").strip()
            if source_uuid:
                sample.uuid = source_uuid
        samples.append(sample)
    return samples


def build_check_module_samples(
    *,
    sampler: Any,
    config: Mapping[str, Any],
    rows: Sequence[Mapping[str, Any]],
    csv_fieldnames: Sequence[str] | None = None,
) -> list[Sample]:
    import numpy as np

    if isinstance(sampler, CSVSampler):
        return _build_csv_replay_check_samples(sampler, rows, csv_fieldnames)

    columns = coordinate_columns_for_check_modules(config, csv_fieldnames)
    samples: list[Sample] = []
    for row in rows:
        coords = build_check_module_u_coords(row, columns)
        sample = sampler._build_sample(np.array(coords, dtype=np.float64))
        if "uuid" in row:
            sample.uuid = str(row["uuid"])
        samples.append(sample)
    return samples


__all__ = [
    "build_check_module_samples",
    "build_check_module_u_coords",
    "coordinate_columns_for_check_modules",
    "normalize_check_module_records",
    "sample_tree_file_sets",
    "verify_check_modules_golden",
]
