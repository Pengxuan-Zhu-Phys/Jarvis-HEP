#!/usr/bin/env python3
"""CSV replay sampler for Jarvis-HEP V2."""

from __future__ import annotations

import csv
import hashlib
import re
from collections.abc import Iterator, Mapping, Sequence
from typing import Any

from jarvishep2.sampling.completion_sampler import CompletionSampler
from jarvishep2.sampling.sampling_utils import evaluate_selection
from jarvishep2.logging import get_jarvis_logger
from jarvishep2.operas_units import DATABASE_KEY
from jarvishep2.sample import Sample
from jarvishep2.task_config import resolve_sampling_path
from jarvishep2.sampling.sample_checkpoint import file_fingerprint

_INT_PATTERN = re.compile(r"^[+-]?\d+$")


class CSVSampler(CompletionSampler):
    method = "CSV"

    def __init__(self) -> None:
        super().__init__()
        self._logger = get_jarvis_logger("sampler.csv")
        self._csv_path: str | None = None
        self._csv_delimiter = ","
        self._csv_encoding = "utf-8"
        self._uuid_column_requested = "uuid"
        self._uuid_column_resolved: str | None = None
        self._selected_variables: list[str] | None = None
        self._selectionexp: str | None = None
        self._batch_size = 16
        self._runtime_csv_cursor = 0
        self._accepted_index = 0
        self._records_exhausted = False
        self._source_fingerprint: dict[str, Any] | None = None

    def set_config(self, config_info: Mapping[str, Any]) -> None:
        super().set_config(config_info)
        sampling = dict(self.config.get("Sampling") or {})
        # CSV path / columns live under Sampling.Bounds (method knobs).
        csv_cfg = (
            dict(sampling.get("Bounds") or {})
            if isinstance(sampling.get("Bounds"), Mapping)
            else {}
        )
        if not csv_cfg:
            raise ValueError("CSV sampler requires Sampling.Bounds configuration")
        raw_path = str(csv_cfg.get("path") or "").strip()
        if not raw_path:
            raise ValueError("Sampling.Bounds.path is required")
        self._csv_path = resolve_sampling_path(self.config, raw_path)
        self._uuid_column_requested = str(csv_cfg.get("uuid_column", "uuid")).strip() or "uuid"
        self._selected_variables = self._normalize_selected_variables(csv_cfg.get("variables"))
        self._selectionexp = sampling.get("selection")
        self._csv_delimiter = str(csv_cfg.get("delimiter", ","))
        self._csv_encoding = str(csv_cfg.get("encoding", "utf-8"))
        self._uuid_column_resolved = self._resolve_uuid_column_from_file()
        self._validate_source_uuids()
        self._source_fingerprint = file_fingerprint(self._csv_path)

    @staticmethod
    def _normalize_selected_variables(raw_variables: Any) -> list[str] | None:
        if raw_variables is None:
            return None
        if not isinstance(raw_variables, Sequence) or isinstance(raw_variables, (str, bytes)):
            raise ValueError("Sampling.Bounds.variables must be a list of column names")
        cols: list[str] = []
        seen: set[str] = set()
        for item in raw_variables:
            name = str(item).strip()
            if not name or name in seen:
                continue
            seen.add(name)
            cols.append(name)
        return cols or None

    def _resolve_uuid_column_from_file(self) -> str | None:
        assert self._csv_path is not None
        with open(self._csv_path, "r", encoding=self._csv_encoding, newline="") as handle:
            reader = csv.DictReader(handle, delimiter=self._csv_delimiter)
            fieldnames = reader.fieldnames or []
        if not fieldnames:
            raise ValueError(f"CSV file has no header row: {self._csv_path}")
        self._columns = {name.strip(): i for i, name in enumerate(fieldnames) if name.strip()}
        return self._resolve_uuid_column(fieldnames)

    def _resolve_uuid_column(self, fieldnames: Sequence[str]) -> str | None:
        req = self._uuid_column_requested.lower()
        if not req:
            return None
        for name in fieldnames:
            if str(name).strip().lower() == req:
                return str(name).strip()
        return None

    def _validate_source_uuids(self) -> None:
        """Reject duplicate explicit UUIDs once at setup, not per sample.

        The temporary set belongs to input validation and is released before
        sampling begins.  In particular, it is not checkpoint state and cannot
        turn a long CSV replay into an O(N) hot-path memory consumer.
        """
        self._row_count = None
        self._first_blank = None
        if self._uuid_column_resolved is None:
            return
        self._row_count = 0
        seen: set[str] = set()
        uuid_idx = self._columns.get(self._uuid_column_resolved)
        for index, row in enumerate(self._source_rows(validate=True), 1):
            self._row_count = index
            if uuid_idx is not None and uuid_idx < len(row):
                uid = row[uuid_idx].strip()
                if uid and uid in seen:
                    raise ValueError(f"Duplicate CSV uuid found at row {index}: {uid}")
                if uid:
                    seen.add(uid)

    def _source_rows(self, *, validate=False):
        with open(self._csv_path, "r", encoding=self._csv_encoding, newline="") as handle:
            reader = csv.reader(handle, delimiter=self._csv_delimiter)
            next(reader)  # Header already resolved during setup.
            for index, row in enumerate(reader, 1):
                if not row:
                    if validate and self._first_blank is None:
                        self._first_blank = index
                    continue
                yield row

    @staticmethod
    def _coerce_cell(value: Any) -> Any:
        if value is None:
            return None
        if isinstance(value, (bool, int, float)):
            return value
        text = str(value).strip()
        if not text:
            return None
        lower = text.lower()
        if lower == "true":
            return True
        if lower == "false":
            return False
        if _INT_PATTERN.match(text):
            try:
                return int(text)
            except ValueError:
                pass
        try:
            return float(text)
        except ValueError:
            return text

    def input_columns(self, fields, uuid_column):
        # Older Jarvis exports contain a JSON audit column, never a parameter.
        return [name for name in (self._selected_variables or fields)
                if name != uuid_column and name != DATABASE_KEY]

    def _iter_records(self, rows=None, start=1) -> Iterator[dict[str, Any]]:
        uuid_idx = self._columns.get(self._uuid_column_resolved)
        selected_idx = []
        for col in self.input_columns(self._columns, self._uuid_column_resolved):
            if col not in self._columns:
                raise ValueError(f"CSV required column not found: {col}")
            selected_idx.append((col, self._columns[col]))
        for row_index, row in enumerate(self._source_rows() if rows is None else rows, start):
            if row_index <= int(self._runtime_csv_cursor):
                continue
            self._runtime_csv_cursor = row_index
            params: dict[str, Any] = {}
            for key, col_idx in selected_idx:
                raw_value = row[col_idx] if col_idx < len(row) else ""
                params[key] = self._coerce_cell(raw_value)
            if self._selectionexp and not evaluate_selection(
                self._selectionexp,
                params,
                context=self._expression_context,
            ):
                if self._selection_rejected():
                    return
                continue
            source_uuid = None
            if uuid_idx is not None and uuid_idx < len(row):
                source_uuid = str(row[uuid_idx]).strip() or None
            if source_uuid:
                effective_uuid = source_uuid
            else:
                digest = hashlib.sha256(
                    f"csv:{self._csv_path}:{row_index}".encode("utf-8")
                ).hexdigest()
                effective_uuid = (
                    f"{digest[0:8]}-{digest[8:12]}-{digest[12:16]}-"
                    f"{digest[16:20]}-{digest[20:32]}"
                )
            yield {
                "row_index": row_index,
                "source_uuid": source_uuid,
                "uuid": effective_uuid,
                "params": params,
            }

    def propose_next(self) -> Sample | None:
        if self._records_exhausted:
            return None
        if not hasattr(self, "_record_iter"):
            self._record_iter = iter(self._iter_records())
        try:
            record = next(self._record_iter)
        except StopIteration:
            if self._management_draining:
                return None
            self._records_exhausted = True
            self._row_count = self._runtime_csv_cursor
            return None
        self._runtime_csv_cursor = int(record["row_index"])
        sample = self._build_sample([])
        sample.sample_index = self._accepted_index
        self._accepted_index += 1
        sample.uuid = str(record["uuid"])
        sample.opera_params = dict(record["params"])
        return self._remember(sample)

    def log_settings_rows(self) -> list[tuple[str, Any]]:
        """Settings rows for the sampler log (Jarvis-Books Docs/Jarvis-HEP/specs/logging-spec.md S2)."""
        rows: list[tuple[str, Any]] = [
            ("file", self._csv_path),
            ("columns", ", ".join(self._selected_variables) if self._selected_variables else "all"),
            ("uuid column", self._uuid_column_resolved or "none (derived from row number)"),
        ]
        if self._selectionexp:
            rows.append(("selection", self._selectionexp))
        return rows

    def log_summary_rows(self) -> list[tuple[str, Any]]:
        """Summary rows for the sampler log (Jarvis-Books Docs/Jarvis-HEP/specs/logging-spec.md S10)."""
        rows_read = int(self._runtime_csv_cursor)
        rows: list[tuple[str, Any]] = [
            ("file", self._csv_path),
            ("rows read", rows_read),
            ("points submitted", int(self._accepted_index)),
        ]
        if self._selectionexp:
            rows.append(("rows skipped by selection", rows_read - int(self._accepted_index)))
        return rows

    def log_stop_reason(self) -> str | None:
        return "end of file reached" if self._records_exhausted else None

    def _source_state(self) -> dict[str, Any]:
        return {
            "cursor_row_index": self._runtime_csv_cursor,
            "logical_records": True,
            "exhausted": self._records_exhausted,
            "source_fingerprint": self._source_fingerprint,
        }

    def _source_position(self) -> int:
        return self._runtime_csv_cursor

    def _restore_source_state(self, state: Mapping[str, Any]) -> None:
        if state["source_fingerprint"] != self._source_fingerprint:
            raise ValueError("CSV source file changed")
        cursor = state["cursor_row_index"]
        if type(cursor) is not int or cursor < 0 or type(state["exhausted"]) is not bool:
            raise ValueError("invalid CSV source cursor")
        if hasattr(self, "_record_iter"):
            delattr(self, "_record_iter")
        if self._row_count is None:
            # Validate only the saved prefix and reuse the open reader for replay.
            rows = self._source_rows(validate=True)
            try:
                for _ in range(cursor):
                    if next(rows, None) is None:
                        raise ValueError("ambiguous CSV source cursor beyond EOF")
                if state["exhausted"] and next(rows, None) is not None:
                    raise ValueError("invalid CSV end of file")
                self._check_blank_cursor(state, cursor)
            except BaseException:
                rows.close()
                raise
            if state["exhausted"]:
                self._row_count = cursor
            else:
                self._record_iter = self._iter_records(rows, cursor + 1)
        else:
            if cursor > self._row_count or (state["exhausted"] and cursor != self._row_count):
                raise ValueError("invalid CSV source cursor")
            self._check_blank_cursor(state, cursor)
        self._runtime_csv_cursor = cursor
        self._records_exhausted = state["exhausted"]

    def _check_blank_cursor(self, state, cursor):
        if (not state.get("logical_records") and self._first_blank is not None
                and cursor >= self._first_blank):
            raise ValueError("ambiguous CSV source cursor across blank records")


__all__ = ["CSVSampler"]
