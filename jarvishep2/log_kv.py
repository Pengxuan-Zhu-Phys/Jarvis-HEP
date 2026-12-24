#!/usr/bin/env python3
"""Key/value log formatting helpers for Jarvis-HEP V2."""

from __future__ import annotations

import textwrap
import time
import traceback
from typing import Any, Iterable


def is_expected_failure(exc: BaseException) -> bool:
    """True for failures whose message already says everything.

    A calculator command that exits non-zero or times out is reported with its
    command, folder and output; a Python traceback adds nothing there.
    """
    import asyncio
    import concurrent.futures

    from jarvishep2.async_subprocess import SubprocessExecutionError

    return isinstance(
        exc,
        (
            SubprocessExecutionError,
            TimeoutError,
            asyncio.TimeoutError,
            concurrent.futures.TimeoutError,
        ),
    )


def failure_traceback(exc: BaseException | str | None) -> str:
    """Traceback text for an unexpected failure, or ``""``.

    For loggers that cannot take ``exc_info`` (the per-sample log).
    """
    if not isinstance(exc, BaseException) or is_expected_failure(exc):
        return ""
    if exc.__traceback__ is None:
        return ""
    return "".join(traceback.format_exception(type(exc), exc, exc.__traceback__)).rstrip()


def format_duration(seconds: float) -> str:
    """V1-compatible ``HH:MM:SS.msc`` duration for progress heartbeats."""
    total = max(0.0, float(seconds))
    # Integer milliseconds also cover tiny durations represented as 1e-05;
    # slicing str(fraction) interpreted exponent digits as elapsed milliseconds.
    milliseconds = int(total * 1000)
    hours, remainder = divmod(milliseconds, 3600000)
    minutes, remainder = divmod(remainder, 60000)
    secs, millis = divmod(remainder, 1000)
    return f"{hours:02d}:{minutes:02d}:{secs:02d}.{millis:03d}"


def sample_failure_summary(lines: list[str]) -> str:
    """Read one Worker failure block, excluding point-specific paths and indices."""
    first = lines[0].strip() if lines else ""
    if not first.startswith("Command failed ["):
        return first[:320]
    fields = {}
    for line in lines[1:]:
        if not line.startswith("  "):
            break
        key, _, value = line.strip().partition("=")
        if key == "rc":
            fields["rc"] = value.partition(" ")[0]
            if "timeout=True" in value:
                fields["timeout"] = "True"
        elif key == "module":
            fields["module"] = value.partition(" pack_id=")[0]
        elif key in ("stderr", "stdout"):
            fields[key] = value[-240:]
            break
    if "module" not in fields or "rc" not in fields:
        return first[:320]
    return "Command failed " + " ".join(
        f"{key}={fields[key]}" for key in ("module", "rc", "timeout", "stderr", "stdout") if key in fields
    )


def format_command_header(command: str, cwd: str | None, *, stage: str) -> str:
    stage_label = {
        "install": "installation",
        "initialize": "initialize",
        "execution": "execution",
    }.get(stage)
    title = f"{stage_label} command" if stage_label else "command"
    return (
        f" Run {title} -> \n\t{command} \n"
        f" in path -> \n\t{cwd or '.'} \n Screen output -> \n"
    )


def format_command_summary(
    stage: str,
    command_index: int,
    *,
    returncode: int,
    duration_sec: float,
    output_bytes: int,
    stderr_bytes: int | None = None,
    timed_out: bool = False,
) -> str:
    if stderr_bytes is None:
        output = f"combined output -> {output_bytes}B"
    else:
        output = f"out -> {output_bytes}B \terr -> {stderr_bytes}B"
    timeout = " \t timeout -> 1" if timed_out else ""
    return (
        f" Command Summary -> [{stage}#{command_index:05d}] \n"
        f"\t rc -> {returncode} \t dur -> {duration_sec:.3f}s \t{output}{timeout}"
    )


class PermilleProgress:
    """Emit V1-style ‰ progress lines.

    Default: INFO for each ‰ change, WARNING at exact 1% milestones (permille % 10 == 0).
    Callers may lower both via ``level`` / ``milestone_level`` (e.g. archive drain → DEBUG).
    """

    def __init__(
        self,
        logger: Any,
        *,
        total: int,
        label: str = "samples finished",
        t0: float | None = None,
        level: str = "info",
        milestone_level: str | None = "warning",
    ) -> None:
        self._logger = logger
        self.total = max(0, int(total))
        self.label = str(label)
        self.t0 = float(time.time() if t0 is None else t0)
        self._permille = -1
        self._level = str(level or "info").strip().lower() or "info"
        # None → same as level (no special milestone escalation).
        if milestone_level is None:
            self._milestone_level = self._level
        else:
            self._milestone_level = (
                str(milestone_level).strip().lower() or self._level
            )

    def update(
        self,
        done: int,
        *,
        extra: str | None = None,
        force: bool = False,
    ) -> bool:
        """Log when the ‰ changes (or ``force``). Return True if a line was emitted."""
        if self.total <= 0:
            return False
        done_n = max(0, int(done))
        permille = min(1000, int(done_n / float(self.total) * 1000))
        if not force and permille == self._permille:
            return False
        self._permille = permille
        msg = "{}‰ of {}/{} {} in {}".format(
            permille,
            done_n,
            self.total,
            self.label,
            format_duration(time.time() - self.t0),
        )
        if extra:
            msg = f"{msg} ({extra})"
        if permille > 0 and permille % 10 == 0:
            emit = getattr(self._logger, self._milestone_level, None) or self._logger.info
        else:
            emit = getattr(self._logger, self._level, None) or self._logger.info
        emit(msg)
        return True


def _wrap_cell(text: str, width: int) -> list[str]:
    wrapped = textwrap.wrap(
        text or "",
        width=width,
        break_long_words=True,
        break_on_hyphens=False,
        drop_whitespace=False,
    )
    return wrapped or [""]


def format_two_column_log(
    title: str,
    rows: Iterable[tuple[str, Any]],
    *,
    max_width: int = 80,
    min_value_width: int = 16,
) -> str:
    """Render a compact two-column key/value block for logger output."""
    max_width = max(40, int(max_width))
    normalized = [(str(k), str(v)) for k, v in rows]
    if not normalized:
        return "\n".join(_wrap_cell(str(title), max_width))

    key_header = "Field"
    value_header = "Value"
    separator = " | "
    separator_width = len(separator)

    max_key_seen = max(len(key_header), *(len(k) for k, _ in normalized))
    max_key_width = max(8, max_width - separator_width - min_value_width)
    key_width = min(max_key_seen, max_key_width)
    value_width = max(1, max_width - separator_width - key_width)

    lines = list(_wrap_cell(str(title), max_width))
    lines.append(f"{key_header:<{key_width}}{separator}{value_header:<{value_width}}")
    lines.append(f"{'-' * key_width}{separator}{'-' * value_width}")

    for key, value in normalized:
        key_chunks = _wrap_cell(key, key_width)
        value_chunks = _wrap_cell(value, value_width)
        nline = max(len(key_chunks), len(value_chunks))
        for idx in range(nline):
            key_line = key_chunks[idx] if idx < len(key_chunks) else ""
            value_line = value_chunks[idx] if idx < len(value_chunks) else ""
            lines.append(f"{key_line:<{key_width}}{separator}{value_line:<{value_width}}")

    return "\n".join(lines)
