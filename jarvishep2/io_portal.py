#!/usr/bin/env python3
"""Thin bridge from Jarvis-HEP V2 calculator I/O to Jarvis-Portal.

Format adapters live in Portal. This module owns expression evaluation, registry
caching, context construction, and HEP-facing error messages.
"""

from __future__ import annotations

import asyncio
import threading
from concurrent.futures import Future, ThreadPoolExecutor
from contextvars import Context
from collections.abc import Mapping
from typing import Any

import numpy as np

from jarvishep2.expression import (
    ExpressionContext,
    MissingExpressionVariablesError,
)

_REGISTRY = None
_IO_EXPRESSIONS: ExpressionContext | None = None
_IO_OPERAS_LOADED = False


class UnsupportedIOTypeError(ValueError):
    """Raised when a calculator IO ``type`` has no registered Portal adapter."""


def _import_portal():
    """Import the **V2** Portal product surface (not V1 top-level factories)."""
    try:
        # Prefer explicit V2 interface package so V1/V2 surfaces never share factories.
        from jarvis_portal.context import IOContext  # type: ignore import-not-found
        from jarvis_portal.core.registry import (  # type: ignore import-not-found
            MissingAdapterError,
        )
        from jarvis_portal.v2 import (  # type: ignore import-not-found
            create_entry_point_registry,
        )
    except ImportError as exc:
        raise ImportError(
            "Calculator I/O requires Jarvis-HEP-Portal>=1.5.6. "
            "Install it with `pip install -U Jarvis-HEP-Portal`."
        ) from exc
    return IOContext, MissingAdapterError, create_entry_point_registry


def get_io_registry():
    """Return the process-local **V2** Portal registry (builtins + entry points)."""
    global _REGISTRY
    if _REGISTRY is not None:
        return _REGISTRY
    _, _, create_entry_point_registry = _import_portal()
    _REGISTRY = create_entry_point_registry()
    return _REGISTRY


def reset_io_registry_for_tests() -> None:
    """Drop the cached registry (test isolation only)."""
    global _REGISTRY
    _REGISTRY = None


def available_io_formats(direction: str | None = None) -> list[str]:
    """List format names registered for the given direction (or all)."""
    return get_io_registry().available_formats(direction)


def _format_expression_input_pairs(values: Mapping[str, Any]) -> str:
    """Render ``[x : 1.0, y : 2.0]`` like V1 sample-log Dump lines."""
    parts = [f"{key} : {value}" for key, value in values.items()]
    return ", ".join(parts)


def evaluate_io_expression(
    expression: str,
    values: Mapping[str, Any],
    *,
    context: ExpressionContext | None = None,
    logger: Any = None,
) -> Any:
    """Evaluate a cached Dump expression with the shared HEP expression semantics."""
    text = str(expression).strip()
    if not text:
        raise ValueError("IO expression must not be empty.")
    global _IO_EXPRESSIONS, _IO_OPERAS_LOADED
    if context is None:
        if _IO_EXPRESSIONS is None:
            _IO_EXPRESSIONS = ExpressionContext()
        if not _IO_OPERAS_LOADED:
            from jarvishep2.operas_functions import (
                build_operas_expression_context,
                expression_uses_operas_function,
            )

            if expression_uses_operas_function(text):
                _IO_EXPRESSIONS = build_operas_expression_context(required=True)
                _IO_OPERAS_LOADED = True
        context = _IO_EXPRESSIONS
    compiled = context.compile(text)
    numeric_values: dict[str, float] = {}
    missing: list[str] = []
    for name in compiled.variable_names:
        numeric = _coerce_numeric_param(values.get(name))
        if numeric is None:
            missing.append(name)
            continue
        numeric_values[name] = numeric
    if missing:
        raise ValueError(f"Dump expression '{text}' misses parameters: {sorted(missing)}")
    try:
        value = float(compiled.evaluate(numeric_values))
    except MissingExpressionVariablesError as exc:
        raise ValueError(
            f"Dump expression '{text}' misses parameters: {list(exc.missing)}"
        ) from exc
    if logger is not None:
        # V1 sample-log shape for Portal Dump evaluations.
        logger.info(
            "Evaluating: expression \n\t-> {} \n    with input \t -> [{}] "
            "\n    Output \t\t-> {}".format(
                text,
                _format_expression_input_pairs(numeric_values),
                value,
            )
        )
    return value


def _coerce_numeric_param(value: Any) -> float | None:
    if isinstance(value, bool):
        return float(int(value))
    if isinstance(value, (int, float, np.integer, np.floating)):
        return float(np.asarray(value).item() if isinstance(value, np.generic) else value)
    if isinstance(value, str):
        try:
            return float(value)
        except ValueError:
            return None
    return None


def build_io_context(
    *,
    sample_info: Mapping[str, Any] | None = None,
    pack_id: str | None = None,
    module: str | None = None,
    project_root: str | None = None,
    evaluate_expression=None,
    runtime_values: Mapping[str, Any] | None = None,
    logger: Any = None,
    for_portal: bool = True,
):
    """Construct a Portal ``IOContext`` from Worker/sample fields.

    When ``for_portal`` is True (default), ``sample_save_dir`` is **not** passed
    to Portal — SAMPLE save/copy is HEP ``FileOperation`` owned (DESIGN_PORTAL_IO).
    """
    IOContext, _, _ = _import_portal()
    info = dict(sample_info or {})
    sample_uuid = info.get("uuid")
    # Keep local knowledge of save_dir for HEP file ops; do not hand it to Portal
    # so Portal adapters never perform SAMPLE copies.
    sample_save_dir = None if for_portal else info.get("save_dir")
    if sample_save_dir is not None:
        sample_save_dir = str(sample_save_dir)
    if logger is None and "logger" in info:
        logger = info.get("logger")
    if evaluate_expression is not None:
        evaluator = evaluate_expression
    else:
        # Close over sample logger so Portal Dump lines land in Sample_running.log.
        def evaluator(expression: str, values: Mapping[str, Any], _logger=logger) -> Any:
            return evaluate_io_expression(expression, values, logger=_logger)

    return IOContext(
        logger=logger,
        sample_uuid=str(sample_uuid) if sample_uuid is not None else None,
        pack_id=str(pack_id) if pack_id is not None else None,
        sample_save_dir=sample_save_dir,
        project_root=project_root,
        module=module,
        evaluate_expression=evaluator,
        runtime_values=dict(runtime_values or {}),
    )


def apply_hep_io_save(
    *,
    source_path: str,
    sample_info: Mapping[str, Any] | None,
    module: str | None,
    spec: Mapping[str, Any],
    direction: str,
    file_ops: Any | None = None,
) -> str | None:
    """Run SAMPLE save/.temp policy via HEP FileOperation (not Portal)."""
    # Unsaved outputs still need a private .temp copy before pack reuse.
    if direction == "input" and not spec.get("save", False):
        return None
    info = sample_info or {}
    sample_save_dir = info.get("save_dir")
    if file_ops is not None and hasattr(file_ops, "save_io"):
        save_io = file_ops.save_io
    else:
        from jarvishep2.file_ops import apply_io_save_policy

        save_io = apply_io_save_policy
    saved = save_io(
        source_path=source_path,
        sample_save_dir=str(sample_save_dir) if sample_save_dir else None,
        module=module,
        spec=dict(spec),
        direction=direction,
    )
    # Profile probes share this collection across calculator info copies.
    if saved and "_profile_files" in info:
        info["_profile_files"].add(saved)
    return saved


def _normalize_type(spec: Mapping[str, Any]) -> str:
    raw = str(spec.get("type", "")).strip()
    if not raw:
        raise ValueError("Calculator IO spec requires a non-empty 'type' field.")
    return raw


def _adapter_spec(spec: Mapping[str, Any], *, path: str) -> dict[str, Any]:
    payload = dict(spec)
    payload["path"] = str(path)
    return payload


async def write_io_input(
    spec: Mapping[str, Any],
    data: Mapping[str, Any],
    *,
    context,
    path: str | None = None,
) -> dict[str, Any]:
    """Write one input file via Portal and return adapter observables."""
    format_name = _normalize_type(spec)
    resolved_path = str(path if path is not None else spec.get("path", ""))
    if not resolved_path:
        raise ValueError(f"IO input spec '{spec.get('name', '')}' requires a path.")
    registry = get_io_registry()
    _, MissingAdapterError, _ = _import_portal()
    try:
        adapter = registry.get(format_name, "input")
    except MissingAdapterError as exc:
        available = ", ".join(registry.available_formats("input")) or "none"
        raise UnsupportedIOTypeError(
            f"unknown IO type {format_name!r} for input; registered: {available}"
        ) from exc
    return await adapter.write_input(context, _adapter_spec(spec, path=resolved_path), dict(data))


async def read_io_output(
    spec: Mapping[str, Any],
    *,
    context,
    path: str | None = None,
) -> dict[str, Any]:
    """Read one output file via Portal and return observables."""
    format_name = _normalize_type(spec)
    resolved_path = str(path if path is not None else spec.get("path", ""))
    if not resolved_path:
        raise ValueError(f"IO output spec '{spec.get('name', '')}' requires a path.")
    registry = get_io_registry()
    _, MissingAdapterError, _ = _import_portal()
    try:
        adapter = registry.get(format_name, "output")
    except MissingAdapterError as exc:
        available = ", ".join(registry.available_formats("output")) or "none"
        raise UnsupportedIOTypeError(
            f"unknown IO type {format_name!r} for output; registered: {available}"
        ) from exc
    return await adapter.read_output(context, _adapter_spec(spec, path=resolved_path))


class _PortalExecutor(ThreadPoolExecutor):
    """Track even jobs submitted via run_in_executor without an asyncio Task."""

    def __init__(self) -> None:
        super().__init__(thread_name_prefix="JarvisPortal")
        self.pending: set[Future] = set()

    def submit(self, fn, /, *args, **kwargs):
        future = super().submit(Context().run, fn, *args, **kwargs)
        self.pending.add(future)
        future.add_done_callback(self.pending.discard)
        return future


class PortalLoops:
    """Worker-owned cache of idle loops, one per Calculator execution thread."""

    def __init__(self) -> None:
        self._idle: dict[threading.Thread, tuple[asyncio.AbstractEventLoop, _PortalExecutor]] = {}
        self._lock = threading.Lock()

    @staticmethod
    def _clean(loop: asyncio.AbstractEventLoop, executor: _PortalExecutor) -> bool:
        # asyncio exposes tasks publicly but not timers, callbacks or unfinished
        # executor work. Unknown loop implementations get one-shot semantics.
        return (
            not getattr(loop, "_ready", True)
            and not getattr(loop, "_scheduled", True)
            and not getattr(loop, "_asyncgens", True)
            and getattr(loop, "_default_executor", None) is executor
            and not executor.pending
            and not asyncio.all_tasks(loop)
        )

    @staticmethod
    def _discard(loop: asyncio.AbstractEventLoop, executor: _PortalExecutor) -> None:
        # Match asyncio.run's cleanup on the calling thread while the Calculator
        # still owns its pack, including Python 3.10 without asyncio.Runner.
        try:
            tasks = asyncio.all_tasks(loop)
            for task in tasks:
                task.cancel()
            if tasks:
                loop.run_until_complete(asyncio.gather(*tasks, return_exceptions=True))
            loop.run_until_complete(loop.shutdown_asyncgens())
            loop.run_until_complete(loop.shutdown_default_executor())
        finally:
            loop.close()
            # An adapter could have replaced the default executor.
            executor.shutdown(wait=True)

    def run(self, coro: Any) -> Any:
        thread = threading.current_thread()
        with self._lock:
            cached = self._idle.pop(thread, None)
        if cached is None:
            loop = asyncio.new_event_loop()
            executor = _PortalExecutor()
            loop.set_default_executor(executor)
        else:
            loop, executor = cached
        try:
            # A fresh Task inherits this call's context, never a previous sample's.
            result = loop.run_until_complete(coro)
            reusable = self._clean(loop, executor)
        except BaseException:
            self._discard(loop, executor)
            raise
        if reusable:
            with self._lock:
                self._idle[thread] = (loop, executor)
        else:
            self._discard(loop, executor)
        return result

    def close(self) -> None:
        """Called after the layer pool has joined. Only idle loops remain."""
        with self._lock:
            for loop, executor in self._idle.values():
                loop.close()
                executor.shutdown(wait=True)
            self._idle.clear()


def _run_coro_sync(coro: Any, loops: PortalLoops | None = None) -> Any:
    try:
        asyncio.get_running_loop()
    except RuntimeError:
        pass
    else:
        coro.close()
        raise RuntimeError(
            "Synchronous Portal I/O cannot run inside an active event loop; "
            "use the async write_io_input/read_io_output helpers instead."
        )
    return loops.run(coro) if loops is not None else asyncio.run(coro)


def write_io_input_sync(
    spec: Mapping[str, Any],
    data: Mapping[str, Any],
    *,
    context,
    path: str | None = None,
    loops: PortalLoops | None = None,
) -> dict[str, Any]:
    return _run_coro_sync(write_io_input(spec, data, context=context, path=path), loops)


def read_io_output_sync(
    spec: Mapping[str, Any],
    *,
    context,
    path: str | None = None,
    loops: PortalLoops | None = None,
) -> dict[str, Any]:
    return _run_coro_sync(read_io_output(spec, context=context, path=path), loops)


__all__ = [
    "UnsupportedIOTypeError",
    "apply_hep_io_save",
    "available_io_formats",
    "build_io_context",
    "evaluate_io_expression",
    "get_io_registry",
    "read_io_output",
    "read_io_output_sync",
    "reset_io_registry_for_tests",
    "write_io_input",
    "write_io_input_sync",
]
