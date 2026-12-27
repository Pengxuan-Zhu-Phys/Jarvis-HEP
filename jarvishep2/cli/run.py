#!/usr/bin/env python3
"""CLI adapters for validate / run / check / convert (D25.9)."""

from __future__ import annotations

import contextlib
import json
import os
import shlex
import sys
import traceback

from jarvishep2.logging import get_jarvis_logger
from jarvishep2.operas_units import UnitBridgeError
from jarvishep2.run_outcome import (
    EXIT_OK,
    EXIT_RUN_FAILED,
    EXIT_USAGE,
    RunOutcome,
)

def _log_outcome(outcome: RunOutcome) -> str:
    """Write the final run summary through the configured process logger."""
    logger = get_jarvis_logger("core")
    ncall = None
    if isinstance(outcome.extras, dict):
        ncall = outcome.extras.get("ncall")
    ncall_bit = f" ncall={ncall}" if ncall is not None else ""
    summary = (
        f"RunOutcome status={outcome.status} "
        f"submitted={outcome.submitted} completed={outcome.completed} "
        f"failed={outcome.failed} archived={outcome.archived}"
        f"{ncall_bit} "
        f"exit={outcome.exit_code}"
    )
    logger.info(summary)
    if outcome.error and outcome.status != "interrupted":
        logger.error(
            "RunOutcome error_type=%s error=%s",
            outcome.error_type,
            outcome.error,
        )
    return summary


def _manual_navigation(code: str) -> dict[str, object]:
    """Give agents a callable lookup without parsing prose or YAML paths.

    Code lookups avoid leaf fields and indexed paths, which are deliberately
    not accepted as man topics. Unknown/loading codes use the YAML overview.
    """
    from jarvishep2.man_codes import man_target_for_code

    argv = ["Jarvis", "man"]
    if man_target_for_code(code) is not None:
        argv.extend(["--code", code])
    else:
        argv.append("yaml")
    argv.append("--json")
    return {"manual_command": shlex.join(argv), "manual_argv": argv}


def _validation_issues(report):
    """Use the same actionable diagnostics for validate, run and check."""
    return [
        {
            "level": i.level, "code": i.code, "path": i.path, "message": i.message,
            "hint": i.hint, "suggestion": i.suggestion, "example": i.example,
            **({"jo_code": i.jo_code} if i.jo_code else {}),
            **_manual_navigation(i.code),
        }
        for i in report.issues
    ]


def _validation_metadata(*, completed: bool) -> dict[str, object]:
    """Describe the evidence supplied by a validation response."""
    return {
        "scope": "Task-card structure and available configuration semantics",
        "validation_completed": completed,
        "execution_performed": False,
        "runtime_success_verified": False,
        "physics_correctness_verified": False,
        "limitations": [
            "A passing report does not establish calculator availability, numeric execution, or scan completion.",
            "Dependency imports may initialize their own caches; no Redis, Workers, or task execution are started.",
        ],
    }


def _emit_load_diagnostic(
    *,
    task_yaml: str,
    code: str,
    message: str,
    suggestion: str,
    example: str | None,
    as_json: bool,
    field_path: str = "$",
    location: dict | None = None,
    related_locations: list | None = None,
) -> None:
    """Render pre-validation YAML/loading failures like normal diagnostics."""
    if as_json:
        print(json.dumps({
            "ok": False,
            "task_yaml": task_yaml,
            "scan_name": "",
            "metadata": _validation_metadata(completed=False),
            "issues": [{
                "level": "error", "code": code, "path": field_path,
                "message": message, "hint": None,
                "suggestion": suggestion, "example": example,
                **_manual_navigation(code),
                **({"location": location} if location else {}),
                **({"related_locations": related_locations} if related_locations else {}),
            }],
        }, indent=2, sort_keys=True))
        return
    print(f"Config validation failed (1 error, 0 warnings):\n"
          f"  [error] {code}  {field_path}\n"
          f"          {message}\n"
          f"          suggestion: {suggestion}", file=sys.stderr)
    if example:
        print("          example:\n" + "\n".join(
            f"            {line}" for line in example.splitlines()
        ), file=sys.stderr)


def dispatch_validate(
    task_yaml: str,
    *,
    strict: bool = False,
    as_json: bool = False,
    check_modules: bool | None = None,
) -> int:
    """Load + validate a task card; never start Redis or workers."""
    if not task_yaml:
        if as_json:
            _emit_load_diagnostic(
                task_yaml=task_yaml, code="JV2-CLI-001",
                message="Task YAML is required.",
                suggestion="Provide the task YAML path after Jarvis validate.",
                example="Jarvis validate path/to/task.yaml --json", as_json=True,
            )
        else:
            print("Task YAML is required.", file=sys.stderr)
        return EXIT_USAGE

    try:
        from jarvishep2.task_config import load_task_yaml

        config = load_task_yaml(task_yaml)
    except FileNotFoundError as exc:
        _emit_load_diagnostic(
            task_yaml=task_yaml, code="JV2-LOAD-001", message=str(exc),
            suggestion="Provide the path to an existing task YAML file.",
            example="Jarvis validate path/to/task.yaml", as_json=as_json,
        )
        return EXIT_RUN_FAILED
    except ValueError as exc:
        _emit_load_diagnostic(
            task_yaml=task_yaml,
            code=getattr(exc, "code", "JV2-LOAD-002"),
            message=str(exc),
            suggestion=getattr(exc, "suggestion", "Correct the task-card structure described in the error and validate again."),
            example=getattr(exc, "example", None),
            as_json=as_json,
            field_path=getattr(exc, "path", "$"),
            location=getattr(exc, "location", None),
            related_locations=getattr(exc, "related_locations", None),
        )
        return EXIT_USAGE
    except OSError as exc:
        _emit_load_diagnostic(
            task_yaml=task_yaml, code="JV2-LOAD-003", message=str(exc),
            suggestion="Check that the task YAML and its referenced default files are readable regular files.",
            example=None, as_json=as_json,
        )
        return EXIT_RUN_FAILED
    except Exception as exc:
        _emit_load_diagnostic(
            task_yaml=task_yaml, code="JV2-LOAD-004",
            message=f"Task loading could not complete ({type(exc).__name__}): {exc}",
            suggestion="Inspect the loader or dependency failure; the task has not been validated. Correct the failure and validate again.",
            example=None, as_json=as_json,
        )
        return EXIT_RUN_FAILED

    try:
        from jarvishep2.task_validation import (
            format_report,
            format_report_success,
            validate_task_config,
        )

        report = validate_task_config(
            config, strict=strict, check_modules=check_modules
        )
    except Exception as exc:
        _emit_load_diagnostic(
            task_yaml=task_yaml, code="JV2-VAL-001",
            message=f"Validation could not complete ({type(exc).__name__}): {exc}",
            suggestion="Inspect the validator or dependency failure; the task has not been validated. Correct the failure and validate again.",
            example=None, as_json=as_json,
        )
        return EXIT_RUN_FAILED
    from jarvishep2.cli.operator_hints import check_bindings
    bindings = check_bindings(config, report, strict=strict)
    if as_json:
        payload = {
            "operator_checks": bindings,
            "ok": report.ok,
            "task_yaml": str(config.get("task_yaml") or task_yaml),
            "scan_name": str(config.get("scan_name") or ""),
            "metadata": _validation_metadata(completed=True),
            "issues": _validation_issues(report),
        }
        print(json.dumps(payload, indent=2, sort_keys=True))
        return EXIT_OK if report.ok else EXIT_USAGE

    for binding in bindings:
        if binding.get("note"):
            print(f"{binding['path']} {binding['operator']!r}: {binding['note']}", file=sys.stderr)
    if report.ok:
        # Mirror run-path logging: explicit success line on stderr for humans.
        print(
            "Config validation successful. The task YAML meets the V2 contract.",
            file=sys.stderr,
        )
        if report.warnings() or report.notes():
            print(format_report(report), file=sys.stderr)
        else:
            # Keep format_report_success available for tests / quieter tooling.
            _ = format_report_success(report)
        return EXIT_OK

    print(format_report(report), file=sys.stderr)
    return EXIT_USAGE


def dispatch_convert(task_yaml: str) -> int:
    """Refresh DATABASE HDF5 → CSV snapshots when their source content changes."""
    if not task_yaml:
        print("Task YAML is required for convert.", file=sys.stderr)
        return EXIT_USAGE

    from jarvishep2.core import Jarvis2Core
    from jarvishep2.io.database import ArchiveBusyError
    from jarvishep2.task_config import TaskCardLoadError

    try:
        core = Jarvis2Core()
        # Post-run utility: path resolution only; skip full config gate.
        core.load_task_yaml(task_yaml, validate=False)
    except FileNotFoundError as exc:
        print(str(exc), file=sys.stderr)
        return EXIT_RUN_FAILED
    except TaskCardLoadError as exc:
        _emit_load_diagnostic(
            task_yaml=task_yaml, code=exc.code, message=str(exc),
            suggestion=exc.suggestion, example=exc.example, as_json=False,
        )
        return EXIT_USAGE
    except ValueError as exc:
        print(str(exc), file=sys.stderr)
        return EXIT_USAGE

    try:
        results = core.convert()
    except ArchiveBusyError as exc:
        print(str(exc), file=sys.stderr)
        return EXIT_RUN_FAILED
    if not results:
        return EXIT_RUN_FAILED

    if any(item.get("status") in {"converted", "skipped_unchanged"} for item in results):
        return EXIT_OK
    return EXIT_RUN_FAILED


@contextlib.contextmanager
def _runtime_output():
    """Reserve stdout for the final JSON, including when a child inherits fd 1."""
    saved = None
    if sys.stdout is sys.__stdout__ and sys.stdout.fileno() == 1:
        sys.stdout.flush()
        saved = os.dup(1)
        os.dup2(2, 1)
    try:
        with contextlib.redirect_stdout(sys.stderr):
            yield
    finally:
        if saved is not None:
            os.dup2(saved, 1)
            os.close(saved)


def dispatch_run(
    task_yaml: str,
    *,
    resume: bool = False,
    check_modules: bool = False,
    skip_draw_flowchart: bool = False,
    console_level: str = "WARNING",
    silence: bool = False,
    debug: bool = False,
    strict: bool = False,
    skip_library_installation: bool = False,
    check_timeout: float | None = None,
    as_json: bool = False,
    skip_render_plots: bool = False,
) -> int:
    from jarvis_hep_sampler.errors import PluginError
    from jarvishep2.cli.scan_result import database_dir, guard_fresh_run, save_execution
    from jarvishep2.core import Jarvis2Core
    from jarvishep2.sampler_catalog import SamplerRegistryPreflightError
    from jarvishep2.task_config import TaskCardLoadError
    from jarvishep2.task_validation import ConfigValidationError

    command = "check" if check_modules else "run"
    core = None
    details = {"command": command, "task_yaml": task_yaml}
    if debug:
        console_level = "DEBUG"

    try:
        with _runtime_output() if as_json else contextlib.nullcontext():
            if not task_yaml:
                raise ValueError("Task YAML is required.")
            core = Jarvis2Core()
            core.load_task_yaml(
                task_yaml, validate=True, strict=strict,
                check_modules=check_modules if check_modules else None,
                **({"resume": True} if resume else {}),
            )
            if isinstance(core.config, dict) and core.config.get("task_result_dir"):
                details.update(scan_name=core.config.get("scan_name"),
                               database_dir=str(database_dir(core.config, check_modules)),
                               logs_dir=core.info.get("logs_dir"))
            if not check_modules and not resume:
                guard_fresh_run(core)
            core.set_logging_options(console_level=console_level, silence=silence or as_json)
            core.set_skip_library_installation(skip_library_installation)
            if skip_draw_flowchart:
                core.config["skip_draw_flowchart"] = True
                core.info["skip_draw_flowchart"] = True
            if skip_render_plots:
                core.config["skip_render_plots"] = True

            if check_modules:
                outcome = core.check_modules(timeout=check_timeout)
            else:
                outcome = core.run(resume=resume)
            if not isinstance(outcome, RunOutcome):
                count = int(outcome or 0)
                outcome = RunOutcome(submitted=count, completed=count,
                                     status="success" if count > 0 else "failed")
            _log_outcome(outcome)
            if outcome.status == "interrupted" and not check_modules:
                details["resume_command"] = (
                    shlex.join(["Jarvis", "run", task_yaml, "--resume"])
                    if os.path.isfile(core.checkpoint_file()) else None
                )
            try:
                details.update(save_execution(core, outcome, check_modules))
            except OSError as exc:
                get_jarvis_logger("core").warning("Cannot save CLI execution outcome -> %s", exc)
                details["warning"] = str(exc)
    except (Exception, KeyboardInterrupt) as exc:
        # Resume and environment checks still run inside core.run(), before sampling.
        usage = isinstance(exc, (NotImplementedError, SamplerRegistryPreflightError)) or (
            isinstance(exc, ValueError) and (core is None or not core._execution_started)
        )
        if not as_json:
            if isinstance(exc, ValueError) and not usage:
                traceback.print_exc()
            elif isinstance(exc, TaskCardLoadError):
                _emit_load_diagnostic(
                    task_yaml=task_yaml, code=exc.code, message=str(exc),
                    suggestion=exc.suggestion, example=exc.example, as_json=False,
                )
            elif not isinstance(exc, (ValueError, RuntimeError, TimeoutError, OSError, PluginError)):
                raise
            elif not (isinstance(exc, UnitBridgeError) and getattr(exc, "logged", False)):
                print(str(exc) if usage else f"Run failed: {exc}", file=sys.stderr)
            return EXIT_USAGE if usage else EXIT_RUN_FAILED
        outcome = RunOutcome.from_exception(exc)
        code = EXIT_USAGE if usage else outcome.exit_code
        if isinstance(exc, ConfigValidationError):
            details["issues"] = _validation_issues(exc.report)
        print(json.dumps({**details, "ok": False, "status": outcome.status, "exit_code": code,
                          "finished_normally": False,
                          "error": {"type": outcome.error_type, "message": outcome.error}}))
        return code

    if as_json:
        payload = {**details, **outcome.to_dict(), "resumed": core._resume_policy == "resume"}
        if not outcome.ok:
            payload["error"] = {
                "type": outcome.error_type or outcome.status,
                "message": outcome.error or f"{outcome.failed} failed samples. Inspect the Worker logs.",
            }
        print(json.dumps(payload, allow_nan=False))
        return outcome.exit_code

    if not silence and outcome.status == "interrupted":
        from jarvishep2.cli.agent_results import show_result_paths
        print(f"{command.capitalize()} interrupted. Archived samples = {outcome.archived}.", file=sys.stderr)
        if details.get("database_dir"):
            show_result_paths(core.config, check=check_modules)
        if details.get("resume_command"):
            print("Resume -> " + details["resume_command"], file=sys.stderr)
        elif not check_modules:
            print("No saved checkpoint. Restart with a new Scan.name to preserve existing results.", file=sys.stderr)
    elif not silence and outcome.archived and isinstance(getattr(core, "config", None), dict):
        from jarvishep2.cli.agent_results import show_result_hint
        show_result_hint(core.config, task_yaml, check=check_modules, examples=details.get("failure_examples"))
    return int(outcome.exit_code)
