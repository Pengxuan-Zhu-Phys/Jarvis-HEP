#!/usr/bin/env python3
"""Jarvis CLI surface: argv router (D25.9).

Help chrome lives in ``jarvishep2.cli.help``, project tools in
``jarvishep2.cli.project``, and validate/run/check/convert in
``jarvishep2.cli.run``. ``main()`` remains the entry point.
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import math
import os
import shlex
import sys
from typing import Any

from jarvishep2.cli.help import (
    JarvisArgumentParser as JarvisArgumentParser,
    build_parser,
    build_project_help_parser as build_project_help_parser,
)
from jarvishep2.cli.project import dispatch_project
from jarvishep2.cli.run import (
    _emit_load_diagnostic,
    _log_outcome as _log_outcome,
    dispatch_convert,
    dispatch_run,
    dispatch_validate,
)
from jarvishep2.references import render_references
from jarvishep2.run_outcome import EXIT_OK, EXIT_RUN_FAILED, EXIT_USAGE

_SUBCOMMANDS = frozenset(
    {
        "run",
        "check",
        "validate",
        "man",
        "download-manual",
        "agent",
        "convert",
        "monitor",
        "plot",
        "gen-plot-yaml",
        "portal",
        "operas",
        "project",
        "sampler",
        "ps",
        "kill",
        "redis",
    }
)

def _command_token(argv: list[str]) -> str | None:
    """Return the first bare word, before ``--`` and skipping options."""
    for token in argv:
        if token == "--":
            return None
        if token.startswith("-"):
            continue
        return token
    return None


def _help_requested(argv: list[str]) -> bool:
    """True when ``-h`` or ``--help`` appears before ``--``."""
    for token in argv:
        if token == "--":
            return False
        if token in {"-h", "--help"}:
            return True
    return False


def normalize_argv(argv: list[str] | None) -> list[str]:
    """Rewrite explicit legacy flags into subcommands.

    A bare path is not a run alias. Help
    requests are decided in ``main`` before this rewrite.
    """
    args = list(sys.argv[1:] if argv is None else argv)
    if not args:
        return args
    head = args[0]
    if head in _SUBCOMMANDS or head.startswith("-"):
        return args

    if "--plot" in args:
        rest = [a for a in args[1:] if a != "--plot"]
        return ["plot", head, *rest]
    if "--validate" in args:
        rest = [a for a in args[1:] if a != "--validate"]
        return ["validate", head, *rest]
    if "--convert" in args:
        rest = [a for a in args[1:] if a != "--convert"]
        return ["convert", head, *rest]
    return args


def _mode_conflict_message(modes: list[str]) -> str:
    return (
        "conflicting CLI intents: "
        + ", ".join(modes)
        + "; use a single subcommand "
        "(run|check|validate|convert|monitor|plot|gen-plot-yaml|portal|operas|project)"
    )


def resolve_intent(args: argparse.Namespace) -> tuple[str, argparse.Namespace]:
    """Normalize subcommand + legacy flags into one intent name.

    Raises SystemExit-ready ValueError with usage semantics for conflicts.
    """
    if getattr(args, "pid", None) is not None:
        raise ValueError(
            "--pid is not implemented and has been retired; "
            "use `Jarvis monitor` (Redis) or attach by scan outputs"
        )

    command = getattr(args, "command", None)
    legacy_modes: list[str] = []
    if args.monitor:
        legacy_modes.append("monitor")
    if args.plot:
        legacy_modes.append("plot")
    if getattr(args, "validate", False):
        legacy_modes.append("validate")
    if getattr(args, "convert", False):
        legacy_modes.append("convert")

    if command:
        if legacy_modes:
            conflict = [command, *legacy_modes]
            if len(set(conflict)) > 1:
                raise ValueError(_mode_conflict_message(sorted(set(conflict))))
        return str(command), args

    if len(legacy_modes) > 1:
        raise ValueError(_mode_conflict_message(sorted(legacy_modes)))
    if len(legacy_modes) == 1:
        return legacy_modes[0], args
    raise ValueError(
        "Provide a subcommand "
        "(run|check|validate|convert|monitor|plot|portal|operas|project). "
        "See Jarvis -h."
    )


def run_monitor(
    *,
    factory: Any | None = None,
    redis: Any | None = None,
    calculator_names: list[str] | None = None,
    calculator_slots: dict[str, int] | None = None,
) -> int:
    from jarvishep2.dashboard import attach_reader, format_monitor_view

    reader = attach_reader(
        factory=factory,
        redis=redis,
        calculator_names=calculator_names,
        calculator_slots=calculator_slots,
    )
    view = reader.read()
    if not view.has_active_scan():
        print("No active scan found.", file=sys.stderr)
        return EXIT_RUN_FAILED
    sys.stdout.write(format_monitor_view(view))
    return EXIT_OK


def dispatch_refs(*, as_json: bool = False) -> int:
    """Print the framework and built-in sampler citations without a task card."""
    from jarvishep2.versioning import render_logo_with_version

    if as_json:
        from dataclasses import asdict
        from jarvishep2.references import FRAMEWORK_REFERENCES, SAMPLER_REFERENCES
        print(json.dumps({"ok": True, "command": "refs",
                          "framework": [asdict(item) for item in FRAMEWORK_REFERENCES],
                          "samplers": [asdict(item) for item in SAMPLER_REFERENCES]}, indent=2))
    else:
        color = sys.stdout.isatty() and "NO_COLOR" not in os.environ
        sys.stdout.write(f"{render_logo_with_version(color=color)}\n\n{render_references()}")
    return EXIT_OK


def dispatch_version(*, as_json: bool = False) -> int:
    """Show the runtime banner and local ecosystem versions without scan init."""
    from jarvishep2.versioning import ecosystem_versions, render_logo_with_version

    rows = ecosystem_versions()
    if as_json:
        print(json.dumps({
            "ok": True, "command": "version", "name": "Jarvis-HEP",
            "version": rows[0]["version"], "ecosystem": rows,
        }, indent=2))
    else:
        from io import StringIO
        from rich import box
        from rich.align import Align
        from rich.cells import cell_len
        from rich.console import Console
        from rich.table import Table
        from rich.text import Text

        color = sys.stdout.isatty() and "NO_COLOR" not in os.environ
        buffer = StringIO()
        console = Console(file=buffer, force_terminal=color, color_system="truecolor" if color else None)
        logo = render_logo_with_version(color=color)
        logo_width = max(cell_len(line.rstrip()) for line in Text.from_ansi(logo).plain.splitlines())
        console.width = min(console.width, logo_width)
        table = Table(box=box.SIMPLE_HEAD, show_edge=False, padding=(0, 1),
                      header_style="dim", border_style="dim")
        table.add_column("Package", style="#73b8f4", no_wrap=True)
        table.add_column("Version", justify="right", no_wrap=True)
        for row in rows:
            release = Text(row["version"] or "not installed",
                           style="bold #b8ffe4" if row["version"] else "dim")
            table.add_row(row["name"], release)
        console.print(Align.right(table))
        print(f"{logo}\n\n{buffer.getvalue().rstrip()}")
    return EXIT_OK


def _calculator_pools_from_metadata(
    metadata: dict[str, Any],
) -> tuple[list[str] | None, dict[str, int] | None]:
    """INF-18 catalogue when present; otherwise SnapshotReader discovers names."""
    from jarvishep2.runtime_metadata import calculator_pools_from_metadata

    return calculator_pools_from_metadata(metadata)


def _want_monitor_tui() -> bool:
    stdout_tty = bool(getattr(sys.stdout, "isatty", lambda: False)())
    stdin_tty = bool(getattr(sys.stdin, "isatty", lambda: False)())
    return stdout_tty and stdin_tty


def dispatch_monitor(args: argparse.Namespace) -> int:
    scan_ref = str(getattr(args, "scan_ref", "") or "").strip()
    once = bool(getattr(args, "once", False))
    as_json = bool(getattr(args, "monitor_json", False))
    if as_json:
        once = True

    if not once and _want_monitor_tui():
        from jarvishep2.monitor import run_tui

        try:
            return int(run_tui(scan_ref=scan_ref or None))
        except ImportError as exc:
            print(
                "Jarvis monitor TUI requires the default Textual dependency. "
                f"Reinstall Jarvis-HEP with `pip install --upgrade Jarvis-HEP`. {exc}",
                file=sys.stderr,
            )

    return _dispatch_monitor_snapshot(scan_ref, as_json=as_json)


def _dispatch_monitor_snapshot(scan_ref: str, *, as_json: bool = False) -> int:
    from dataclasses import asdict
    from jarvishep2.dashboard import attach_reader, format_monitor_view
    from jarvishep2.monitor.scans import worker_inventory

    def failure(message: str, code: int) -> int:
        if as_json:
            json.dump({"ok": False, "reference": scan_ref, "error": {"message": message}}, sys.stdout)
            sys.stdout.write("\n")
        else:
            print(message, file=sys.stderr)
        return code

    from jarvishep2.process_cleanup import (
        list_active_scans,
        print_scan_table,
        resolve_scan_reference,
        runtime_metadata_for_scan,
    )

    scans = list_active_scans()
    if not scan_ref:
        if as_json:
            from jarvishep2.monitor.scans import list_scan_choices

            payload = [
                {
                    "reference": choice.reference,
                    "name": choice.name,
                    "control_pid": choice.control_pid,
                    "process_count": choice.process_count,
                    "pids": list(choice.pids),
                }
                for choice in list_scan_choices(lambda: scans)
            ]
            json.dump(payload, sys.stdout)
            sys.stdout.write("\n")
            return EXIT_OK
        print_scan_table(scans)
        return EXIT_OK
    try:
        scan = resolve_scan_reference(scan_ref, scans)
    except ValueError as exc:
        return failure(str(exc), EXIT_USAGE)
    metadata = runtime_metadata_for_scan(scan)
    if metadata is None:
        return failure("Unable to verify this scan's Redis runtime metadata.", EXIT_RUN_FAILED)
    if int(metadata.get("control_pid", -1)) not in {proc.pid for proc in scan.processes}:
        return failure("Redis runtime metadata does not match the selected control process.", EXIT_RUN_FAILED)
    redis_config = dict(metadata["redis"])
    names, slots = _calculator_pools_from_metadata(metadata)
    from jarvishep2.redis_queue import RedisQueue
    redis = RedisQueue(redis_config)
    try:
        redis.connect()
        workers = worker_inventory(scan)
        view = attach_reader(
            redis=redis,
            owner_ids=[row["worker_id"] for row in workers],
            workers=workers,
            calculator_names=names,
            calculator_slots=slots,
        ).read()
        if as_json:
            json.dump({"ok": True, "reference": scan.reference, "scan_name": scan.name, **asdict(view)}, sys.stdout)
            sys.stdout.write("\n")
        else:
            print(f"{scan.reference}: {scan.name}")
            sys.stdout.write(format_monitor_view(view))
        return EXIT_OK
    except Exception as exc:
        return failure(f"Unable to read Redis monitor snapshot: {exc}", EXIT_RUN_FAILED)
    finally:
        redis.close()


def dispatch_plot(plot_argv: list[str] | None = None) -> int:
    """Forward the complete Jarvis-PLOT CLI without duplicating its surface."""
    argv = list(plot_argv or [])
    if argv and not argv[0].startswith("-"):
        import yaml
        try:
            with open(argv[0], encoding="utf-8") as stream:
                card = yaml.safe_load(stream)
        except (OSError, yaml.YAMLError):
            card = None  # Preserve the downstream file/parse diagnostic.
        if isinstance(card, dict) and "DataSet" not in card and "Scan" in card and "Sampling" in card:
            import shlex
            print(
                "Jarvis plot needs a plotting YAML with a DataSet block; this file is a scan task card. "
                f"First run: Jarvis gen-plot-yaml {shlex.quote(argv[0])}. "
                "Then pass the generated plotting YAML to Jarvis plot.",
                file=sys.stderr,
            )
            return EXIT_USAGE
    try:
        from jarvisplot.client import main as plot_main
    except ImportError as exc:
        print(
            "JarvisPLOT is required for `Jarvis plot`. "
            "Install it with `pip install -U JarvisPLOT` "
            f"(or `pip install -e ../Jarvis-PLOT`). Detail: {exc}",
            file=sys.stderr,
        )
        return EXIT_USAGE
    try:
        return int(plot_main(argv))
    except KeyError as exc:
        if exc.args == ("DataSet",):
            print("Jarvis plot needs a plotting YAML containing a DataSet block. "
                  "For a scan task card, first run: Jarvis gen-plot-yaml TASK.yaml.", file=sys.stderr)
        else:
            print(f"Jarvis plot failed: {exc}", file=sys.stderr)
        return EXIT_RUN_FAILED
    except Exception as exc:
        print(f"Jarvis plot failed: {exc}", file=sys.stderr)
        return EXIT_RUN_FAILED


def dispatch_gen_plot_yaml(task_yaml: str) -> int:
    """Generate (but never render) JarvisPLOT YAML for one finished scan."""
    if not task_yaml:
        print("Task YAML is required (usage: Jarvis gen-plot-yaml TASK.yaml).", file=sys.stderr)
        return EXIT_USAGE
    from jarvishep2.core import Jarvis2Core
    from jarvishep2.task_config import TaskCardLoadError

    try:
        core = Jarvis2Core()
        core.load_task_yaml(task_yaml, validate=False)
        from jarvishep2.base import infer_project_root_from_task_result_dir
        from jarvishep2.plot_scene import emit_plot_scenes_from_run

        task_result_dir = str(core.config.get("task_result_dir") or "").strip()
        scan_name = str(core.config.get("scan_name") or "scan").strip() or "scan"
        if not task_result_dir:
            raise ValueError("task YAML does not resolve a task_result_dir")
        project_root = str(
            core.config.get("project_root") or core.config.get("task_root") or ""
        ).strip() or infer_project_root_from_task_result_dir(task_result_dir)
        written = emit_plot_scenes_from_run(
            task_result_dir,
            scan_name=scan_name,
            project_root=project_root,
            config=core.config,
        )
    except FileNotFoundError as exc:
        print(str(exc), file=sys.stderr)
        return EXIT_RUN_FAILED
    except TaskCardLoadError as exc:
        _emit_load_diagnostic(
            task_yaml=task_yaml, code=exc.code, message=str(exc),
            suggestion=exc.suggestion, example=exc.example, as_json=False,
        )
        return EXIT_USAGE
    except (ValueError, OSError) as exc:
        print(f"gen-plot-yaml failed: {exc}", file=sys.stderr)
        return EXIT_USAGE
    output = written.get("plot_yaml")
    if not output:
        print("No plot YAML could be generated: run outputs were not found.", file=sys.stderr)
        return EXIT_RUN_FAILED
    print(output)
    return EXIT_OK


def dispatch_portal(portal_argv: list[str] | None = None) -> int:
    """Forward to Jarvis-Portal's CLI with the **V2** registry surface.

    Interface matches standalone ``jportal``::

        Jarvis portal man
        Jarvis portal man json
        Jarvis portal man slha
        Jarvis portal file.yaml
        Jarvis portal -h
        Jarvis portal -v

    Convenience alias: ``Jarvis portal formats`` → ``man`` (list formats).
    """
    argv = list(portal_argv or [])
    if argv == ["formats"]:
        argv = ["man"]
    try:
        from jarvis_portal.cli import main as portal_main
        from jarvis_portal.v2 import create_default_registry as v2_registry
    except ImportError as exc:
        print(
            "Jarvis-Portal is required for `Jarvis portal`. "
            "Install with `pip install -U Jarvis-HEP-Portal` "
            f"(or `pip install -e ../Jarvis-Portal`). Detail: {exc}",
            file=sys.stderr,
        )
        return EXIT_USAGE
    try:
        return int(
            portal_main(
                argv,
                registry_factory=v2_registry,
                prog="Jarvis portal",
            )
        )
    except Exception as exc:
        print(f"Jarvis portal failed: {exc}", file=sys.stderr)
        return EXIT_RUN_FAILED


def dispatch_operas(operas_argv: list[str] | None = None) -> int:
    """Forward the complete Jarvis-Operas CLI without duplicating its surface."""
    try:
        from jarvis_operas.cli import main as operas_main
    except ImportError as exc:
        print(
            "Jarvis-Operas is required for `Jarvis operas`. "
            f"Detail: {exc}",
            file=sys.stderr,
        )
        return EXIT_USAGE
    try:
        return int(operas_main(list(operas_argv or [])))
    except Exception as exc:
        print(f"Jarvis operas failed: {exc}", file=sys.stderr)
        return EXIT_RUN_FAILED


def dispatch(args: argparse.Namespace) -> int:
    if bool(getattr(args, "version", False)):
        return dispatch_version()
    if bool(getattr(args, "refs", False)):
        return dispatch_refs()

    try:
        intent, args = resolve_intent(args)
    except ValueError as exc:
        print(str(exc), file=sys.stderr)
        return EXIT_USAGE

    if intent == "download-manual":
        from jarvishep2.cli.manual_download import run_download_manual

        return run_download_manual(args)
    if intent == "monitor":
        return dispatch_monitor(args)
    if intent == "redis":
        from jarvishep2.cli.redis import dispatch_redis

        return dispatch_redis(
            topic=str(getattr(args, "redis_command", None) or "info"),
            as_json=bool(getattr(args, "redis_json", False)),
        )
    if intent == "agent":
        from jarvishep2.cli.agent import dispatch_agent
        return dispatch_agent([])
    if intent == "plot":
        return dispatch_plot([])
    if intent == "gen-plot-yaml":
        return dispatch_gen_plot_yaml(str(getattr(args, "task_yaml", "") or ""))
    if intent == "portal":
        # Prefer argv passthrough via main(); this path is a thin fallback.
        return dispatch_portal([])
    if intent == "operas":
        return dispatch_operas([])
    if intent == "project":
        return dispatch_project([])
    if intent == "sampler":
        from jarvishep2.cli.sampler import dispatch_sampler

        return dispatch_sampler([])
    if intent == "ps":
        from jarvishep2.process_cleanup import list_running_jarvis_cli

        return int(list_running_jarvis_cli(args.scan_ref, as_json=args.ps_json))
    if intent == "kill":
        from jarvishep2.process_cleanup import kill_running_jarvis_cli

        return int(
            kill_running_jarvis_cli(
                scan_ref=getattr(args, "scan_ref", None),
                yes=bool(getattr(args, "yes", False)),
                force=not bool(getattr(args, "no_force", False)),
            )
        )
    if intent == "man":
        # Handled in main() via argv passthrough (same pattern as portal/operas).
        from jarvishep2.man import dispatch_man

        return dispatch_man([])
    if intent == "validate":
        task = getattr(args, "task_yaml", None)
        return dispatch_validate(
            str(task or ""),
            strict=bool(getattr(args, "strict", False)),
            as_json=bool(getattr(args, "validate_json", False)),
        )
    if intent == "convert":
        task = getattr(args, "task_yaml", None)
        return dispatch_convert(str(task or ""))
    if intent == "check":
        task = getattr(args, "task_yaml", None)
        raw_timeout = getattr(args, "timeout", None)
        check_timeout: float | None
        try:
            check_timeout = float(raw_timeout) if raw_timeout is not None else None
        except (TypeError, ValueError):
            check_timeout = None
        if check_timeout is not None and (not math.isfinite(check_timeout) or check_timeout <= 0):
            message = "--timeout must be a positive finite number of seconds."
            if args.run_json:
                _emit_json_usage(["check"], message)
            else:
                print(message, file=sys.stderr)
            return EXIT_USAGE
        return dispatch_run(
            str(task or ""),
            check_modules=True,
            as_json=args.run_json,
            skip_draw_flowchart=bool(getattr(args, "skip_draw_flowchart", False)),
            console_level=str(getattr(args, "console_level", "DEBUG") or "DEBUG"),
            silence=bool(getattr(args, "silence", False)),
            strict=bool(getattr(args, "strict", False)),
            skip_library_installation=bool(getattr(args, "skip_library_installation", False)),
            check_timeout=check_timeout,
        )
    if intent == "run":
        task = getattr(args, "task_yaml", None)
        return dispatch_run(
            str(task or ""),
            resume=bool(args.resume),
            check_modules=False,
            as_json=args.run_json,
            skip_render_plots=args.skip_render_plots,
            skip_draw_flowchart=bool(getattr(args, "skip_draw_flowchart", False)),
            console_level=str(getattr(args, "console_level", "WARNING") or "WARNING"),
            silence=bool(getattr(args, "silence", False)),
            debug=bool(getattr(args, "debug", False)),
            strict=bool(getattr(args, "strict", False)),
            skip_library_installation=bool(getattr(args, "skip_library_installation", False)),
        )

    print(f"Unknown intent: {intent}", file=sys.stderr)
    return EXIT_USAGE


def _emit_json_usage(argv: list[str], message: str) -> None:
    if argv[0] == "validate":
        _emit_load_diagnostic(
            task_yaml="", code="JV2-CLI-001", message=message,
            suggestion="Use an explicit task path and the documented validate options.",
            example="Jarvis validate path/to/task.yaml --json", as_json=True,
        )
    else:
        print(json.dumps({"ok": False, "command": argv[0], "exit_code": EXIT_USAGE,
                          "error": {"code": "usage_error", "message": message}}))


def main(argv: list[str] | None = None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    # Downloads are independent of the scan runtime and Redis onboarding.
    prefix = 0
    while prefix < len(raw) and raw[prefix] in {"--json", "--help", "-h", "--debug", "-d"}:
        prefix += 1
    if raw[prefix:prefix + 1] == ["download-manual"]:
        from jarvishep2.cli.manual_download import dispatch_download_manual

        return dispatch_download_manual(raw[prefix + 1:] + raw[:prefix])

    from jarvishep2.proc_title import control_title, set_process_title

    set_process_title(control_title())
    redis_reported = False
    try:
        if ("--json" in raw and {"-v", "-V", "--version"}.intersection(raw)
                and set(raw) <= {"-v", "-V", "--version", "--json"}):
            return dispatch_version(as_json=True)
        if "--refs" in raw and "--json" in raw and set(raw) <= {"--refs", "--json"}:
            return dispatch_refs(as_json=True)
        # Help is resolved on the original argv. An unknown word must not be
        # rewritten into ``run``/``validate``/``plot`` and then answer ``-h``.
        if _help_requested(raw) and _command_token(raw) not in _SUBCOMMANDS:
            build_parser().print_help(sys.stdout)
            return EXIT_OK
        if raw[:1] == ["refs"]:
            print("`Jarvis refs` has moved to `Jarvis --refs`.", file=sys.stderr)
            return EXIT_USAGE
        normalized = normalize_argv(raw)
        command = _command_token(normalized)
        wants_json = any(t == "--json" or t.startswith("--json=") for t in normalized)
        if command is not None and command not in _SUBCOMMANDS:
            message = f"Unknown command {command!r}."
            if command.lower().endswith((".yaml", ".yml")):
                message += f" To run a task, use Jarvis run {shlex.quote(command)}."
            message += " See Jarvis -h."
            if wants_json:
                _emit_json_usage(normalized, message)
            else:
                print(message, file=sys.stderr)
            return EXIT_USAGE
        # Dependency CLI tails are opaque. For HEP commands detect legacy intent
        # conflicts before argparse rejects flags placed after the subcommand.
        passthrough = {"plot", "portal", "operas", "project", "sampler", "man", "agent"}
        if normalized and raw[0] not in passthrough:
            tokens = normalized[:normalized.index("--")] if "--" in normalized else normalized
            modes = {token[2:] for token in tokens if token in {"--monitor", "--plot", "--validate", "--convert"}}
            command = next((token for token in tokens if not token.startswith("-")), None)
            if command in _SUBCOMMANDS:
                modes.add(command)
            if len(modes) > 1:
                message = _mode_conflict_message(sorted(modes))
                if wants_json:
                    _emit_json_usage(normalized, message)
                else:
                    print(message, file=sys.stderr)
                return EXIT_USAGE
        if normalized and normalized[0] == "agent":
            from jarvishep2.cli.agent import dispatch_agent
            return dispatch_agent(normalized[1:])
        # Manual center: own argparse (domains / --json / --code / --type).
        if normalized and normalized[0] == "man":
            from jarvishep2.man import dispatch_man

            return dispatch_man(normalized[1:])
        # Full jportal-compatible surface: do not let argparse eat portal args.
        if normalized and normalized[0] == "portal":
            return dispatch_portal(normalized[1:])
        # Full jplot-compatible surface: do not let argparse consume its args.
        if normalized and normalized[0] == "plot":
            return dispatch_plot(normalized[1:])
        # Full jopera-compatible surface: do not let argparse consume its args.
        if normalized and normalized[0] == "operas":
            return dispatch_operas(normalized[1:])
        # Project pack flags are free-form; pass through like portal.
        if normalized and normalized[0] == "project":
            return dispatch_project(normalized[1:])
        if normalized and normalized[0] == "sampler":
            from jarvishep2.cli.sampler import dispatch_sampler

            return dispatch_sampler(normalized[1:])
        diagnostics = io.StringIO()
        try:
            with contextlib.redirect_stderr(diagnostics) if wants_json else contextlib.nullcontext():
                args = build_parser().parse_args(normalized)
        except SystemExit as exc:
            if exc.code and wants_json:
                _emit_json_usage(normalized, diagnostics.getvalue().strip())
                return EXIT_USAGE
            raise
        status = dispatch(args)
        redis_reported = (
            getattr(args, "command", None) == "redis"
            and not args.version and not args.refs
        )
        return status
    finally:
        # Keep the onboarding hint after all normal command output. It is a
        # stderr diagnostic so commands such as ``Jarvis validate --json`` keep
        # stdout valid for scripts and other tools.
        try:
            from jarvishep2.redis_notice import emit_first_run_redis_notice

            if redis_reported:
                emit_first_run_redis_notice(show_hint=False)
            else:
                emit_first_run_redis_notice()
        except Exception:
            # A best-effort environment hint must never change Jarvis's exit
            # status or mask the real command error.
            pass


if __name__ == "__main__":
    raise SystemExit(main())
