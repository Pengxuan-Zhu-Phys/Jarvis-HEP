"""Read-only evidence about archived samples. Never start or repair a scan."""

from __future__ import annotations

import json
import math
import os
import shlex
import sys
from collections import Counter
from collections.abc import Mapping
from pathlib import Path

from jarvishep2.calculator_modes import expand_calculator_modes
from jarvishep2.cli.help import JarvisArgumentParser
from jarvishep2.cli.scan_result import database_dir, execution_evidence, failure_examples
from jarvishep2.versioning import get_runtime_version


def _outputs(card):
    """Declared observables only. Do not infer quantities from file names."""
    for module in (card.get("Operas") or {}).get("Modules") or []:
        yield from module.get("output") or []
    modules = (card.get("Calculators") or {}).get("Modules")
    for module in expand_calculator_modes(modules):
        for output in (module.get("execution") or {}).get("output") or []:
            yield from output.get("variables") or []


def _records(paths):
    from jarvishep2.io.database import _open_hdf5_readonly

    for path in paths:
        with _open_hdf5_readonly(path) as db:
            rows = db["records"]
            for start in range(0, len(rows), 512):
                for raw in rows[start:start + 512]:
                    record = json.loads(raw)
                    if not isinstance(record, dict):
                        raise ValueError(f"Expected an object in {path}")
                    yield record


def _absent(value):
    return value is None or (isinstance(value, str) and not value.strip()) or (
        isinstance(value, float) and not math.isfinite(value)
    )


def _quality_limit_mib():
    value = os.environ.get("JARVIS_AUTO_QUALITY_MIB", "128")
    if not value.isascii() or not value.isdecimal() or len(value) > 9:
        raise ValueError("JARVIS_AUTO_QUALITY_MIB must be a non-negative integer in MiB")
    return int(value)


def result_report(config, *, check=False, auto=False):
    from jarvishep2.io.database import discover_samples_hdf5_shards
    from jarvishep2.io.resume_index import DiskSet, insert

    root = database_dir(config, check)
    paths = discover_samples_hdf5_shards(str(root))
    if not paths:
        raise FileNotFoundError(f"No archived sample shards under {root}")
    # A normal run must not acquire an unbounded second pass over a large scan.
    if auto:
        limit = _quality_limit_mib()
        if not limit or sum(Path(p).stat().st_size for p in paths) > limit * 1024**2:
            return None
    card = getattr(config, "raw_task_card", config)
    names = sorted({b["name"] for b in _outputs(card) if isinstance(b, Mapping) and b.get("name")})
    present = Counter()
    statuses = Counter()
    seen: set[str] | DiskSet = set()
    duplicates = missing_uuid = rows = finite = 0
    expect_logl = bool((card.get("Sampling") or {}).get("LogLikelihood"))
    try:
        for row in _records(paths):
            rows += 1
            statuses[str(row.get("status", "unknown"))] += 1
            for name in names:
                if not _absent(row.get(name)):
                    present[name] += 1
            uuid = str(row.get("uuid") or "")
            if not uuid:
                missing_uuid += 1
            elif uuid in seen:
                duplicates += 1
            else:
                seen = insert(seen, uuid)
            value = row.get("LogL")
            if isinstance(value, (float, int)) and math.isfinite(value):
                finite += 1
    finally:
        if isinstance(seen, DiskSet):
            seen.close()
    missing = {name: rows - present[name] for name in names if present[name] < rows}
    problems = []
    transitions = None
    summary_path = root / "sampler_summary.json"
    if not check and summary_path.is_file():
        try:
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            if (isinstance(summary, dict) and summary.get("method") == (card.get("Sampling") or {}).get("Method")
                    and isinstance(summary.get("chains"), list)):
                transitions = {k: summary[k] for k in ("n_chains", "n_iters", "total_proposed", "total_accepted")
                               if isinstance(summary.get(k), int)}
        except (OSError, ValueError):
            problems.append("Could not read sampler_summary.json. Check sampler progress separately.")
    execution = execution_evidence(config, check, paths, rows)
    finished = execution.get("finished_normally")
    if finished is False:
        problems.append(f"Scan {execution['status']}. The archive is incomplete.")
    elif finished is not True:
        problems.append("No matching final execution record. Verify completion separately.")
    if not rows:
        problems.append("Archive contains no samples.")
    if missing:
        problems.append("Missing or non-finite observables. Check output.entry, selections and module logs.")
    if expect_logl and finite < rows:
        problems.append("Some LogL values are missing or non-finite. Check likelihood inputs and intentional exclusions.")
    if duplicates or missing_uuid:
        problems.append("Check repeated or absent sample UUIDs across shards.")
    if not names and not expect_logl:
        problems.append("No explicit output bindings or likelihood to verify. Inspect the archive manually.")
    examples = []
    if statuses["Failed"]:
        problems.append("Archived samples include failures.")
        examples = execution.get("failure_examples")
        if examples is None and config.get("task_root"):
            examples = failure_examples(config)
        if not examples:
            problems.append("No recent failure message found. Inspect worker-*.log and factory.log.")
    failed = (not rows or finished is False or statuses["Failed"] == rows
              or (expect_logl and not finite) or any(n == rows for n in missing.values()))
    quality = "failed" if failed else "review" if problems else "passed"
    return {
        "command": "agent results", "kind": "agent.results", "contract_version": 1,
        "installed_version": get_runtime_version(), "ok": not failed,
        "scan_name": config["scan_name"], "mode": "check" if check else "run",
        "database_dir": str(root), "shards": len(paths), "archived": rows,
        "planned_points": execution.get("planned_points"), "finished_normally": finished,
        "execution_status": execution.get("status"), "run_id": execution.get("run_id"),
        "failure_examples": examples or [],
        "failure_scope": "Up to three messages from recent scan logs. Counts are log occurrences, "
                         "not totals across the archive. Workers can share logs across runs and checks.",
        "statuses": dict(statuses), "duplicate_uuids": duplicates, "missing_uuids": missing_uuid,
        "observables": {name: {"valid": present[name], "fraction": present[name] / rows if rows else None}
                        for name in names},
        "missing_observables": missing, "likelihood_declared": expect_logl,
        "finite_logl_fraction": finite / rows if rows else None,
        "result_quality": quality, "findings": problems,
        "mcmc_summary": transitions,
        "count_note": ("Transitions can exceed evaluated rows when proposals are rejected outside the prior. "
                       "Use chain_history.csv to review transitions. Evaluations can include rejected proposals."
                       if transitions else "Check archives accumulate across invocations. The plan covers the latest check."
                       if check else "Planned points count candidates before selection. Adaptive totals may be unknown."),
        "scope": "All archived rows for this scan name and mode against the current card. "
                 "Check run identity and expected counts separately. Conditional outputs and -inf can be intentional. "
                 "This does not establish execution success, convergence or physical correctness.",
    }


def _summary(data):
    lines = [f"Archive quality {data['result_quality']} ({data['mode']}, {data['archived']} rows)"]
    lines.append(f"Execution {data['execution_status']}, planned points = {data['planned_points']}")
    if data["failure_examples"]:
        lines.append(data["failure_scope"])
        for item in data["failure_examples"]:
            lines.append(f"{item['occurrences']} × {item['message']} ({item['log_path']})")
    if data["mcmc_summary"]:
        lines.append(f"MCMC summary = {data['mcmc_summary']}")
    lines.append(data["count_note"])
    if data["likelihood_declared"]:
        lines.append(f"Finite LogL fraction = {data['finite_logl_fraction']}")
    for name, stats in data["observables"].items():
        lines.append(f"{name!r} present and finite where numeric = {stats['valid']}/{data['archived']}")
    return "\n".join([*lines, *data["findings"]])


def show_result_paths(config, *, check):
    from jarvishep2.logging import scan_logs_dir

    root = database_dir(config, check)
    csv = root / "samples.csv"
    shards = next(root.glob("samples.*.csv"), None)
    result = root / "samples*.csv" if shards else csv if csv.is_file() else root
    print(f"Results -> {result}", file=sys.stderr)
    print(f"Logs -> {scan_logs_dir(config['task_root'], config['scan_name'])}", file=sys.stderr)


def show_result_hint(config, task, *, check, examples=None):
    """A best-effort CLI postscript cannot change the runtime outcome."""
    show_result_paths(config, check=check)
    argv = ["Jarvis", "agent", "results", str(task), *(["--check"] if check else []), "--json"]
    try:
        data = result_report(config, check=check, auto=True)
        if data is not None:
            print(f"Archive quality -> {data['result_quality']}", file=sys.stderr)
            for finding in data["findings"]:
                print(finding, file=sys.stderr)
            examples = examples or data["failure_examples"]
        else:
            print(f"Automatic quality check skipped (JARVIS_AUTO_QUALITY_MIB={_quality_limit_mib()}).",
                  file=sys.stderr)
    except Exception as exc:
        print(f"Archive quality unavailable ({exc}).", file=sys.stderr)
    if examples:
        print("Recent failure examples (counts from log excerpts)", file=sys.stderr)
        for item in examples:
            print(f"{item['occurrences']} × {item['message']} ({item['log_path']})", file=sys.stderr)
    print("Inspect archived results with " + shlex.join(argv), file=sys.stderr)


class _Parser(JarvisArgumentParser):
    def error(self, message):
        raise ValueError(message)


def build_results_parser():
    parser = _Parser(prog="Jarvis agent results", add_help=False, allow_abbrev=False,
                     description="Read HDF5 results and completion evidence. Exit 1 for incomplete scans, all-failed rows, empty archives or wholly missing declared data. Review unknown completion or partial gaps even on exit 0.")
    parser.add_argument("task_yaml", nargs="?", help="Task YAML used for the scan (required)")
    parser.add_argument("--check", action="store_true", help="Read DATABASE/test from Jarvis check only")
    parser.add_argument("--json", action="store_true", help="Emit one JSON quality report")
    parser.add_argument("-h", "--help", action="store_true", help="Show this message and exit.")
    return parser


def dispatch_results(argv):
    from jarvishep2.task_config import load_task_yaml

    parser = build_results_parser()
    code = 2
    try:
        args = parser.parse_args(argv)
        if args.help:
            help_text = parser.format_help()
            print(json.dumps({"command": "agent results", "ok": True, "contract_version": 1, "help": help_text},
                             indent=2) if args.json else help_text)
            return 0
        if not args.task_yaml:
            raise ValueError("Provide the task YAML path.")
        config = load_task_yaml(args.task_yaml)
        code = 1
        data = result_report(config, check=args.check)
        if not data["ok"]:
            incomplete = data["finished_normally"] is False
            data["error"] = {"type": "incomplete" if incomplete else "quality_failed",
                             "message": " ".join(data["findings"]),
                             "hint": "Check scan progress and checkpoint availability." if incomplete else
                                     "Inspect failure_examples, output bindings and filters."}
        code = 0 if data["ok"] else 1
        message = _summary(data) + "\n" + data["scope"]
    except Exception as exc:
        if code == 2 and isinstance(exc, OSError) and not isinstance(exc, FileNotFoundError):
            code = 1
        hint = "Use Jarvis agent results --help. Check the task path, scan name and --check mode."
        data = {"command": "agent results", "kind": "agent.results", "ok": False, "contract_version": 1,
                "error": {"type": "usage_error" if code == 2 else "archive_error",
                          "message": str(exc), "hint": hint}}
        message = f"{exc}\n{hint}"
    if any(arg == "--json" or arg.startswith("--json=") for arg in argv):
        print(json.dumps(data, indent=2, allow_nan=False))
    else:
        print(message, file=sys.stderr if code else sys.stdout)
    return code
