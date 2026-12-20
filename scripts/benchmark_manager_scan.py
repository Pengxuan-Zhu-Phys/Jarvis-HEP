"""End-to-end Jarvis scan. Run with python -m scripts.benchmark_manager_scan > runs.jsonl."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
import tempfile
import time

import yaml

ROOT = Path(__file__).resolve().parents[1]
CARD = ROOT / ".github/reviews/2026-12-20/baseline/egg.yaml"
CASES = [("egg", 4000, 1), ("egg", 8000, 8), ("egg", 8000, 32), ("profile", 800, 4)]


def one(case, n, workers, candidate=False, five=False, cli=False):
    import jarvishep2
    from jarvishep2.runtime.core import Jarvis2Core
    from jarvishep2.sampling.completion_sampler import CompletionSampler
    from jarvishep2.database import SimpleHDF5Writer

    if Path(jarvishep2.__file__).resolve().parents[1] != ROOT:
        raise RuntimeError("Wrong checkout")
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        port = sock.getsockname()[1]
    cfg = yaml.safe_load(CARD.read_text())
    cfg["Scan"]["name"] = "speed"
    cfg["EnvReqs"]["V2"].update(
        workers=workers,
        # Archive admission requires actual sample buckets in both variants.
        store_samples=(case in {"admission", "slow"}),
        batch_size=64,
        redis=dict(host="127.0.0.1", port=port, db=0),
        factory=dict(watchdog=dict(enabled=True)),
    )
    if case in {"admission", "slow"}:
        cfg["EnvReqs"]["V2"]["factory"]["archive_backpressure"] = {"enabled": True}
    delays = []
    gate_events = []
    if case in {"admission", "slow"}:
        from jarvishep2.queue.redis_queue import RedisQueue

        change = RedisQueue.set_archive_admission

        def track_gate(queue, action, **kw):
            result = change(queue, action, **kw)
            if result:
                gate_events.append((action, time.monotonic()))
            return result

        RedisQueue.set_archive_admission = track_gate
    if case == "slow":
        from jarvishep2.io.database import RollingHDF5Writer

        commit = RollingHDF5Writer.commit_batch

        def delayed(writer):
            start_delay = time.monotonic()
            time.sleep(0.025)
            result = commit(writer)
            delays.append(time.monotonic() - start_delay)
            return result

        RollingHDF5Writer.commit_batch = delayed
        cfg["EnvReqs"]["V2"]["archiver"] = {"mode": "thread", "batch_size": 64}
    if case == "thread":
        cfg["EnvReqs"]["V2"]["archiver"] = {"mode": "thread"}
    sampling = cfg["Sampling"]
    sampling["Bounds"]["point_number"] = n
    if case == "grid":
        sampling["Method"] = "Grid"
        sampling["Bounds"].pop("point_number")
        for var, size in zip(sampling["Variables"], (n // 2, 2)):
            var["distribution"]["parameters"] = {"min": 0, "max": 1, "num": size}
    if case == "profile":
        sampling["Nuisance"] = dict(
            method="Profile1D",
            max_attempt=8,
            variables=[
                dict(
                    name="t",
                    distribution={
                        "type": "Flat",
                        "parameters": {"min": 0.0, "max": 1.0},
                    },
                )
            ],
            log_likelihood=[{"name": "L", "expression": "(t-0.4)**2"}],
            target_mode="min",
            rerun_physics=True,
        )
    Path(".jarvis-project.json").write_text("{}")
    Path("task.yaml").write_text(yaml.safe_dump(cfg))
    metrics = {"case": case, "workers": workers, "limit": n}
    core = team = out = None
    if cli:
        from jarvishep2.client import main
        from jarvishep2.logging import shutdown_jarvis_logging
        from jarvishep2.runtime.factory import TaskFactory

        # Observe the actual CLI-created Core. Never inject a factory here.
        run_core = Jarvis2Core.run

        def observed(instance, **kw):
            nonlocal core, team, out
            core = instance
            team = core.factory
            out = run_core(instance, **kw)
            return out

        Jarvis2Core.run = observed
        argv = ["run", "task.yaml", "--skip-draw-flowchart", "--silence"]
        if five:
            argv.append("--manager-team")
        metrics["argv"] = list(argv)
    else:
        core = Jarvis2Core()
        core.load_task_yaml("task.yaml")
        core.config.update(skip_draw_flowchart=True, skip_render_plots=True)
        if candidate:
            from jarvishep2.management.team import CandidateFactory, FiveManagerFactory

            team = FiveManagerFactory() if five else CandidateFactory()
            core.factory = team
    metrics["managers"] = 5 if five else (4 if candidate else 0)
    original = CompletionSampler.run_distributed

    def timed(self, *args, **kw):
        if cli:
            from jarvishep2.management.team import FiveManagerFactory

            expected = FiveManagerFactory if five else TaskFactory
            if type(core.factory) is not expected:
                raise RuntimeError("CLI selected the wrong factory")
            metrics["factory"] = type(core.factory).__name__
        if candidate and (
            not team.ready or self.redis._general_manager is not team.manager
        ):
            raise RuntimeError("team inactive")
        if case in {"admission", "slow"} and not self.redis._dispatch_epoch:
            raise RuntimeError("archive admission inactive")
        if five and (
            not team.archive_manager.thread.is_alive()
            or team.archive_manager.writer is not core.archiver
        ):
            raise RuntimeError("archive supervision inactive")
        metrics["codec"] = self.redis._codec
        start = time.perf_counter()
        result = original(self, *args, **kw)
        metrics["scan"] = time.perf_counter() - start
        if case in {"admission", "slow"}:
            metrics["paused"] = bool(self.redis._dispatch_has_paused)
            metrics["gate_events"] = [
                (act, round(when - start, 4)) for act, when in gate_events
            ]
            metrics["commit_sec_during_scan"] = sum(delays)
        return result

    CompletionSampler.run_distributed = timed
    start = time.perf_counter()
    if cli:
        status = main(argv)
        shutdown_jarvis_logging()
        if status or out is None or "factory" not in metrics:
            raise RuntimeError(f"CLI scan failed ({status})")
        logged = "Manager Team active" in Path(core.info["jarvis_log"]).read_text()
        if logged != five:
            raise RuntimeError("incorrect CLI activation marker")
    else:
        out = core.run(write_run_summary=False)
    metrics.update(
        wall=time.perf_counter() - start,
        submitted=out.submitted,
        archived=out.archived,
        exit=out.exit_code,
    )
    if case == "slow":
        if len(delays) < n // 64:
            raise RuntimeError("slow writer inactive")
        metrics.update(delayed_batches=len(delays), delay_ms=25)
    if candidate:
        if not team.closed or not team.inspections or team.manager.error:
            raise RuntimeError("team failed to drain")
        metrics["inspections"] = team.inspections
    if five:
        archive = team.archive_manager
        if (
            not archive.stopped
            or not archive.inspections
            or archive.error
            or not archive.sealed
            or archive.records != n
        ):
            raise RuntimeError("archive supervision incomplete")
        metrics.update(archive_checks=archive.inspections, restarts=archive.restarts)
    rows = SimpleHDF5Writer(
        str(Path("outputs/speed/DATABASE/samples.hdf5").resolve())
    ).read_records()
    metrics.update(
        count=len(rows),
        unique=len({row["uuid"] for row in rows}),
        failed=sum(row["status"] != "Completed" for row in rows),
    )
    metrics["hash"] = hashlib.sha256(
        json.dumps(
            sorted((r["uuid"], r["x"], r["y"], r["z"], r["LogL"]) for r in rows)
        ).encode()
    ).hexdigest()
    metrics["rate"] = len(rows) / metrics["scan"]
    if (
        out.exit_code
        or metrics["failed"]
        or not (n == len(rows) == metrics["unique"] == out.submitted == out.archived)
    ):
        raise RuntimeError(metrics)
    Path("metrics.json").write_text(json.dumps(metrics))


def run(case, n, w, candidate=False, five=False, cli=False):
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        env = dict(
            os.environ,
            PYTHONPATH=str(ROOT),
            JARVIS_REDIS_NOTICE_STATE=str(root / "redis-notice"),
            JARVIS_SAMPLERS_HOME=str(root / "registry"),
            JARVIS_SCAN_REF_REGISTRY=str(root / "refs.json"),
            JARVIS_OPERAS_CURVE_CACHE_ROOT=str(root / "cache"),
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
        )
        child = subprocess.run(
            [
                sys.executable,
                "-m",
                "scripts.benchmark_manager_scan",
                *(["--candidate"] if candidate or five else []),
                *(["--five"] if five else []),
                *(["--cli"] if cli else []),
                "--child",
                case,
                str(n),
                str(w),
            ],
            env=env,
            cwd=root,
            capture_output=True,
            text=True,
            timeout=180,
        )
        if child.returncode:
            raise RuntimeError(child.stdout[-1500:] + child.stderr[-2500:])
        return json.loads((root / "metrics.json").read_text())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--label", default="base")
    parser.add_argument("--candidate", action="store_true")
    parser.add_argument(
        "--cli",
        action="store_true",
        help="compare Jarvis run with and without --manager-team",
    )
    parser.add_argument("--paired", action="store_true")
    parser.add_argument(
        "--five", action="store_true", help="compare four against five managers"
    )
    parser.add_argument(
        "--vs-legacy", action="store_true", help="use the original factory as control"
    )
    parser.add_argument(
        "--slow",
        action="store_true",
        help="inject a 25 ms delay into every 64-row commit",
    )
    parser.add_argument("--points", type=int)
    parser.add_argument("--warmup", action="store_true")
    parser.add_argument(
        "--admission", action="store_true", help="run the B09 scan only"
    )
    parser.add_argument("--workers", type=int, nargs="+")
    parser.add_argument("--child", nargs=3, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.cli:
        args.vs_legacy = True
        args.five = args.five or args.paired or args.candidate
    if args.child:
        case, n, w = args.child
        if not Path.cwd().is_relative_to(Path(tempfile.gettempdir()).resolve()) or any(
            Path.cwd().iterdir()
        ):
            raise RuntimeError("child requires an empty temporary directory")
        one(case, int(n), int(w), args.candidate or args.five, args.five, args.cli)
    else:
        for rep in range(0 if args.warmup else 1, args.rounds + 1):
            scenarios = [("admission", 2048, 8)] if args.admission else CASES
            for item in [("slow", 2048, 8)] if args.slow else scenarios:
                if args.workers and item[2] not in args.workers:
                    continue
                if args.points:
                    item = (item[0], args.points, item[2])
                variants = (
                    [False, True] if args.paired else [args.candidate or args.five]
                )
                if rep % 2 == 0:
                    variants.reverse()
                hashes = set()
                for candidate in variants:
                    result = run(
                        *item,
                        candidate=candidate or (args.five and not args.vs_legacy),
                        five=args.five and candidate,
                        cli=args.cli,
                    )
                    hashes.add(result["hash"])
                    if rep == 0:
                        continue
                    print(
                        json.dumps(
                            dict(
                                rev=args.label,
                                rep=rep,
                                candidate=candidate,
                                variant={0: "legacy", 4: "team", 5: "five"}[
                                    result["managers"]
                                ],
                                **result,
                            )
                        ),
                        flush=True,
                    )
                if len(hashes) != 1:
                    raise RuntimeError("paired records differ")
