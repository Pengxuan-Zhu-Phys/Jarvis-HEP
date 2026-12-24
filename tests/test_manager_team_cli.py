"""The run command has one execution path and no architecture switches."""

from unittest.mock import Mock, patch
import shutil

import pytest

from jarvishep2.cli.client import build_parser, main, normalize_argv
from jarvishep2.run_outcome import EXIT_OK, EXIT_RUN_FAILED, EXIT_USAGE, RunOutcome


@pytest.fixture
def core(monkeypatch):
    monkeypatch.setattr("jarvishep2.redis_notice.emit_first_run_redis_notice", Mock())
    monkeypatch.setattr("jarvishep2.proc_title.set_process_title", Mock())
    with patch("jarvishep2.core.Jarvis2Core") as cls:
        obj = cls.return_value
        obj.factory = None
        obj._execution_started = False
        obj.config = {}
        obj.run.return_value = RunOutcome(
            submitted=1, completed=1, failed=0, archived=1
        )
        yield obj


@pytest.mark.parametrize("args", [
    ["run", "task.yaml", "--manager-team"],
    ["run", "--manager-team", "task.yaml"],
    ["task.yaml", "--manager-team"],
    ["task.yaml"],
    ["check", "task.yaml", "--manager-team"],
    ["validate", "task.yaml", "--manager-team"],
])
def test_architecture_switch_removed(core, args):
    assert normalize_argv(args) == args
    with pytest.raises(SystemExit) as exc:
        build_parser().parse_args(args)
    assert exc.value.code == EXIT_USAGE
    core.run.assert_not_called()


def test_run_help_has_no_architecture_switch(capsys):
    with pytest.raises(SystemExit) as exc:
        build_parser().parse_args(["run", "--help"])
    assert exc.value.code == 0
    assert "--manager-team" not in capsys.readouterr().out


def test_options_and_task_card_unchanged(core):
    assert main(["run", "task.yaml", "--strict", "--resume", "--silence"]) == EXIT_OK
    core.load_task_yaml.assert_called_once_with(
        "task.yaml", validate=True, strict=True, check_modules=None, resume=True
    )
    core.run.assert_called_once_with(resume=True)
    assert core.config == {}
    assert core.factory is None  # CLI delegates assembly to Core.


def test_no_fallback_on_managed_error(core):
    core.run.side_effect = RuntimeError("stale pool")
    assert main(["run", "task.yaml"]) == EXIT_RUN_FAILED
    core.run.assert_called_once()


def test_load_failure_never_starts_manager(core):
    core.load_task_yaml.side_effect = ValueError("invalid card")
    assert main(["run", "task.yaml"]) == EXIT_USAGE
    core.run.assert_not_called()


@pytest.mark.slow
@pytest.mark.skipif(not shutil.which("redis-server"), reason="needs redis-server")
def test_cli_scan_uses_real_managers_and_drains():
    from scripts.benchmark_manager_scan import run

    result = run("egg", 128, 2, cli=True)
    assert result["managers"] == 5 and result["factory"] == "TaskFactory"
    assert result["archive_checks"] and result["inspections"]
