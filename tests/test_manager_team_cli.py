"""Explicit run selection must not change the default or the task card."""

from unittest.mock import Mock, patch
import shutil

import pytest

from jarvishep2.cli.client import build_parser, main, normalize_argv
from jarvishep2.management.team import FiveManagerFactory
from jarvishep2.run_outcome import EXIT_OK, EXIT_RUN_FAILED, EXIT_USAGE, RunOutcome


@pytest.fixture
def core(monkeypatch):
    monkeypatch.setattr("jarvishep2.redis_notice.emit_first_run_redis_notice", Mock())
    monkeypatch.setattr("jarvishep2.proc_title.set_process_title", Mock())
    with patch("jarvishep2.core.Jarvis2Core") as cls:
        obj = cls.return_value
        obj.factory = None
        obj.config = {}
        obj.run.return_value = RunOutcome(
            submitted=1, completed=1, failed=0, archived=1
        )
        yield obj


@pytest.mark.parametrize(
    "argv,enabled",
    [
        (["run", "task.yaml"], False),
        (["run", "task.yaml", "--manager-team"], True),
        (["run", "--manager-team", "task.yaml"], True),
        (["task.yaml", "--manager-team"], True),
        (["a project/scan.yml", "--manager-team"], True),
    ],
)
def test_factory_selected_only_by_explicit_cli_flag(core, argv, enabled):
    assert main([*argv, "--silence"]) == EXIT_OK
    if enabled:
        assert type(core.factory) is FiveManagerFactory
    else:
        assert core.factory is None
    assert core.config == {}
    core.run.assert_called_once_with(resume=False)


def test_options_survive_and_next_invocation_is_legacy(core):
    assert (
        main(
            ["run", "task.yaml", "--manager-team", "--strict", "--resume", "--silence"]
        )
        == EXIT_OK
    )
    core.load_task_yaml.assert_called_once_with(
        "task.yaml", validate=True, strict=True, check_modules=None, resume=True
    )
    core.run.assert_called_once_with(resume=True)
    assert type(core.factory) is FiveManagerFactory
    core.factory = None
    assert main(["run", "task.yaml", "--silence"]) == EXIT_OK
    assert core.factory is None


def test_no_fallback_on_managed_error(core):
    core.run.side_effect = RuntimeError("stale pool")
    assert main(["run", "task.yaml", "--manager-team"]) == EXIT_RUN_FAILED
    assert type(core.factory) is FiveManagerFactory
    core.run.assert_called_once()


def test_load_failure_never_initializes_manager(core):
    core.load_task_yaml.side_effect = ValueError("invalid card")
    with patch("jarvishep2.management.team.FiveManagerFactory") as factory:
        assert main(["run", "task.yaml", "--manager-team"]) == EXIT_USAGE
    factory.assert_not_called()
    core.run.assert_not_called()


def test_only_run_offers_manager_team(core, capsys):
    assert main(["task.yaml"]) == EXIT_USAGE
    assert main(["typo", "--manager-team"]) == EXIT_USAGE
    assert normalize_argv(["task.yaml", "--", "--manager-team"]) == [
        "task.yaml",
        "--",
        "--manager-team",
    ]
    assert main(["task.yaml", "--validate", "--manager-team"]) == EXIT_USAGE
    for cmd in ("check", "validate"):
        with pytest.raises(SystemExit) as exc:
            build_parser().parse_args([cmd, "task.yaml", "--manager-team"])
        assert exc.value.code == EXIT_USAGE
    core.run.assert_not_called()
    core.check_modules.assert_not_called()
    with pytest.raises(SystemExit) as exc:
        build_parser().parse_args(["run", "--help"])
    assert exc.value.code == 0
    assert "--manager-team" in capsys.readouterr().out


@pytest.mark.slow
@pytest.mark.skipif(not shutil.which("redis-server"), reason="needs redis-server")
def test_cli_scan_uses_real_factories_and_drains():
    from scripts.benchmark_manager_scan import run

    old = run("egg", 128, 2, cli=True)
    new = run("egg", 128, 2, five=True, cli=True)
    assert old["managers"] == 0 and new["managers"] == 5
    assert new["archive_checks"] and new["inspections"]
    assert old["hash"] == new["hash"]
