"""Regression tests for Calculator state reused across samples."""

from unittest.mock import Mock

import pytest

from jarvishep2.calculators.calculator import CalculatorModule
from jarvishep2.calculators import runtime_preparer
from jarvishep2.sample_logger import SampleLogger


def shadow(tmp_path):
    module = CalculatorModule("Demo", {
        "name": "Demo",
        "clone_shadow": True,
        "path": str(tmp_path / "@PackID"),
        "installation": ["build"],
        "initialization": ["initialize"],
        "execution": {"commands": ["run"]},
    })
    module.acquire_pack_id("001")
    module.attach_scheduler(Mock())
    return module


@pytest.mark.parametrize("failure", ["install", "initialize"])
def test_failed_preparation_detaches_sample_and_install_log(tmp_path, failure):
    module = shadow(tmp_path)

    def fail(commands, stage):
        if stage == failure:
            raise RuntimeError(stage)

    module._run_stage_commands = fail
    with pytest.raises(RuntimeError, match=failure):
        module.prepare_runtime({"uuid": "old", "logger": Mock()})
    assert module.logger is module._install_logger is None
    assert module.sample_info == {}
    module._run_stage_commands = Mock()
    new = Mock()
    module.prepare_runtime({"uuid": "new", "logger": new})
    assert module.logger is new.bind.return_value
    module.execute({"uuid": "new", "logger": new}, runtime_prepared=True)
    assert module.logger is None


def test_warm_pack_skips_stamp_and_install_log_but_initializes_each_sample(tmp_path, monkeypatch):
    read = Mock(wraps=runtime_preparer.read_install_stamp)
    monkeypatch.setattr(runtime_preparer, "read_install_stamp", read)
    opened = Mock(wraps=SampleLogger.open)
    monkeypatch.setattr(SampleLogger, "open", opened)
    for expected in (["install", "initialize", "initialize"], ["initialize", "initialize"]):
        module = shadow(tmp_path)
        stages = []
        module._run_stage_commands = lambda commands, stage: stages.append(stage)
        for _ in range(2):
            module.prepare_runtime({})
            module.execute({}, runtime_prepared=True)
        assert stages == expected
    assert read.call_count == opened.call_count == 2
    log = (tmp_path / "001" / "Installation_Demo-001.log").read_text()
    assert log.count("Start install") == log.count("Skip calculator install") == 1
