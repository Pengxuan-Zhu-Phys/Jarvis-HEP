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


def test_unchecked_call_keeps_selection_gate(tmp_path):
    module = shadow(tmp_path)
    module.should_run = Mock(return_value=False)
    module.execute({}, runtime_prepared=True)
    module._scheduler.run.assert_not_called()
    module.execute({}, runtime_prepared=True, selection_checked=True)
    module.should_run.assert_called_once()
    module._scheduler.run.assert_called_once()


def test_input_without_save_skips_ipc_but_output_stays_private():
    from jarvishep2.io_portal import apply_hep_io_save

    ops = Mock()
    for direction in ("input", "output"):
        apply_hep_io_save(source_path="file", sample_info={"save_dir": "dir"},
                          module="Demo", spec={"save": False}, direction=direction,
                          file_ops=ops)
    ops.save_io.assert_called_once()
    assert ops.save_io.call_args.kwargs["direction"] == "output"


@pytest.mark.parametrize("level", ["INFO", "ERROR"])
def test_raw_output_preserves_lines_and_terminal_boundaries(tmp_path, level, monkeypatch):
    from jarvishep2 import sample_logger
    from jarvishep2.async_subprocess import (
        AsyncSubprocessScheduler, SubprocessJob, SubprocessRuntimeConfig,
    )

    forwarded = Mock()
    monkeypatch.setattr(sample_logger, "_forward_sample_event", forwarded)
    path = tmp_path / "log"
    logger = SampleLogger.open(path, module="Demo", extra={
        "to_console": True, "console_level": level,
    })
    scheduler = AsyncSubprocessScheduler(SubprocessRuntimeConfig(max_concurrency=1, chunk_size=1024))
    long_line = "x" * 1300
    try:
        result = scheduler.run(SubprocessJob(
            cmd=f"printf 'first\\r\\n\\n{long_line}\\nlast'",
            stream_logger=logger,
            meta={"command_log_to_stream": True, "suppress_command_header": True,
                  "emit_command_summary": False},
        ))
        assert result.ok
        assert path.read_bytes() == f"first\n{long_line}\nlast\n".encode()
        if level == "INFO":
            assert [call.kwargs["message"] for call in forwarded.call_args_list] == [
                "first", long_line, "last",
            ]
    finally:
        scheduler.shutdown()
        logger.close()


def test_recovered_pack_invalidates_even_a_warm_worker_cache(tmp_path):
    module = shadow(tmp_path)
    stages = []
    module._run_stage_commands = lambda commands, stage: stages.append(stage)
    for rebuild in (False, True, False):
        if rebuild:
            module.invalidate_shadow()
        module.prepare_runtime({})
        module.execute({}, runtime_prepared=True)
    assert stages == ["install", "initialize", "install", "initialize", "initialize"]
