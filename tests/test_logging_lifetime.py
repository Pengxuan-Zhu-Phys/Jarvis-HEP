"""A scan may outlive a short-lived stderr capture or be reconfigured in-process."""

from contextlib import redirect_stderr
import io
import logging
from pathlib import Path

import pytest

from jarvishep2.logging import (
    JARVIS_HEP_LOG_DOMAIN,
    get_jarvis_logger,
    setup_jarvis_logging,
    shutdown_jarvis_logging,
)
from jarvishep2.logging import toplevel


@pytest.mark.parametrize("queued", [False, True])
def test_console_capture_expires_while_scan_logger_survives(tmp_path, queued):
    expired = io.StringIO()
    live = io.StringIO()
    with redirect_stderr(expired):
        path = setup_jarvis_logging(log_dir=str(tmp_path), use_queue=queued)
    expired.close()
    with redirect_stderr(live):
        try:
            get_jarvis_logger("sampler.grid").warning("capture moved")
        finally:
            shutdown_jarvis_logging()
    assert "Logging error" not in live.getvalue()
    assert live.getvalue().count("capture moved") == 1
    assert Path(path).read_text().count("capture moved") == 1
    assert not live.closed


@pytest.mark.parametrize("queued", [False, True])
def test_teardown_drains_then_closes_its_own_handlers(tmp_path, queued):
    terminal = io.StringIO()
    domain = logging.getLogger(JARVIS_HEP_LOG_DOMAIN)
    external = logging.NullHandler()
    with redirect_stderr(terminal):
        path = setup_jarvis_logging(log_dir=str(tmp_path), use_queue=queued)
        installed = list(domain.handlers)
        listener = toplevel._state["listener"]
        sinks = list(listener.handlers) if listener else installed
        files = [h for h in sinks if isinstance(h, logging.FileHandler)]
        domain.addHandler(external)
        try:
            logger = get_jarvis_logger("core")
            for i in range(64):
                logger.info("pending record %d", i)
            shutdown_jarvis_logging()
            shutdown_jarvis_logging()
            assert not set(installed).intersection(domain.handlers)
            assert external in domain.handlers and not terminal.closed
            assert files and all(file.stream is None for file in files)
            assert Path(path).read_text().count("pending record") == 64
        finally:
            domain.removeHandler(external)
            external.close()
            shutdown_jarvis_logging()


def test_reconfigure_does_not_send_records_to_previous_scan(tmp_path):
    first = setup_jarvis_logging(log_path=str(tmp_path / "first.log"), console=False)
    logger = get_jarvis_logger("factory")
    logger.warning("first payload")
    second = setup_jarvis_logging(log_path=str(tmp_path / "second.log"), console=False)
    try:
        logger.warning("second payload")
    finally:
        shutdown_jarvis_logging()
    assert "first payload" in Path(first).read_text()
    assert "second payload" not in Path(first).read_text()
    assert "second payload" in Path(second).read_text()
    assert "first payload" not in Path(second).read_text()


def test_unavailable_terminal_keeps_file_sink(tmp_path):
    with redirect_stderr(None):
        path = setup_jarvis_logging(log_dir=str(tmp_path), use_queue=True)
        try:
            get_jarvis_logger("sampler").warning("file only")
        finally:
            shutdown_jarvis_logging()
    assert Path(path).read_text().count("file only") == 1
