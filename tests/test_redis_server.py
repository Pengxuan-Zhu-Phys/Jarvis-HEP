#!/usr/bin/env python3
"""Managed redis-server process title (Jarvis-Redis:<scan>)."""

from __future__ import annotations

import socket
import subprocess
import tempfile
import time
import unittest
from unittest import mock

from jarvishep2.proc_title import redis_title
from jarvishep2.redis_server import ManagedRedisServer, find_redis_server_binary, redis_port_open


def _free_port() -> int:
    sock = socket.socket()
    sock.bind(("127.0.0.1", 0))
    port = int(sock.getsockname()[1])
    sock.close()
    return port


@unittest.skipUnless(find_redis_server_binary(), "Redis-compatible server not installed")
class ManagedRedisServerTests(unittest.TestCase):
    def test_process_title_is_jarvis_redis_scan(self) -> None:
        port = _free_port()
        self.assertFalse(redis_port_open("127.0.0.1", port))
        with tempfile.TemporaryDirectory() as tmp:
            managed = ManagedRedisServer(
                host="127.0.0.1",
                port=port,
                scan_name="eggbox",
                work_dir=tmp,
            )
            started = managed.ensure(ready_timeout=10.0)
            self.assertTrue(started)
            self.assertTrue(managed.started_by_us)
            self.assertTrue(managed.is_reachable())
            assert managed.process is not None
            # Give redis a moment to rewrite its title (host:port suffix).
            time.sleep(0.2)
            cmd = subprocess.check_output(
                ["ps", "-p", str(managed.process.pid), "-o", "command="],
                text=True,
            ).strip()
            expected = redis_title(scan_name="eggbox")
            self.assertTrue(
                cmd.startswith(expected) or expected in cmd,
                msg=f"unexpected process title: {cmd!r}",
            )
            managed.stop()
            time.sleep(0.15)
            self.assertFalse(redis_port_open("127.0.0.1", port))

    def test_existing_listener_is_left_alone(self) -> None:
        port = _free_port()
        with tempfile.TemporaryDirectory() as tmp:
            first = ManagedRedisServer(
                host="127.0.0.1",
                port=port,
                scan_name="a",
                work_dir=tmp,
            )
            self.assertTrue(first.ensure())
            second = ManagedRedisServer(
                host="127.0.0.1",
                port=port,
                scan_name="b",
                work_dir=tmp,
            )
            self.assertFalse(second.ensure())
            self.assertFalse(second.started_by_us)
            first.stop()


class ManagedRedisLaunchFlagsTests(unittest.TestCase):
    def test_early_exit_reports_only_the_new_log_tail(self) -> None:
        from pathlib import Path

        with tempfile.TemporaryDirectory() as tmp:
            server = ManagedRedisServer(host="127.0.0.1", port=63991, work_dir=tmp)
            path = Path(tmp, "redis.log")
            path.write_text("old attempt\n")
            def launch(*args, **kwargs):
                with path.open("a") as stream:
                    stream.write("bind refused\n")
                return mock.Mock(returncode=7, poll=lambda: 7)
            with (mock.patch.object(server, "is_reachable", return_value=False),
                  mock.patch("jarvishep2.queue.redis_server.find_redis_server_binary", return_value="redis-server"),
                  mock.patch("jarvishep2.queue.redis_server.subprocess.Popen", side_effect=launch),
                  self.assertRaisesRegex(RuntimeError, "bind refused") as caught):
                server.ensure()
            self.assertNotIn("old attempt", str(caught.exception))

    def test_failed_ping_is_never_published_for_shutdown(self) -> None:
        from jarvishep2.core import Jarvis2Core

        core = Jarvis2Core()
        with mock.patch("jarvishep2.core.RedisQueue") as queue:
            queue.return_value.ping.side_effect = ConnectionError("connection lost")
            with self.assertRaisesRegex(RuntimeError, "connection lost"):
                core.init_redis(client=mock.Mock())
            self.assertIsNone(core.redis)
            queue.return_value.close.assert_called_once()

    def test_ensure_popen_uses_start_new_session(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            managed = ManagedRedisServer(
                host="127.0.0.1",
                port=63991,
                scan_name="flags",
                work_dir=tmp,
            )
            proc = mock.Mock()
            proc.poll.return_value = None
            proc.pid = 4242
            with (
                mock.patch.object(
                    managed,
                    "is_reachable",
                    side_effect=lambda: managed.process is not None,
                ),
                mock.patch(
                    "jarvishep2.queue.redis_server.find_redis_server_binary",
                    return_value="/usr/bin/redis-server",
                ),
                mock.patch(
                    "jarvishep2.queue.redis_server.subprocess.Popen",
                    return_value=proc,
                ) as popen,
                mock.patch.object(managed, "_ping_and_require_blmove"),
            ):
                started = managed.ensure(ready_timeout=1.0)
            self.assertTrue(started)
            self.assertTrue(managed.started_by_us)
            self.assertTrue(popen.call_args.kwargs.get("start_new_session"))


if __name__ == "__main__":
    unittest.main()
