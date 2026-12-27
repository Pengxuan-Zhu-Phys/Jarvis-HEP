"""Private Redis for spawn integration tests that execute manager Lua scripts."""
import socket
import tempfile
import unittest

from jarvishep2.queue.redis_server import ensure_local_redis, find_redis_server_binary


class ScanRedis:
    def __init__(self, config):
        self.directory = tempfile.TemporaryDirectory()
        self.server = ensure_local_redis(
            redis_config=config, work_dir=self.directory.name, force_start=True,
        )

    def shutdown(self):
        self.server.stop()

    def server_close(self):
        self.directory.cleanup()


def start_scan_redis():
    if not find_redis_server_binary():
        raise unittest.SkipTest("distributed scans require redis-server")
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        host, port = sock.getsockname()
    config = dict(host=host, port=port, db=0, managed=False)
    return ScanRedis(config), config


def wait_for_archived_checkpoint(config, control, *, minimum, total, timeout=60.0):
    """Wait for this Control's checkpoint and Archiver ACKs without opening its file."""
    import time

    from jarvishep2.management.general import BOARD
    from jarvishep2.queue.redis_queue import RedisQueue

    queue = RedisQueue(config)
    queue.connect()
    try:
        deadline = time.monotonic() + timeout
        rows = 0
        checkpoint = {}
        while time.monotonic() < deadline:
            if not control.is_alive():
                raise AssertionError(
                    f"Control {control.pid} exited ({control.exitcode}) before interruption "
                    f"(archived={rows}, checkpoint={checkpoint})"
                )
            checkpoint = queue.read_proc_board("checkpoint")
            if checkpoint.get("last_error") and int(checkpoint.get("parent_pid") or 0) == control.pid:
                raise AssertionError(f"Checkpoint publication failed: {checkpoint['last_error']}")
            if (int(checkpoint.get("parent_pid") or 0) == control.pid
                    and int(checkpoint.get("snapshots_written") or 0) > 0):
                # The same Redis server also hosted the uninterrupted baseline.
                # Match both boards to the live run before using its receipts.
                owner, count = queue.r.hmget(BOARD, "owner", "archive_rows")
                if owner and owner == checkpoint.get("owner"):
                    rows = int(count or 0)
                    if minimum <= rows < total:
                        return rows
            time.sleep(0.05)
        raise AssertionError(f"No checkpoint with {minimum} <= archived rows < {total} (saw {rows})")
    finally:
        queue.close()
