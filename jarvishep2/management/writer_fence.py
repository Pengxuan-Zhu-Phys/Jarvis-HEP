"""Local crash evidence for Calculator runs. No per-call disk sync or Redis RPC."""

from __future__ import annotations

import fcntl
import json
import mmap
import os
from pathlib import Path
import struct
import subprocess
import sys
from uuid import UUID, uuid4

from jarvishep2.management.recovery import writer_pids_stopped


def _boot():
    # A reboot invalidates local PIDs, including an interrupted spawn (-1).
    try:
        if sys.platform == "darwin":
            return subprocess.check_output(
                ["/usr/sbin/sysctl", "-n", "kern.bootsessionuuid"], text=True
            ).strip()
        return Path("/proc/sys/kernel/random/boot_id").read_text().strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def _lock(stream):
    try:
        fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError as exc:
        raise RuntimeError(f"Calculator writer still active: {stream.name}") from exc
    # A late spawn may have opened the file just before retirement.
    if not os.path.samestat(os.fstat(stream.fileno()), os.stat(stream.name)):
        raise RuntimeError("Calculator writer file changed")


class WriterSlots:
    """Same PID layout as RawArray. Only the spawned Worker holds the lock."""

    def __init__(self, directory, instance, size):
        self.path = Path(directory) / (instance + ".slots")
        with self.path.open("x+b") as stream:
            stream.truncate(size * struct.calcsize("i"))
            self.values = memoryview(mmap.mmap(stream.fileno(), 0)).cast("i")

    def __getstate__(self):
        return self.path

    def __setstate__(self, path):
        self.path = path
        self.stream = path.open("r+b")
        _lock(self.stream)
        self.values = memoryview(mmap.mmap(self.stream.fileno(), 0)).cast("i")

    def __len__(self):
        return len(self.values)

    def __getitem__(self, index):
        return self.values[index]

    def __setitem__(self, index, value):
        self.values[index] = value


class WriterFence:
    """Serialize controllers even after Redis loss. Keep one stable lock inode."""

    def __init__(self, directory):
        self.root = Path(directory).resolve()
        self.stream = None

    def acquire(self):
        self.root.mkdir(parents=True, exist_ok=True)
        self.stream = (self.root / "control").open("a+")
        _lock(self.stream)
        self.stream.seek(0)
        content = self.stream.read()
        if content:
            identity = json.loads(content)
            if identity["host"] != os.uname().nodename:
                raise RuntimeError("Calculator writer evidence belongs to another host")
        else:
            identity = dict(host=os.uname().nodename, token=uuid4().hex)
            self.stream.write(json.dumps(identity))
            self.stream.flush()
            os.fsync(self.stream.fileno())
        return dict(identity, root=str(self.root))

    def check_previous(self):
        from jarvishep2.sampling.sample_checkpoint import atomic_write_bytes

        path = self.root / "boot"
        previous = path.read_text() if path.exists() else ""
        boot = _boot()
        rebooted = bool(previous and boot and UUID(previous) != UUID(boot))
        self.retire_slots(rebooted=rebooted)
        if boot != previous:
            atomic_write_bytes(str(path), boot.encode())

    def retire_slots(self, *, rebooted=False):
        # Do not treat an unreadable directory as having no writers.
        for path in self.root.iterdir():
            if path.suffix != ".slots":
                continue
            with path.open("rb") as stream:
                _lock(stream)
                if not rebooted:
                    pids = memoryview(stream.read()).cast("i")
                    if len(pids) < 2 or not writer_pids_stopped(pids):
                        raise RuntimeError(f"Calculator writer still active: {path}")
                path.unlink()

    def close(self):
        if self.stream is not None:
            self.stream.close()
