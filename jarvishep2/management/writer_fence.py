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


def _roster(root, *, required=True):
    path = root / "boot"
    if not required and not path.exists():
        return "", {}
    try:
        record = json.loads(path.read_text())
    except ValueError as exc:
        raise RuntimeError("invalid Calculator writer roster") from exc
    if (not isinstance(record, dict) or not isinstance(record.get("slots"), dict)
            or not isinstance(record.get("boot"), str)):
        raise RuntimeError("invalid Calculator writer roster")
    return record["boot"], record["slots"]


def _publish(root, boot, slots):
    from jarvishep2.sampling.sample_checkpoint import atomic_write_bytes

    atomic_write_bytes(str(root / "boot"), json.dumps(dict(boot=boot, slots=slots)).encode())


def _identity(stream):
    stat = os.fstat(stream.fileno())
    return [stat.st_dev, stat.st_ino, stat.st_size]


class WriterSlots:
    """One PID and birth time per slot. Only the Worker publishes them."""

    def __init__(self, directory, instance, size):
        if not directory:
            # Direct TaskFactory users have no on-disk restart fence.
            from multiprocessing import RawArray
            self.values = RawArray("i", size)
            self.births = RawArray("d", size)
            self.path = None
            return
        self.path = Path(directory) / (instance + ".timed.slots")
        with self.path.open("x+b") as stream:
            stream.truncate(size * 12)
            self._map(stream)
            # Only the controller changes the roster, serialized by its lease.
            # Publish before spawning. A crash earlier leaves an unlocked file.
            boot, slots = _roster(self.path.parent)
            slots[self.path.name] = _identity(stream)
            _publish(self.path.parent, boot, slots)

    def retire(self):
        """Called by the controller after proving the whole writer group stopped."""
        root = self.path.parent
        boot, slots = _roster(root)
        with self.path.open("rb") as stream:
            _lock(stream)
            if slots.pop(self.path.name) != _identity(stream):
                raise RuntimeError("Calculator writer file changed")
            _publish(root, boot, slots)
            self.path.unlink()

    def _map(self, stream):
        data = memoryview(mmap.mmap(stream.fileno(), 0))
        split = len(data) // 3
        self.values = data[:split].cast("i")
        self.births = data[split:].cast("d")

    def __getstate__(self):
        return self.path if self.path else (self.values, self.births)

    def __setstate__(self, path):
        if isinstance(path, tuple):
            self.path = None
            self.values, self.births = path
            return
        self.path = path
        self.stream = path.open("r+b")
        _lock(self.stream)
        if _roster(path.parent)[1].get(path.name) != _identity(self.stream):
            raise RuntimeError("unregistered Calculator writer")
        self._map(self.stream)

    def __len__(self):
        return len(self.values)

    def __getitem__(self, index):
        return self.values[index]

    def __setitem__(self, index, value):
        self.values[index] = value
        if value < 0:
            self.births[index] = 0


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

    def check_previous(self, *, required=False):
        previous, slots = _roster(self.root, required=required)
        boot = _boot()
        rebooted = bool(previous and boot and UUID(previous) != UUID(boot))
        self._retire(previous, slots, rebooted)
        _publish(self.root, boot, {})

    def retire_slots(self):
        self._retire(*_roster(self.root), False)

    def _retire(self, boot, slots, rebooted):
        paths = {p.name: p for p in self.root.iterdir() if p.suffix == ".slots"}
        if not rebooted and slots.keys() - paths.keys():
            raise RuntimeError("missing Calculator writer evidence")
        # Retire a file only after the lock and process checks. Unregister
        # before unlink so an interrupted cleanup remains restartable.
        for name, path in paths.items():
            with path.open("rb") as stream:
                _lock(stream)
                if not rebooted:
                    if name in slots and slots[name] != _identity(stream):
                        raise RuntimeError("Calculator writer file changed")
                    data = memoryview(stream.read())
                    if name.endswith(".timed.slots"):
                        if len(data) % 12:
                            raise RuntimeError("unverified Calculator writer layout")
                        data = data[:len(data) // 3]
                    pids = data.cast("i")
                    if len(pids) < 2 or not writer_pids_stopped(pids):
                        raise RuntimeError(f"Calculator writer still active: {path}")
                if name in slots:
                    del slots[name]
                    _publish(self.root, boot, slots)
                path.unlink()

    def close(self):
        if self.stream is not None:
            self.stream.close()
