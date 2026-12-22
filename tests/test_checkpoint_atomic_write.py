"""Fixed point dataset durability and preservation of the previous recovery point."""

import fcntl
import os
import pickle
import stat

import pytest

from jarvishep2.sampling import sample_checkpoint as checkpoint


def test_checkpoint_fsync_precedes_atomic_replace_and_syncs_directory(
    tmp_path, monkeypatch
):
    path = tmp_path / "points-test.pickle"
    events = []
    real_fsync, real_replace = os.fsync, os.replace
    root = os.path.realpath(tmp_path)

    def under_test(target) -> bool:
        resolved = os.path.realpath(target)
        return resolved == root or resolved.startswith(root + os.sep)

    def fd_path(fd: int) -> str | None:
        # The patch is the process os module and stays active until fixture teardown.
        for candidate in (f"/proc/self/fd/{fd}", f"/dev/fd/{fd}"):
            try:
                return os.readlink(candidate)
            except OSError:
                continue
        getter = getattr(fcntl, "F_GETPATH", None)
        if getter is None:
            return None
        try:
            raw = fcntl.fcntl(fd, getter, b"\0" * 1024)
        except (OSError, ValueError):
            return None
        if isinstance(raw, bytes):
            raw = raw.split(b"\0", 1)[0].decode()
        return str(raw).split("\0", 1)[0] or None

    def fsync(fd):
        linked = fd_path(fd)
        if linked is not None and not under_test(linked):
            real_fsync(fd)
            return
        events.append("directory" if stat.S_ISDIR(os.fstat(fd).st_mode) else "file")
        real_fsync(fd)

    def replace(source, destination):
        if not under_test(destination):
            real_replace(source, destination)
            return
        assert events == ["file"]
        assert not path.exists()
        events.append("replace")
        real_replace(source, destination)

    monkeypatch.setattr(checkpoint.os, "fsync", fsync)
    monkeypatch.setattr(checkpoint.os, "replace", replace)
    checkpoint.atomic_pickle(str(path), {"cursor": 12})
    assert pickle.loads(path.read_bytes()) == {"cursor": 12}
    assert events == (
        ["file", "replace", "directory"] if os.name == "posix" else ["file", "replace"]
    )
    assert list(tmp_path.glob("*.tmp")) == []


def test_failed_state_save_preserves_previous_file_and_cleans_temp(subtests, tmp_path_factory):
    def fail(*args, **kwargs):
        raise OSError("injected save failure")

    stages = {
        "serialize": (checkpoint.pickle, "dump"),
        "fsync": (checkpoint.os, "fsync"),
        "replace": (checkpoint.os, "replace"),
    }
    for stage, (owner, name) in stages.items():
        with subtests.test(stage=stage), pytest.MonkeyPatch.context() as monkeypatch:
            tmp_path = tmp_path_factory.mktemp("case")
            path = tmp_path / "points-test.pickle"
            checkpoint.atomic_pickle(str(path), {"cursor": 12})
            before = path.read_bytes()
            monkeypatch.setattr(owner, name, fail)
            with pytest.raises(OSError, match="injected save failure"):
                checkpoint.atomic_pickle(str(path), {"cursor": 24})
            assert path.read_bytes() == before
            assert list(tmp_path.iterdir()) == [path]
