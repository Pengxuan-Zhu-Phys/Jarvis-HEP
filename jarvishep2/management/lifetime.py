"""Run-level interlocks. No files or directory checks on the per-Sample path."""

from __future__ import annotations

import json
import os
from pathlib import Path

from jarvishep2.management.general import BOARD, PERMIT
from jarvishep2.queue.redis_queue import CONTROL_LOCK


def _sync(directory):
    fd = os.open(directory, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


class DirectoryGuard:
    """Exclusive local markers beside physical directories, never inside a rebuilt tree."""

    def __init__(self, calculators):
        self.calculators = calculators
        self._owned = {}
        self._sealed = False

    def targets(self):
        from jarvishep2.calculators.runtime_preparer import (
            CalculatorSpec,
            install_control_path,
        )
        from jarvishep2.calculator_modes import mode_info

        controls = {}
        for module in self.calculators.modules:
            if not module.get("clone_shadow"):
                continue
            name = module["name"]
            file = install_control_path(CalculatorSpec.from_config(name, module))
            if file:
                path = Path(file).resolve()
                parent = (mode_info(module) or (name,))[0]
                if controls.setdefault(path, parent) != parent:
                    raise ValueError(f"shared install control: {path}")
        for path, name in controls.items():
            yield name, "control", str(path)
        guarded = set()
        for pool in self.calculators.pools.values():
            for pack, path in pool.paths.items():
                if path not in guarded:
                    guarded.add(path)
                    yield pool.name, pack, path

    def verify(self):
        if not self._sealed:
            raise RuntimeError("unsealed reservation")
        for path, payload in self._owned.items():
            if path.read_text(encoding="utf8") != payload:
                raise RuntimeError(f"directory ownership changed: {path}")

    def acquire(self):
        if self._owned or self._sealed:
            raise RuntimeError("guard already used")
        manager = self.calculators.manager
        try:
            for name, pack, value in self.targets():
                root = Path(value)
                marker = root.with_name(f".{root.name}.jarvis-owner")
                marker.parent.mkdir(parents=True, exist_ok=True)
                payload = json.dumps(
                    dict(epoch=manager.epoch, pool=name, pack=pack, path=value)
                )
                with marker.open("x", encoding="utf8") as stream:
                    stream.write(payload)
                    stream.flush()
                    os.fsync(stream.fileno())
                self._owned[marker] = payload
                _sync(marker.parent)
        except BaseException:
            # No Worker may be launched before all markers have been acquired.
            self._clear()
            raise
        self._sealed = True

    def _clear(self):
        for path, payload in list(self._owned.items()):
            if path.read_text(encoding="utf8") != payload:
                raise RuntimeError(f"directory ownership changed: {path}")
            path.unlink()
            _sync(path.parent)
            del self._owned[path]

    def cancel_reservation(self):
        """Release only our unpublished reservation, before any Worker exists."""
        cm = self.calculators
        if cm.client.exists(BOARD):
            raise RuntimeError("cannot cancel a published Calculator reservation")
        self.verify()
        self._clear()
        self._sealed = False

    def finish(self):
        cm = self.calculators
        manager = cm.manager
        if not self._sealed or manager.state.phase != "stopped":
            raise RuntimeError("managed run not stopped")
        self.verify()
        from jarvishep2.management.delivery import keys as archive_keys

        keys = [CONTROL_LOCK, BOARD, PERMIT, *archive_keys(manager.epoch)]
        from jarvishep2.calculators.runtime_preparer import install_stamp_path
        from jarvishep2.calculator_modes import mode_info

        shadows = {(mode_info(mod) or (mod["name"],))[0]
                   for mod in cm.modules if mod.get("clone_shadow")}
        for pool in cm.pools.values():
            slots = cm.snapshot(pool.name)
            if any(slot["state"] != "free" for slot in slots.values()):
                raise RuntimeError("Calculator slots not drained")
            # A recovered pack may never be claimed again before this run ends.
            # Invalidate its stamp before dropping the Redis rebuild flag.
            if pool.name in shadows:
                for pack, slot in slots.items():
                    if slot.get("rebuild"):
                        Path(install_stamp_path(pool.paths[pack])).unlink(missing_ok=True)
            keys.extend(
                [
                    pool.key,
                    pool.key + ":busy",
                    pool.key + ":wake",
                    pool.key + ":contended",
                    *(pool.free(mode) for mode in ("", *pool.modes)),
                ]
            )
        # Exclusivity and stop state precede cleanup. Neither a lost lease nor a
        # Redis restart can cause an old controller to remove a new run's keys.
        if not cm.client.eval(
            """
if redis.call('GET',KEYS[1])~=ARGV[1] or redis.call('HGET',KEYS[2],'epoch')~=ARGV[2]
   or redis.call('HGET',KEYS[2],'mode')~='stopped' then return 0 end
for _,field in ipairs(redis.call('HKEYS',KEYS[2])) do
  if string.sub(field,1,7)=='worker/' then return 0 end
end
redis.call('DEL',unpack(KEYS,2))
return 1
""",
            len(keys),
            *keys,
            manager.owner,
            manager.epoch,
        ):
            raise RuntimeError("managed run still active or ownership uncertain")
        self._clear()
        self._sealed = False
