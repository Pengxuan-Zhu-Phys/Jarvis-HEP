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

    def __init__(self, calculators, directory=None, *, resume=False):
        self.resume = resume
        self.fence = None
        if directory:
            from jarvishep2.management.writer_fence import WriterFence
            self.fence = WriterFence(directory)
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

    def _unclean_shadows(self, epoch):
        """Collect before retiring the board. Only act after verified takeover."""
        from dataclasses import replace
        from jarvishep2.calculator_modes import mode_info
        from jarvishep2.calculators.runtime_preparer import install_stamp_path

        cm = self.calculators
        names = {(mode_info(mod) or (mod["name"],))[0]
                 for mod in cm.modules if mod.get("clone_shadow")}
        for name in names:
            pool = cm.pools[name]
            rows = (cm.client.hmget(replace(pool, epoch=epoch).key,
                                    ["slot/" + pack for pack in pool.paths])
                    if epoch else [None] * len(pool.paths))
            for path, raw in zip(pool.paths.values(), rows):
                slot = json.loads(raw) if raw else {}
                if slot.get("state") != "free" or slot.get("rebuild"):
                    yield Path(install_stamp_path(path))

    def acquire(self):
        if self._owned or self._sealed:
            raise RuntimeError("guard already used")
        manager = self.calculators.manager
        try:
            fence = self.fence.acquire() if self.fence else None
            pending = {}
            epochs = set()
            for name, pack, value in self.targets():
                root = Path(value)
                marker = root.with_name(f".{root.name}.jarvis-owner")
                marker.parent.mkdir(parents=True, exist_ok=True)
                identity = dict(pool=name, pack=pack, path=value)
                previous = None
                if fence:
                    identity.update(scan_id=manager.scan_id, fence=fence)
                if fence and marker.exists():
                    if not self.resume:
                        raise FileExistsError(f"Calculator directory already reserved: {marker}")
                    previous = marker.read_text(encoding="utf8")
                    record = json.loads(previous)
                    if not isinstance(record, dict) or not record.get("epoch"):
                        raise RuntimeError(f"invalid Calculator owner: {marker}")
                    epochs.add(record.pop("epoch"))
                    if record != identity:
                        raise RuntimeError(f"unverified Calculator owner: {marker}")
                pending[marker] = previous, json.dumps(dict(epoch=manager.epoch, **identity))

            if self.fence:
                self.fence.check_previous(required=bool(epochs))
            invalidate = []
            if self.resume and self.calculators.client.exists(BOARD):
                from jarvishep2.runtime.checkpoint_store import retire_epoch
                if len(epochs) != 1 or not all(old for old, _ in pending.values()):
                    raise RuntimeError("incomplete Calculator ownership evidence")
                invalidate = list(self._unclean_shadows(next(iter(epochs))))
                retire_epoch(self.calculators.client, manager.owner, manager.scan_id,
                             guarded_epoch=epochs.pop(), guarded_pools=self.calculators.pools)
                if self.calculators.client.exists(BOARD):
                    raise RuntimeError("Calculator reservation unavailable")
            elif self.resume and epochs:
                # No board survives to prove any previously reserved pack clean.
                invalidate = list(self._unclean_shadows(None))
            for stamp in invalidate:
                if stamp.exists():
                    stamp.unlink()
                    _sync(stamp.parent)
            for marker, (previous, payload) in pending.items():
                if previous is None:
                    with marker.open("x", encoding="utf8") as stream:
                        stream.write(payload)
                        stream.flush()
                        os.fsync(stream.fileno())
                else:
                    from jarvishep2.sampling.sample_checkpoint import atomic_write_bytes
                    if marker.read_text(encoding="utf8") != previous:
                        raise RuntimeError(f"directory ownership changed: {marker}")
                    atomic_write_bytes(str(marker), payload.encode())
                self._owned[marker] = payload
                _sync(marker.parent)
        except BaseException:
            # No Worker may be launched before all markers have been acquired.
            try:
                self._clear()
            finally:
                if self.fence:
                    self.fence.close()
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
        if self.fence:
            self.fence.close()
        self._sealed = False

    def finish(self, *, failed_check=False):
        cm = self.calculators
        manager = cm.manager
        if not self._sealed or manager.state.phase != "stopped":
            raise RuntimeError("managed run not stopped")
        self.verify()
        from jarvishep2.management.delivery import keys as archive_keys

        keys = [CONTROL_LOCK, BOARD, PERMIT]
        if failed_check:
            # Keep failed smoke evidence outside the next run's queue. Pending
            # and committed receipts already have epoch-specific keys.
            from jarvishep2.queue.redis_queue import ARCHIVE_QUEUE
            prefix = f"{BOARD}:{manager.epoch}:failed-check"
            keys.extend([ARCHIVE_QUEUE, prefix, prefix + ":queue"])
        else:
            keys.extend(archive_keys(manager.epoch))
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
            keys.extend(pool.keys())
        if self.fence:
            self.fence.retire_slots()
        # Exclusivity and stop state precede cleanup. Neither a lost lease nor a
        # Redis restart can cause an old controller to remove a new run's keys.
        if not cm.client.eval(
            """
if redis.call('GET',KEYS[1])~=ARGV[1] or redis.call('HGET',KEYS[2],'epoch')~=ARGV[2]
   or redis.call('HGET',KEYS[2],'owner')~=ARGV[1]
   or redis.call('HGET',KEYS[2],'mode')~='stopped' or redis.call('EXISTS',KEYS[3])==1
   then return 0 end
for _,field in ipairs(redis.call('HKEYS',KEYS[2])) do
  if string.sub(field,1,7)=='worker/' then return 0 end
end
if ARGV[3]=='failed-check' then
  if redis.call('EXISTS',KEYS[5],KEYS[6])~=0 then return 0 end
  redis.call('RENAME',KEYS[2],KEYS[5])
  if redis.call('EXISTS',KEYS[4])==1 then redis.call('RENAME',KEYS[4],KEYS[6]) end
  if #KEYS>6 then redis.call('DEL',unpack(KEYS,7)) end
else
  redis.call('DEL',unpack(KEYS,2))
end
return 1
""",
            len(keys),
            *keys,
            manager.owner,
            manager.epoch,
            "failed-check" if failed_check else "clean",
        ):
            raise RuntimeError("managed run still active or ownership uncertain")
        self._clear()
        if self.fence:
            self.fence.close()
        self._sealed = False
