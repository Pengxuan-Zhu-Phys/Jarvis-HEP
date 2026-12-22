"""Physical Calculator inventories. Registration is never a pool reset."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path

from jarvishep2.calculator_modes import mode_info, shared_mode_groups
from jarvishep2.calculator_pools import (
    _modules,
    _shared_pack_modes,
    resolve_calculator_pools,
)
from jarvishep2.management.general import BOARD
from jarvishep2.queue.redis_queue import CONTROL_LOCK, format_calc_pack_id


@dataclass(frozen=True)
class Pool:
    name: str
    epoch: str
    paths: dict[str, str]
    modes: tuple[str, ...]

    @property
    def key(self):
        return f"{BOARD}:{self.epoch}:pool:{self.name.encode().hex()}"

    @property
    def header(self):
        return json.dumps(
            [1, self.epoch, self.name, self.paths, self.modes], sort_keys=True
        )

    def keys(self):
        return [self.key, self.key + ":busy", self.key + ":wake", self.key + ":contended",
                *(self.free(mode) for mode in ("", *self.modes))]

    def free(self, mode=""):
        return self.key + ":free:" + mode


def _sample_local(module):
    """A shared program tree is not a shared work directory for @Sdir calls."""
    if module.get("clone_shadow") is not False or module.get("installation") or module.get("initialization"):
        return False
    execution = module.get("execution") or {}
    commands = execution.get("commands") or []
    if not commands or any(not isinstance(c, dict) or c.get("cwd") != "@Sdir" for c in commands):
        return False
    for kind in ("input", "output"):
        for entry in execution.get(kind) or ():
            if not isinstance(entry, dict):
                return False
            path = Path(str(entry.get("path", "")))
            if path.parts[:1] != ("@Sdir",) or ".." in path.parts:
                return False
    return True


def inventory(config, epoch):
    modules = _modules(config)
    sizes = resolve_calculator_pools(config)
    groups = shared_mode_groups(modules)
    roots = {}
    pools = {}
    for module in modules:
        info = mode_info(module)
        name = info[0] if info else module["name"]
        if not info and name in groups:
            raise ValueError(f"physical pool collision: {name}")
        template = str(
            module.get("path", module.get("execution", {}).get("path", ".")) or "."
        )
        slots = sizes[name]
        paths = {}
        for i in range(1, slots + 1):
            pack = format_calc_pack_id(i, slots=slots)
            path = Path(template.replace("@PackID", pack)).resolve()
            # Only share identical source roots, never nested work trees.
            identity = ("source", path) if _sample_local(module) and not info else (name, pack)
            for root, owner in roots.items():
                if owner != identity and (
                    root == path or root in path.parents or path in root.parents
                ):
                    raise ValueError(
                        f"overlapping Calculator directories: {root} and {path}"
                    )
            roots[path] = identity
            paths[pack] = str(path)
        pool = Pool(name, epoch, paths, tuple(groups.get(name, ())))
        if name in pools and pools[name] != pool:
            raise ValueError(f"modes disagree about directories: {name}")
        pools[name] = pool
    if pools.keys() != sizes.keys():
        raise ValueError("managed pools require physical module definitions")
    return pools


_INIT = """
if redis.call('GET',KEYS[1])~=ARGV[1] or redis.call('HGET',KEYS[2],'epoch')~=ARGV[2]
  or redis.call('HGET',KEYS[2],'mode')~='initializing' then return 0 end
for i=3,#KEYS do if redis.call('EXISTS',KEYS[i])~=0 then return 0 end end
local init=cjson.decode(ARGV[4])
redis.call('HSET',KEYS[3],'header',ARGV[3],'dirty',1,'nreq',0)
for pack,mode in pairs(init) do
  redis.call('HSET',KEYS[3],'slot/'..pack,cjson.encode({state='free',mode=mode}))
  redis.call('RPUSH',KEYS[3]..':free:'..mode,pack)
end
redis.call('HSET',KEYS[3],'dirty',0)
redis.call('HSET',KEYS[2],'pools',ARGV[5])
return 1
"""


class CalculatorManager:
    def __init__(self, queue, manager, config):
        self.client = queue._ctrl()
        self.manager = manager
        self.pools = inventory(config, manager.epoch)
        self.modules = _modules(config)

    def register(self):
        for pool in self.pools.values():
            modes = (
                _shared_pack_modes(
                    self.modules,
                    parent=pool.name,
                    slots=len(pool.paths),
                    modes=list(pool.modes),
                )
                if pool.modes
                else {}
            )
            keys = [
                CONTROL_LOCK,
                BOARD,
                pool.key,
                pool.free(),
                *(pool.free(m) for m in pool.modes),
            ]
            if not self.client.eval(
                _INIT,
                len(keys),
                *keys,
                self.manager.owner,
                pool.epoch,
                pool.header,
                json.dumps({p: modes.get(p, "") for p in pool.paths}),
                json.dumps(list(self.pools)),
            ):
                raise RuntimeError(
                    f"refusing to initialize active or stale pool {pool.name}"
                )

    def recovery_timeout(self, name, pack):
        """Only read installation metadata when isolating a dead Worker."""
        import math
        from jarvishep2.calculators.runtime_preparer import read_install_stamp

        shadows = {mod["name"] for mod in self.modules if mod.get("clone_shadow")
                   and (mode_info(mod) or (mod["name"],))[0] == name}
        if not shadows:
            return 60.0
        stamp = read_install_stamp(self.pools[name].paths[pack]) or {}
        if (stamp.get("pack_id") != pack or not isinstance(stamp.get("module"), str)
                or stamp["module"] not in shadows):
            return 60.0
        value = stamp.get("installation_duration_sec")
        if type(value) not in (int, float) or value < 0:
            return 60.0
        try:
            timeout = value + max(0.1 * value, 60.0)
        except OverflowError:
            return 60.0
        return timeout if math.isfinite(timeout) else 60.0

    def snapshot(self, name):
        pool = self.pools[name]
        return self._slots(pool, self.client.hgetall(pool.key))

    def monitor(self):
        # A bounded, read-only batch. Never mirror counters in acquire/release.
        if not self.pools:
            return {}
        with self.client.pipeline(transaction=False) as pipe:
            for pool in self.pools.values():
                pipe.hgetall(pool.key)
            results = pipe.execute()
        status = {}
        for pool, data in zip(self.pools.values(), results):
            slots = self._slots(pool, data)
            for state, label in (
                ("free", "free"),
                ("held", "busy"),
                ("quarantined", "quarantined"),
            ):
                status[f"{pool.name}:{label}"] = sum(
                    s["state"] == state for s in slots.values()
                )
        return status

    @staticmethod
    def _slots(pool, data):
        fields = {k.decode() if isinstance(k, bytes) else k: v for k, v in data.items()}
        header = fields.get("header")
        if isinstance(header, bytes):
            header = header.decode()
        slots = {
            k[5:]: json.loads(v) for k, v in fields.items() if k.startswith("slot/")
        }
        if header != pool.header or slots.keys() != pool.paths.keys():
            raise RuntimeError("damaged Calculator inventory")
        return slots

    def rebuild(self, name):
        """Repair only derived lists. A concurrent mutation invalidates the transaction."""
        from redis.exceptions import WatchError
        from jarvishep2.queue.redis_queue import _redis_text

        pool = self.pools[name]
        with self.client.pipeline() as pipe:
            try:
                pipe.watch(pool.key, CONTROL_LOCK, BOARD)
                if (
                    _redis_text(pipe.get(CONTROL_LOCK)) != self.manager.owner
                    or _redis_text(pipe.hget(BOARD, "epoch")) != pool.epoch
                ):
                    raise RuntimeError("pool controller changed")
                slots = self.snapshot(name)
                modes = ("", *pool.modes)
                busy = {m: 0 for m in pool.modes}
                free = {m: [] for m in modes}
                for pack, slot in slots.items():
                    mode = slot["mode"]
                    if (
                        slot["state"] not in {"free", "held", "quarantined"}
                        or mode not in modes
                    ):
                        raise RuntimeError("corrupt pool state")
                    if slot["state"] == "free":
                        free[mode].append(pack)
                    elif mode and slot["state"] == "held":
                        busy[mode] += 1
                pipe.multi()
                pipe.delete(
                    *(pool.free(m) for m in modes),
                    pool.key + ":busy",
                    pool.key + ":wake",
                )
                for mode, packs in free.items():
                    if packs:
                        pipe.rpush(pool.free(mode), *sorted(packs))
                if busy:
                    pipe.hset(pool.key + ":busy", mapping=busy)
                pipe.hset(pool.key, "dirty", 0)
                pipe.execute()
                return True
            except WatchError:
                return False

    def summary(self, name):
        """Cold-path status, derived from authoritative slots, independent of monitoring."""
        slots = self.snapshot(name)
        return {
            state: sum(row["state"] == state for row in slots.values())
            for state in ("free", "held", "quarantined")
        }

def read_slots(client, names=None):
    """Return a read-only view for external monitors. No periodic mirroring."""
    from jarvishep2.queue.redis_queue import _redis_text

    epoch, catalogue = client.hmget(BOARD, "epoch", "pools")
    if not epoch:
        return None
    epoch = _redis_text(epoch)
    registered = json.loads(catalogue or "[]")
    wanted = set(names) if names is not None else None
    pools = [Pool(name, epoch, {}, ()) for name in registered if wanted is None or name in wanted]
    with client.pipeline(transaction=False) as pipe:
        for pool in pools:
            pipe.hgetall(pool.key)
        pipe.hget(BOARD, "epoch")
        rows = pipe.execute()
    if _redis_text(rows.pop()) != epoch:
        raise RuntimeError("Calculator ownership changed while reading monitor")
    result = {}
    for pool, row in zip(pools, rows):
        fields = {_redis_text(k): v for k, v in row.items()}
        _, _, _, paths, modes = json.loads(fields["header"])
        definition = Pool(pool.name, epoch, paths, tuple(modes))
        result[pool.name] = CalculatorManager._slots(definition, fields)
    return result


def occupancy(slots):
    return {
        "free": sum(s["state"] == "free" for s in slots.values()),
        "busy": sum(s["state"] == "held" for s in slots.values()),
        "quarantined": sum(s["state"] == "quarantined" for s in slots.values()),
        "slots": len(slots),
    }
