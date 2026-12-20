"""Candidate control loop. It never routes Samples or Calculator invocations."""

from __future__ import annotations

from dataclasses import dataclass, replace
import threading
import time
from typing import Callable
from uuid import uuid4

from jarvishep2.queue.redis_queue import CONTROL_LOCK

BOARD = "hep:management:v1"
PERMIT = BOARD + ":permit"

# Activation and updates must agree with the independent supervisor lease.
# An old epoch cannot reopen the gate, even if a thread resumes after shutdown.
_PUBLISH = """
if redis.call('GET', KEYS[1]) ~= ARGV[1] then return 0 end
local owner = redis.call('HGET',KEYS[2],'owner')
if ARGV[4]=='tick' and redis.call('HGET',KEYS[2],'started')=='1'
  and redis.call('GET',KEYS[3])~=ARGV[2] then return 0 end
if ARGV[4]=='init' then
  if owner then return 0 end
elseif owner~=ARGV[1] or redis.call('HGET',KEYS[2],'epoch')~=ARGV[2]
    or redis.call('HGET',KEYS[2],'version')~=ARGV[3] then return 0 end
redis.call('HSET',KEYS[2],'owner',ARGV[1],'epoch',ARGV[2],'version',ARGV[5],
           'mode',ARGV[6],'reasons',ARGV[7])
if ARGV[4]=='tick' then
  redis.call('HSET',KEYS[2],'started','1')
  redis.call('SET',KEYS[3],ARGV[2],'PX',ARGV[8])
elseif ARGV[4]=='init' or ARGV[6]=='stopping' or ARGV[6]=='stopped' then
  redis.call('DEL',KEYS[3])
end
return 1
"""


@dataclass(frozen=True)
class State:
    version: int = 0
    phase: str = "initializing"
    reasons: frozenset[str] = frozenset()

    @property
    def mode(self):
        if self.phase in {"running", "degraded"} and self.reasons:
            return "paused"
        return self.phase


@dataclass(frozen=True)
class Report:
    worker_id: int
    instance: str
    reason: str


class GeneralManager:
    """One controller per isolated Factory run. Callers retry with the original version."""

    def __init__(self, client, owner: str, *, ttl_ms: int = 10000):
        if not owner or ttl_ms < 1:
            raise ValueError("owner and positive management TTL required")
        self.owner = owner
        self.epoch = uuid4().hex
        self.ttl_ms = ttl_ms
        self._lock = threading.RLock()
        self._state = State()
        self._reports: dict[tuple[int, str], Report] = {}
        self._publish = client.register_script(_PUBLISH)
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self.error: Exception | None = None
        self.progress = time.monotonic()
        self._write(self._state, "init")

    def _write(self, new, action):
        if not self._publish(
            keys=[CONTROL_LOCK, BOARD, PERMIT],
            args=[
                self.owner,
                self.epoch,
                self._state.version,
                action,
                new.version,
                new.mode,
                ",".join(sorted(new.reasons)),
                self.ttl_ms,
            ],
        ):
            raise RuntimeError("management ownership or version lost")
        self._state = new

    @property
    def state(self):
        return self._state

    def command(self, expected: int, action: str, reason: str = "") -> State:
        """Return the committed state. A stale command never clears a newer restriction."""
        with self._lock:
            s = self._state
            if expected != s.version:
                raise ValueError("stale command")
            transitions = {
                "initializing": {"running", "stopping"},
                "running": {"degraded", "draining", "stopping"},
                "degraded": {"running", "draining", "stopping"},
                "draining": {"stopping"},
                "stopping": {"stopped"},
                "stopped": set(),
            }
            if action in ("pause", "resume"):
                if (
                    s.phase not in {"running", "degraded"}
                    or not reason.strip()
                    or "," in reason
                ):
                    raise ValueError("invalid pause reason or phase")
                reasons = (
                    s.reasons | {reason} if action == "pause" else s.reasons - {reason}
                )
                new = replace(s, reasons=reasons)
            elif action in transitions[s.phase] and not (
                action == "draining" and s.reasons
            ):
                new = replace(s, phase=action)
            else:
                raise ValueError(f"invalid transition from {s.mode} to {action}")
            if new != s:
                self._write(replace(new, version=s.version + 1), "update")
            return self._state

    def report(self, worker, *, reason):
        identity = (worker.worker_id, worker.management_instance)
        with self._lock:
            old = self._reports.get(identity)
            if old is None or (reason == "process_exit" and old.reason != reason):
                self._reports[identity] = Report(*identity, reason)

    def reports(self):
        with self._lock:
            return tuple(self._reports.values())

    def acknowledge(self, report):
        with self._lock:
            key = (report.worker_id, report.instance)
            if self._reports.get(key) is report:
                del self._reports[key]

    def tick(self):
        with self._lock:
            if self._stop.is_set() or self._state.phase in ("stopping", "stopped"):
                return
            self._write(self._state, "tick")
            self.progress = time.monotonic()

    def start(self, step: Callable[[], None], *, interval: float = 1.0):
        if (
            interval <= 0
            or interval * 1000 >= self.ttl_ms
            or self._thread is not None
            or self._stop.is_set()
        ):
            raise ValueError("invalid interval or manager already started")

        def loop():
            try:
                while not self._stop.is_set():
                    step()
                    self.tick()
                    if self._stop.wait(interval):
                        break
            except Exception as exc:
                self.error = exc
                self._stop.set()

        self._thread = threading.Thread(
            target=loop, name="Jarvis-Management", daemon=True
        )
        self._thread.start()

    def check_progress(self):
        """Outer supervisor check. A stalled management thread cannot renew its own permit."""
        if self.error or time.monotonic() - self.progress >= self.ttl_ms / 1000:
            self._stop.set()
            raise RuntimeError("management loop lost progress") from self.error

    def stop(self, timeout=2.0):
        self._stop.set()
        if self._thread:
            self._thread.join(timeout)
            if self._thread.is_alive():
                raise TimeoutError("management loop still running")
