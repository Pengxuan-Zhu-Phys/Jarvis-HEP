"""Candidate control loop. It never routes Samples or Calculator invocations."""

from __future__ import annotations

from dataclasses import dataclass, replace
import threading
import time
from typing import Callable
from uuid import uuid4

from jarvishep2.logging import get_jarvis_logger
from jarvishep2.queue.redis_queue import CONTROL_LOCK

_log = get_jarvis_logger("factory", module="Factory.GeneralManager")

BOARD = "hep:management:v1"
PERMIT = BOARD + ":permit"

# Activation and updates must agree with the independent supervisor lease.
# An old epoch cannot reopen the gate, even if a thread resumes after shutdown.
_PUBLISH = """
if redis.call('GET', KEYS[1]) ~= ARGV[1] then return 0 end
local owner = redis.call('HGET',KEYS[2],'owner')
if ARGV[4]=='tick' and redis.call('HEXISTS',KEYS[2],'failure')==1 then return 0 end
if ARGV[4]=='tick' and redis.call('HGET',KEYS[2],'started')=='1'
  and redis.call('GET',KEYS[3])~=ARGV[2] then return 0 end
if ARGV[4]=='init' then
  if owner then return 0 end
  redis.call('HSET',KEYS[2],'scan_id',ARGV[9])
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
        if self.phase in {"running", "degraded", "draining"} and self.reasons:
            return "paused"
        return self.phase


@dataclass(frozen=True)
class Report:
    worker_id: int
    instance: str
    reason: str


@dataclass
class Pause:
    """Only live waits retain older intervals. The manager keeps the latest one."""

    start: float | None = None
    end: float | None = None
    following: Pause | None = None

    def intervals(self, start, now):
        pause = self
        while pause is not None and pause.start is not None and pause.start < now:
            end = min(now, pause.end if pause.end is not None else now)
            if end > start:
                yield max(start, pause.start), end
            pause = pause.following


class GeneralManager:
    """One controller per isolated Factory run. Callers retry with the original version."""

    def __init__(self, client, owner: str, *, ttl_ms: int = 10000, deferred=False, scan_id=None):
        if not owner or ttl_ms < 1:
            raise ValueError("owner and positive management TTL required")
        self.owner = owner
        self.epoch = uuid4().hex
        self.scan_id = scan_id or self.epoch
        self.ttl_ms = ttl_ms
        self._lock = threading.RLock()
        self._state = State()
        self.pause = Pause()
        self._reports: dict[tuple[int, str], Report] = {}
        self._revision: dict[str, int] = {}
        self._failure_lock = threading.Lock()
        self._revoke = client.register_script("""
if redis.call('GET',KEYS[1])==ARGV[1] and redis.call('HGET',KEYS[2],'epoch')==ARGV[2]
  then
  redis.call('HSET',KEYS[2],'failure',ARGV[3])
  if redis.call('GET',KEYS[3])==ARGV[2] then return redis.call('DEL',KEYS[3]) end
end
return 0
""")
        self._publish = client.register_script(_PUBLISH)
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self.error: Exception | None = None
        self.progress = time.monotonic()
        if not deferred:
            self.initialize()

    def initialize(self):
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
                self.ttl_ms, self.scan_id,
            ],
        ):
            raise RuntimeError("management ownership or version lost")
        # Count transitions here so a sampler blocked in Redis cannot miss a
        # whole pause. Multiple concurrent restrictions form a single interval.
        previous = self._state
        if (new.mode == "paused") != (previous.mode == "paused"):
            if new.mode == "paused":
                self.pause.start = time.monotonic()
            else:
                self.pause.end = time.monotonic()
                self.pause.following = Pause()
                self.pause = self.pause.following
        self._state = new
        if new is not previous:
            _log.info("Scan state %s -> %s (revision=%d, restrictions=%s)",
                      previous.mode, new.mode, new.version, ",".join(sorted(new.reasons)) or "none")

    @property
    def state(self):
        return self._state

    def command(self, expected: int, action: str, reason: str = "") -> State:
        """Return the committed state. A stale command never clears a newer restriction."""
        with self._lock:
            s = self._state
            if expected != s.version:
                raise ValueError("stale command")
            if self._stop.is_set() and action not in {"stopping", "stopped"}:
                raise RuntimeError("management stopped")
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
                    or reason in self._revision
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

    def restrict(self, reason: str, active: bool, *, revision: int) -> bool:
        """Apply a single producer's observation without clearing unrelated causes.

        A late callback cannot reopen a draining/stopped run. The original
        phase survives a temporary restriction, even during initialization.
        """
        if not reason.strip() or "," in reason or revision < 0:
            raise ValueError("invalid restriction")
        with self._lock:
            s = self._state
            if (
                self._stop.is_set()
                or s.phase in {"stopping", "stopped"}
                or revision <= self._revision.get(reason, -1)
            ):
                return False
            reasons = s.reasons | {reason} if active else s.reasons - {reason}
            if reasons != s.reasons:
                self._write(
                    replace(s, version=s.version + 1, reasons=reasons), "update"
                )
            self._revision[reason] = revision
            return True

    def fail(self, exc: Exception):
        """Latch the first failure. No joins or worker recovery on this path."""
        with self._failure_lock:
            if self.error is not None:
                return
            self.error = exc
            self._stop.set()
        try:
            self._revoke(
                keys=[CONTROL_LOCK, BOARD, PERMIT],
                args=[self.owner, self.epoch, str(exc)[:256]],
            )
        except Exception:
            # On network loss the independent permit still expires.
            pass
        _log.error("Management stopped -> %s", exc, exc_info=exc)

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
                self.fail(exc)

        self._thread = threading.Thread(
            target=loop, name="Jarvis-Management", daemon=True
        )
        self._thread.start()

    def check_progress(self):
        """Outer supervisor check. A stalled management thread cannot renew its own permit."""
        if self.error or time.monotonic() - self.progress >= self.ttl_ms / 1000:
            self._stop.set()
            detail = (
                str(self.error) if self.error else "management permit deadline exceeded"
            )
            raise RuntimeError(
                f"management loop lost progress: {detail}"
            ) from self.error

    def stop(self, timeout=2.0):
        self._stop.set()
        if self._thread:
            self._thread.join(timeout)
            if self._thread.is_alive():
                raise TimeoutError("management loop still running")
