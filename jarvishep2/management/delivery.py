"""Run-scoped, single-writer archive delivery for the five-manager candidate.

Redis retains the FIFO prefix until batch fsync. An ambiguous batch is
evidence for reconciliation, never a reason to write the same rows again.
"""

from collections import Counter, deque
from itertools import islice
import json
import time
from uuid import uuid4

from jarvishep2.management import archive_index
from jarvishep2.management.general import BOARD
from jarvishep2.queue.archive_budget import BUDGET, RELEASE, wire_size
from jarvishep2.queue._redis_sample_buckets import _ENQUEUE_BUCKET
from jarvishep2.queue.redis_queue import (
    ARCHIVED_UUIDS,
    ARCHIVE_QUEUE,
    ARCHIVE_MARKER_FIELD,
    BUCKET_META,
    BUCKET_READY_QUEUE,
    BUCKET_STATE,
    CONTROL_LOCK,
    decode_payload,
    _redis_text,
)

_BIND = """
if redis.call('GET',KEYS[1])~=ARGV[1] or redis.call('HGET',KEYS[2],'epoch')~=ARGV[2]
  or (redis.call('HGET',KEYS[2],'writer') or '')~=ARGV[3]
  or redis.call('EXISTS',KEYS[3])==1 or redis.call('HEXISTS',KEYS[2],'publishing')==1
  then return 0 end
redis.call('HSET',KEYS[2],'writer',ARGV[4])
return 1
"""

_GUARD = """
if redis.call('GET',KEYS[1])~=ARGV[1] or redis.call('HGET',KEYS[2],'epoch')~=ARGV[2]
  or redis.call('HGET',KEYS[2],'writer')~=ARGV[3]
  or redis.call('HEXISTS',KEYS[2],'publishing')==1
  then return redis.error_reply('stale or interrupted archive writer') end
"""
_PULL = (
    _GUARD
    + """
local batch={}
for i=1,tonumber(ARGV[4]) do
  local value=redis.call('LMOVE',KEYS[4],KEYS[3],'LEFT','RIGHT')
  if not value then break end
  batch[i]=value
end
return batch
"""
)

_ACK = (
    _GUARD + RELEASE
    + """
local meta,ready=KEYS[4],KEYS[5]
local token,prefix,counts,marker,publish=ARGV[4],ARGV[5],cjson.decode(ARGV[6]),ARGV[7],ARGV[8]
local indexed=ARGV[10]=='1'
local n=(#ARGV-10)/2
if redis.call('HGET',KEYS[2],'receipt')==token then return 1 end
if redis.call('LLEN',KEYS[3])<n or n<1 then return 0 end
local head=redis.call('LRANGE',KEYS[3],0,n-1)
for i=1,n do if head[i]~=ARGV[10+n+i] then return 0 end end
"""
    + _ENQUEUE_BUCKET
    + """
if marker=='' and not indexed then
  for i=11,10+n,512 do
    local matches=redis.call('SMISMEMBER',KEYS[7],unpack(ARGV,i,math.min(i+511,10+n)))
    for _,match in ipairs(matches) do if match==1 then return 0 end end
  end
end
if marker=='' then
  for bucket,count in pairs(counts) do
    local state=prefix..bucket
    local assigned=tonumber(redis.call('HGET',state,'assigned') or 0)
    if tonumber(redis.call('HGET',state,'archived') or 0)+count>assigned then return 0 end
  end
end
redis.call('HSET',KEYS[2],'publishing',token)
if marker=='' then
  release(KEYS[8],n,tonumber(ARGV[9]))
  if indexed then
    redis.call('HINCRBY',KEYS[2],'archive_rows',n)
    redis.call('HSET',KEYS[2],'archive_token',token)
  else
    for i=11,10+n,512 do redis.call('SADD',KEYS[7],unpack(ARGV,i,math.min(i+511,10+n))) end
  end
  for bucket,count in pairs(counts) do
    local state=prefix..bucket
    redis.call('HINCRBY',state,'archived',count)
    redis.call('HINCRBY',KEYS[2],'bucket/'..bucket,count)
    enqueue(bucket,state)
  end
end
if publish=='1' then
  for i=11,10+n,512 do redis.call('SADD',KEYS[6],unpack(ARGV,i,math.min(i+511,10+n))) end
end
redis.call('LTRIM',KEYS[3],n,-1)
redis.call('HSET',KEYS[2],'receipt',token)
redis.call('HDEL',KEYS[2],'publishing')
return 1
"""
)


def keys(epoch):
    root = f"{BOARD}:{epoch}:archive"
    return root + ":pending", root + ":committed"


def bind(queue, manager, previous=""):
    writer = uuid4().hex
    if not queue._ctrl().eval(
        _BIND,
        3,
        CONTROL_LOCK,
        BOARD,
        keys(manager.epoch)[0],
        manager.owner,
        manager.epoch,
        previous,
        writer,
    ):
        raise RuntimeError("archive handoff refused")
    return writer


class Delivery:
    def __init__(self, queue, scan, owner, epoch, writer, *, prefetch=64, index=None, publish=True):
        self.index, self.publish = index, publish
        self.token = None
        self.queue_scan = scan
        self.queue = queue
        self.client = queue.r
        pending, committed = keys(epoch)
        self.guard = [CONTROL_LOCK, BOARD, pending]
        self.args = [owner, epoch, writer]
        self.pull_args = [*self.args, prefetch]
        self.targets = [
            *self.guard,
            BUCKET_META,
            BUCKET_READY_QUEUE,
            ARCHIVED_UUIDS.format(scan=scan),
            committed,
            BUDGET,
        ]
        self.pull_script = self.client.register_script(_PULL)
        self.ack = self.client.register_script(_ACK)
        self.buffer = deque()
        self.expected = deque()
        self.wires = deque()

    def pull(self, timeout, *, block=True):
        deadline = time.monotonic() + timeout
        delay = 0.001
        while not self.buffer:
            self.buffer.extend(
                self.pull_script(keys=[*self.guard, ARCHIVE_QUEUE], args=self.pull_args)
            )
            if self.buffer:
                break
            if not block or time.monotonic() >= deadline:
                return None
            time.sleep(delay)
            delay = min(0.025, delay * 2)
        raw = self.buffer.popleft()
        return self._accept(raw)

    def _accept(self, raw):
        self.wires.append(raw)
        item = decode_payload(raw, codec=self.queue._codec)
        uid = str(item.get(ARCHIVE_MARKER_FIELD) or item.get("uuid") or "").strip()
        if not uid or (item.get("observables") or {}).get("uuid", uid) != uid:
            raise RuntimeError("invalid archive identity")
        self.expected.append(
            (uid, item.get("bucket_id"), bool(item.get(ARCHIVE_MARKER_FIELD)))
        )
        return item

    def prepare(self, records):
        n = len(records)
        if not n or [r["uuid"] for r in records] != [u for u, _, _ in islice(self.expected, n)]:
            raise RuntimeError("archive write identity mismatch")
        # Recheck fencing after buffering and before touching the database.
        wires = list(islice(self.wires, n))
        head = self.client.eval(_GUARD + "return redis.call('LRANGE',KEYS[3],0,ARGV[4])",
                                3, *self.guard, *self.args, n - 1)
        if head != wires:
            raise RuntimeError("archive pending prefix changed")
        self.token = uuid4().hex
        archive_index.prepare(self.index, self.token, self.args[2], records, wires,
                              self.queue_scan, self.publish)

    def commit(self, flushed, *, publish=True, marker=""):
        batch = (
            [(marker, None, True)]
            if marker
            else [
                (str(item["uuid"]).strip(), item.get("bucket_id"), False)
                for item in flushed
            ]
        )
        ids = [item[0] for item in batch]
        if (
            not ids
            or len(set(ids)) != len(ids)
            or list(self.expected)[: len(batch)] != batch
        ):
            raise RuntimeError("archive FIFO mismatch")
        counts = Counter(str(int(b)) for _, b, _ in batch if b is not None)
        wires = list(islice(self.wires, len(ids)))
        if self.index and not marker:
            token = self.token
            archive_index.durable(self.index, token)
        else:
            token = uuid4().hex
        args = [
            *self.args,
            token,
            BUCKET_STATE.format(id=""),
            json.dumps(counts),
            marker,
            int(publish),
            sum(map(wire_size, wires)),
            int(bool(self.index)),
            *ids,
            *wires,
        ]
        try:
            ok = self.ack(keys=self.targets, args=args)
        except Exception:
            # The server may have completed the script and lost its reply.
            epoch, writer, receipt, interrupted = self.client.hmget(
                BOARD, "epoch", "writer", "receipt", "publishing"
            )
            if interrupted or tuple(map(_redis_text, (epoch, writer, receipt))) != (
                *self.args[1:],
                token,
            ):
                raise
            ok = True
        if not ok:
            raise RuntimeError("archive receipt refused")
        for _ in batch:
            self.expected.popleft()
            self.wires.popleft()
        self.token = None



def restore_intent(archive, intent, *, written):
    token, writer, _, n, digest, _, scan, publish = intent
    q = archive.factory.redis
    delivery = Delivery(q, scan, archive.factory.manager.owner, archive.epoch, writer,
                        index=archive.index)
    prefix = q.r.lrange(delivery.guard[2], 0, n - 1)
    if len(prefix) != n or archive_index.fingerprint(prefix) != digest:
        raise RuntimeError("ambiguous pending archive prefix")
    if written:
        batch = [delivery._accept(raw) for raw in prefix]
        delivery.token = token
        delivery.commit(batch, publish=bool(publish))


def recover_joined(archive):
    """No active writer or packer. Replay only proven unwritten FIFO items."""
    if archive.first_bucket or archive.writer.is_alive():
        raise RuntimeError("archive writer or SAMPLE packing not quiescent")
    q = archive.factory.redis
    pending, committed = keys(archive.epoch)
    args = (archive.factory.manager.owner, archive.epoch, archive.token)
    q.r.eval(_GUARD + "return 1", 3, CONTROL_LOCK, BOARD, pending, *args)
    archive_index.reconcile(archive, committed, repair=True)
    move = _GUARD + """
for i=1,64 do
  if not redis.call('LMOVE',KEYS[3],KEYS[4],'RIGHT','LEFT') then return 0 end
end
return redis.call('LLEN',KEYS[3])
"""
    while q.r.eval(move, 4, CONTROL_LOCK, BOARD, pending, ARCHIVE_QUEUE, *args):
        pass
