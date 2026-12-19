"""Terminal publication and crash recovery across Worker and Watchdog."""
from types import SimpleNamespace

import pytest
from redis.exceptions import ResponseError

from jarvishep2.queue.redis_queue import (
    ARCHIVE_QUEUE, FEEDBACK_QUEUE, OP_COUNT, SAMPLE_STATS, RedisQueue, make_fakeredis_queue,
)
from jarvishep2.runtime.factory import _Watchdog
from jarvishep2.runtime.worker import Worker, submit_terminal_result
from jarvishep2.sample import Sample
from test_archive_backpressure import admission_redis as admission_redis


def claim(queue, uuid="A", retries=0):
    queue.push_task({
        "uuid": uuid, "u_coords": [0.3], "sample_index": 7, "_retry_count": retries,
        "feedback_queue": "hep:feedback:chain:2",
    })
    return queue.pull_task_to_inflight("0", timeout=1)


def watchdog(queue, **config):
    return _Watchdog(SimpleNamespace(redis=queue, _worker_spawn_template=config))


def test_legacy_feedback_error_never_sets_ack_flag():
    def fail(record):
        raise ConnectionError("feedback unavailable")

    worker = SimpleNamespace(
        worker_config={"completion_feedback": True}, _inflight_submitted=True,
        _redis=SimpleNamespace(submit_result=lambda info: None, publish_feedback=fail),
    )
    with pytest.raises(ConnectionError):
        Worker._stage_and_submit(worker, Sample(uuid="A", sample_index=7))
    assert not worker._inflight_submitted


@pytest.mark.parametrize("codec", ["json", "msgpack"])
def test_reply_lost_after_commit_cannot_publish_or_requeue_twice(codec, monkeypatch):
    queue = make_fakeredis_queue(codec=codec)
    task = claim(queue)
    worker = Worker(0, {}, {"completion_feedback": True})
    worker._redis = queue
    worker._claimed_task = task
    commit = queue.commit_inflight_result

    def lose_reply(*args, **kwargs):
        assert commit(*args, **kwargs)
        raise ConnectionError("lost reply after commit")

    monkeypatch.setattr(queue, "commit_inflight_result", lose_reply)
    with pytest.raises(ConnectionError):
        worker._stage_and_submit(Sample(uuid="A", sample_index=7, status="Completed"))
    assert not worker._inflight_submitted
    assert not watchdog(queue).requeue_in_flight_task({}, worker_id="0")
    assert not commit("0", task, {"uuid": "A"}, None)
    assert queue.r.llen(ARCHIVE_QUEUE) == 1
    assert queue.poll_feedback_batch(2) == [
        {"uuid": "A", "sample_index": 7, "terminal_status": "Completed"}
    ]
    assert int(queue.r.hget(SAMPLE_STATS, "running")) == 0
    assert int(queue.r.get(OP_COUNT.format(kind="sample"))) == 1


def test_exhaustion_failure_preserves_ownership_until_feedback_can_commit():
    queue = make_fakeredis_queue()
    task = claim(queue, retries=3)
    recovery = watchdog(queue, completion_feedback=True)
    queue.r.set(FEEDBACK_QUEUE, "invalid-list")
    with pytest.raises(ResponseError, match="WRONGTYPE"):
        recovery.requeue_in_flight_task({}, worker_id="0")
    assert queue.get_inflight_task("0") == task
    assert queue.r.llen(ARCHIVE_QUEUE) == 0
    assert int(queue.r.hget(SAMPLE_STATS, "running")) == 1
    queue.r.delete(FEEDBACK_QUEUE)
    assert not recovery.requeue_in_flight_task({}, worker_id="0")
    assert not recovery.requeue_in_flight_task({}, worker_id="0")
    assert int(queue.r.hget(SAMPLE_STATS, "failed")) == 1
    assert int(queue.r.hget(SAMPLE_STATS, "running")) == 0
    assert queue.pull_result(timeout=1)["sample_index"] == 7
    assert queue.poll_feedback_batch(2) == [
        {"uuid": "A", "sample_index": 7, "terminal_status": "Failed"}
    ]
    claim(queue, uuid="B")
    assert int(queue.r.hget(SAMPLE_STATS, "running")) == 1


@pytest.mark.slow
@pytest.mark.parametrize("codec", ["json", "msgpack"])
def test_real_redis_attempt_ownership_and_chain_feedback(admission_redis, codec):
    import redis

    client = redis.Redis(unix_socket_path=admission_redis, decode_responses=codec == "json")
    queue = RedisQueue({"codec": codec}, client=client)
    queue.init_archive_admission("test", 1)
    old = claim(queue, retries=2)
    recovery = watchdog(queue, plugin_feedback_version=1)
    assert recovery.requeue_in_flight_task({}, worker_id="0")
    current = queue.pull_task_to_inflight("0")
    assert current["_retry_count"] == 3
    assert not queue.commit_inflight_result("0", old, {"uuid": "A"}, None)
    chain = current["feedback_queue"]
    client.set(chain, "wrong-type")
    with pytest.raises(redis.ResponseError, match="WRONGTYPE"):
        recovery.requeue_in_flight_task({}, worker_id="0")
    assert queue.get_inflight_task("0") == current
    assert client.llen(ARCHIVE_QUEUE) == 0
    assert int(client.hget(SAMPLE_STATS, "running")) == 1
    client.delete(chain)
    assert not recovery.requeue_in_flight_task({}, worker_id="0")
    assert queue.get_inflight_task("0") is None
    assert client.llen(FEEDBACK_QUEUE) == 0
    failure = queue.pull_feedback(queues=[chain])
    assert failure["evaluation_outcome"] == "failed" and not failure["score_present"]
    assert queue.pull_result()["status"] == "Failed"
    assert int(client.hget(SAMPLE_STATS, "running")) == 0
    next_task = claim(queue, uuid="B")
    submit_terminal_result(
        queue, {"plugin_feedback_version": 1},
        {"uuid": "B", "status": "Completed", "observables": {"LogL": -2.0}},
        worker_id="0", task=next_task,
    )
    assert not recovery.requeue_in_flight_task({}, worker_id="0")
    assert queue.pull_feedback(queues=[chain])["logL"] == -2.0
    assert queue.pull_result()["uuid"] == "B"
    assert int(client.hget(SAMPLE_STATS, "completed")) == 1
    assert int(client.hget(SAMPLE_STATS, "running")) == 0
    assert int(client.get(OP_COUNT.format(kind="sample"))) == 2


def test_worker_feedback_encoding_failure_leaves_task_for_retry(monkeypatch):
    queue = make_fakeredis_queue()
    task = claim(queue)
    worker = Worker(0, {}, {"completion_feedback": True})
    worker._redis = queue
    worker._claimed_task = task

    def fail(record):
        raise ValueError("bad feedback")

    monkeypatch.setattr(queue, "_encode_feedback", fail)
    with pytest.raises(ValueError, match="bad feedback"):
        worker._stage_and_submit(Sample(uuid="A", sample_index=7, status="Completed"))
    assert not worker._inflight_submitted
    assert queue.get_inflight_task("0") == task
    assert queue.r.llen(ARCHIVE_QUEUE) == queue.r.llen(FEEDBACK_QUEUE) == 0
    assert watchdog(queue).requeue_in_flight_task({}, worker_id="0")
    assert int(queue.r.hget(SAMPLE_STATS, "running")) == 0
    assert queue.pull_task_to_inflight("0")["_retry_count"] == 1


@pytest.mark.slow
@pytest.mark.parametrize("codec", ["json", "msgpack"])
@pytest.mark.parametrize("admission", [False, True])
def test_claim_accounts_uuid_and_running_together(admission_redis, codec, admission, monkeypatch):
    import redis
    from jarvishep2.queue.redis_queue import INFLIGHT_UUIDS

    client = redis.Redis(unix_socket_path=admission_redis, decode_responses=codec == "json")
    queue = RedisQueue({"codec": codec}, client=client)
    if admission:
        queue.init_archive_admission("test", 1)

    def timeout(*args):
        raise redis.TimeoutError("standalone SADD unavailable")

    monkeypatch.setattr(client, "sadd", timeout)
    for uuid in ("A", " padded "):
        task = claim(queue, uuid)
        assert client.sismember(INFLIGHT_UUIDS, uuid)
        assert queue.fetch_sample_stats()["running"] == 1
        assert queue.commit_inflight_result("0", task, {"uuid": uuid}, None)
        assert queue.fetch_sample_stats()["running"] == 0
        assert client.scard(INFLIGHT_UUIDS) == 0


@pytest.mark.slow
@pytest.mark.parametrize("admission", [False, True])
def test_lost_claim_reply_keeps_accounting_recoverable(admission_redis, admission, monkeypatch):
    import redis
    from jarvishep2.queue.redis_queue import INFLIGHT_UUIDS

    client = redis.Redis(unix_socket_path=admission_redis, decode_responses=True)
    queue = RedisQueue(client=client)
    if admission:
        queue.init_archive_admission("test", 1)
    queue.push_task({"uuid": "A", "u_coords": [0.2]})
    name = "_dispatch_eval" if admission else "_eval_ctrl"
    execute = getattr(queue, name)

    def lose_reply(*args):
        execute(*args)
        raise redis.TimeoutError("claim executed, reply lost")

    with monkeypatch.context() as patch:
        patch.setattr(queue, name, lose_reply)
        with pytest.raises(redis.TimeoutError):
            queue.pull_task_to_inflight("0")
    assert queue.get_inflight_task("0")["uuid"] == "A"
    assert client.sismember(INFLIGHT_UUIDS, "A")
    assert queue.fetch_sample_stats()["running"] == 1
    assert watchdog(queue).requeue_in_flight_task({}, worker_id="0")
    assert queue.fetch_sample_stats()["running"] == 0
    assert not client.sismember(INFLIGHT_UUIDS, "A")
    assert queue.pull_task_to_inflight("0")["_retry_count"] == 1
    assert queue.fetch_sample_stats()["running"] == 1


def test_delayed_occupancy_cannot_count_a_replacement_attempt():
    queue = make_fakeredis_queue()
    claim(queue)
    key = queue._inflight_key("0")
    raw = queue.r.lindex(key, 0)
    assert queue._run_occupancy(key, raw)["uuid"] == "A"
    assert queue.fetch_sample_stats()["running"] == 1
    assert watchdog(queue).requeue_in_flight_task({}, worker_id="0")
    assert queue.pull_task_to_inflight("0")["_retry_count"] == 1
    assert queue._run_occupancy(key, raw) is None
    assert queue.fetch_sample_stats()["running"] == 1


@pytest.mark.slow
@pytest.mark.parametrize("codec", ["json", "msgpack"])
@pytest.mark.parametrize("admission", [False, True])
def test_retry_queue_failure_preserves_inflight_attempt(admission_redis, codec, admission):
    import redis
    from jarvishep2.queue.redis_queue import INFLIGHT_UUIDS, TASK_QUEUE

    client = redis.Redis(unix_socket_path=admission_redis, decode_responses=codec == "json")
    queue = RedisQueue({"codec": codec}, client=client)
    if admission:
        queue.init_archive_admission("test", 1)
    original = claim(queue, retries=1)
    recovery = watchdog(queue)
    client.set(TASK_QUEUE, "wrong type")
    with pytest.raises(redis.ResponseError, match="WRONGTYPE"):
        recovery.requeue_in_flight_task({}, worker_id="0")
    assert queue.get_inflight_task("0") == original
    assert client.sismember(INFLIGHT_UUIDS, "A")
    assert queue.fetch_sample_stats()["running"] == 1
    assert int(client.get(OP_COUNT.format(kind="task"))) == 1
    client.delete(TASK_QUEUE)
    assert recovery.requeue_in_flight_task({}, worker_id="0")
    assert not recovery.requeue_in_flight_task({}, worker_id="0")
    assert client.llen(TASK_QUEUE) == 1
    assert not client.sismember(INFLIGHT_UUIDS, "A")
    assert queue.fetch_sample_stats()["running"] == 0
    assert int(client.get(OP_COUNT.format(kind="task"))) == 2
    assert queue.pull_task_to_inflight("0") == {**original, "_retry_count": 2}


@pytest.mark.slow
@pytest.mark.parametrize("admission", [False, True])
@pytest.mark.parametrize("executed", [False, True])
def test_watchdog_retry_timeout_cannot_lose_or_duplicate_claim(
    admission_redis, monkeypatch, admission, executed,
):
    import redis
    from jarvishep2.queue.redis_queue import TASK_QUEUE

    client = redis.Redis(unix_socket_path=admission_redis, decode_responses=True)
    queue = RedisQueue(client=client)
    if admission:
        queue.init_archive_admission("test", 1)
    original = claim(queue)
    snapshot = queue.inflight_attempts("0")
    recovery = watchdog(queue)
    execute = queue._eval_ctrl

    def timeout(*args):
        if executed:
            assert execute(*args) == 1
        raise redis.TimeoutError("lost connection")

    with monkeypatch.context() as patch:
        patch.setattr(queue, "_eval_ctrl", timeout)
        with pytest.raises(redis.TimeoutError):
            recovery.requeue_in_flight_task({}, worker_id="0")
    assert queue.get_inflight_task("0") == (None if executed else original)
    assert client.llen(TASK_QUEUE) == int(executed)
    assert queue.fetch_sample_stats()["running"] == int(not executed)
    assert recovery.requeue_in_flight_task({}, worker_id="0") is not executed
    assert client.llen(TASK_QUEUE) == 1
    replacement = queue.pull_task_to_inflight("0")
    assert replacement == {**original, "_retry_count": 1}
    # A delayed retry (same UUID, old attempt) must leave the new owner alone.
    assert not queue.retry_inflight_tasks("0", snapshot)
    assert queue.get_inflight_task("0") == replacement
    assert queue.fetch_sample_stats()["running"] == 1
    assert client.llen(TASK_QUEUE) == 0
    assert int(client.get(OP_COUNT.format(kind="task"))) == 2


@pytest.mark.slow
def test_retry_preserves_gate_ownership_credit_and_queue_order(admission_redis):
    import redis
    from jarvishep2.queue._redis_dispatch import DISPATCH_WAIT, DISPATCH_WAKE
    from jarvishep2.queue.redis_queue import TASK_QUEUE, encode_payload

    client = redis.Redis(unix_socket_path=admission_redis, decode_responses=True)
    queue = RedisQueue(client=client)
    queue.init_archive_admission("test", 2)
    original = claim(queue, uuid="first")
    queue.push_task({"uuid": "last", "u_coords": [0.1]})
    # A crash between BLMOVE and occupancy can leave uncounted extra tasks.
    for uuid, retries in [("spent", 3), ("second", 1)]:
        client.lpush(queue._inflight_key("0"), encode_payload(
            {**original, "uuid": uuid, "_retry_count": retries},
        ))
    recovery = watchdog(queue, completion_feedback=True)
    assert queue.set_archive_admission("close", lease_sec=10)
    client.hset(DISPATCH_WAIT, "first", "[150000]")
    assert recovery.requeue_in_flight_task({}, worker_id="0")
    assert not recovery.requeue_in_flight_task({}, worker_id="0")
    assert queue.pull_result()["uuid"] == queue.pull_feedback()["uuid"] == "spent"
    assert queue.fetch_sample_stats()["running"] == 0
    assert client.llen(TASK_QUEUE) == 3 and client.llen(DISPATCH_WAKE) == 0
    assert queue.pull_task_to_inflight("0") is None
    assert queue.dispatch_wait_credits(["first"])["first"] >= .15
    assert queue.set_archive_admission("open")
    assert client.llen(DISPATCH_WAKE) == 2
    tasks = [queue.pull_task_to_inflight(str(i)) for i in range(3)]
    assert [t["uuid"] for t in tasks] == ["first", "second", "last"]
    assert [t.get("_retry_count", 0) for t in tasks] == [1, 2, 0]
    assert queue.fetch_sample_stats()["running"] == 3
    assert queue.set_archive_admission("stop")
    with pytest.raises(redis.ResponseError, match="stopped"):
        recovery.requeue_in_flight_task({}, worker_id="0")
    assert queue.get_inflight_task("0") == tasks[0]
    assert queue.fetch_sample_stats()["running"] == 3
