"""SQLite publication and immutable result prefixes for built-in checkpoints."""

from __future__ import annotations

from contextlib import closing
from hashlib import sha256
import json
import os
from pathlib import Path
import pickle
import sqlite3
import time
from uuid import uuid4

from jarvishep2.sampling.sample_checkpoint import file_fingerprint

NAME = "checkpoint.sqlite"
PREFIX = "checkpoint-v2:"
KEEP = 3


def sync_dir(path):
    if os.name == "posix":
        fd = os.open(path, os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)


def bind_evaluation_files(core):
    """Bind the installed inputs once, after LibDeps resolution and before Redis."""
    from jarvishep2.base import decode_path
    from jarvishep2.sampling.runtime_checkpoint import stable_json_hash

    parser = core.command_parser
    paths = {f"executable:{name}": item.path for name, item in parser.registered.items()}
    for module in (core.config.get("LibDeps") or {}).get("Modules") or ():
        source = (module.get("installation") or {}).get("source") or module.get("source")
        if source:
            paths["source:" + module["name"]] = decode_path(
                parser.resolve_static(str(source)), project_root=parser.project_root,
                base_dir=parser.libdeps_values["path"])
    fingerprints = {}
    inputs = {}
    for name, path in paths.items():
        resolved = os.path.realpath(path)
        if resolved not in fingerprints:
            fingerprints[resolved] = file_fingerprint(resolved) if os.path.isfile(resolved) else None
        inputs[name] = (resolved, fingerprints[resolved])
    identity = stable_json_hash(inputs) if inputs else None
    payload = core._resume_checkpoint_payload or {}
    if "_archive_boundary" in payload and payload.get("evaluation_files") != identity:
        raise ValueError("checkpoint LibDeps inputs or registered executables differ")
    core._checkpoint_files_id = identity


def capture(core, payload, requested):
    """Copy the bounded feedback window and append a marker at one Redis cut."""
    from jarvishep2.queue.redis_queue import (
        ARCHIVE_MARKER_FIELD, ARCHIVE_QUEUE, FEEDBACK_QUEUE, SAMPLE_STATS,
        CONTROL_LOCK, encode_payload, decode_payload,
    )
    from jarvishep2.management.general import BOARD
    from jarvishep2.feedback_return import normalize_feedback_record

    payload["task_id"] = getattr(core, "_checkpoint_task_id", None)
    payload["evaluation_files"] = getattr(core, "_checkpoint_files_id", None)
    queue = core.redis
    manager = core.factory.manager
    archive = core.factory.archive_manager
    marker = PREFIX + manager.epoch + ":" + uuid4().hex
    sampler = core.sampler
    queues = (sampler._pending_feedback_queues() if hasattr(sampler, "_pending_feedback_queues")
              else [FEEDBACK_QUEUE])
    wire = encode_payload({ARCHIVE_MARKER_FIELD: marker}, codec=queue._codec)
    # Markers have no archive-budget reservation, exactly like final drain.
    rows = queue.r.eval("""
        if redis.call('GET',KEYS[1])~=ARGV[1] or redis.call('HGET',KEYS[2],'epoch')~=ARGV[2]
            then return redis.error_reply('checkpoint owner changed') end
        local rows={redis.call('HMGET',KEYS[3],'completed','failed')}
        for i=5,#KEYS do table.insert(rows,redis.call('LRANGE',KEYS[i],0,-1)) end
        redis.call('RPUSH',KEYS[4],ARGV[3])
        return rows
    """, 4 + len(queues), CONTROL_LOCK, BOARD, SAMPLE_STATS, ARCHIVE_QUEUE, *queues,
        manager.owner, manager.epoch, wire)
    completed, failed = (int(v or 0) for v in rows[0])
    feedback = [(key, normalize_feedback_record(decode_payload(raw, codec=queue._codec)))
                for key, items in zip(queues, rows[1:]) for raw in items]
    # Only the previous verified snapshot can vouch for a historical result.
    replay = getattr(core, "_checkpoint_replay_uuids", frozenset())
    if replay:
        replay = replay.intersection(payload["sampler_state"].get("pending", {}))
        core._checkpoint_replay_uuids = replay
    payload["_cut"] = dict(marker=marker, scan_id=manager.scan_id, replay=replay,
                           requested=requested, captured=time.time(),
                           database=archive.database, index=archive.index,
                           samples=bool(archive.first_bucket or getattr(core.sampler, "config", {})
                                        .get("Runtime", {}).get("store_samples")),
                           feedback=feedback, rows=completed + failed, failed=failed)


def _shard(directory, number):
    return directory / f"samples.{number:04d}.hdf5"


def _previous(db):
    return db.execute("SELECT version, boundary FROM snapshots ORDER BY version DESC LIMIT 1").fetchone()


def publish(path, payload, boundary, *, validate=None):
    """The newest committed row is the pointer. No second pointer file to race."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        # Even a failure during the first transaction must leave no visible
        # empty database for automatic resume detection.
        import tempfile
        with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
            staged = Path(tmp) / NAME
            staged.touch()
            version = publish(staged, payload, boundary, validate=validate)
            os.link(staged, path)
            sync_dir(path.parent)
            return version
    payload = dict(payload)
    cloud = payload.pop("_cloud", None)
    data = pickle.dumps(payload, protocol=pickle.HIGHEST_PROTOCOL)
    with closing(sqlite3.connect(path)) as db:
        db.execute("PRAGMA synchronous=FULL")
        with db:
            db.execute("BEGIN IMMEDIATE")
            db.execute("""CREATE TABLE IF NOT EXISTS snapshots(
                version INTEGER PRIMARY KEY, boundary TEXT NOT NULL,
                state BLOB NOT NULL, digest BLOB NOT NULL)""")
            meta = json.dumps(boundary, sort_keys=True)
            digest = sha256(meta.encode())
            digest.update(data)
            version = db.execute(
                "INSERT INTO snapshots(boundary,state,digest) VALUES (?,?,?)",
                (meta, data, digest.digest())).lastrowid
            if cloud is not None:
                from jarvishep2.runtime.checkpoint_cloud import apply
                apply(db, version, cloud, KEEP)
            db.execute("DELETE FROM snapshots WHERE version<=?", (version - KEEP,))
            if validate:
                validate()
    sync_dir(path.parent)
    return version


def load(path, *, hydrate_cloud=True):
    # SQLite may need to roll back a hot journal after an interrupted commit.
    # Never open a missing database in create mode.
    mode = "rw" if Path(str(path) + "-journal").is_file() else "ro"
    with closing(sqlite3.connect(Path(path).resolve().as_uri() + "?mode=" + mode, uri=True)) as db:
        db.execute("BEGIN")
        row = db.execute("SELECT version,boundary,state,digest FROM snapshots ORDER BY version DESC LIMIT 1").fetchone()
        if row is None:
            raise ValueError("no committed checkpoint")
        version, meta, data, expected = row
        digest = sha256(meta.encode())
        digest.update(data)
        if digest.digest() != expected:
            raise ValueError("invalid checkpoint digest")
        payload = pickle.loads(data)
        if hydrate_cloud and "cloud_sizes" in payload.get("sampler_state", {}):
            from jarvishep2.runtime.checkpoint_cloud import hydrate
            hydrate(db, payload["sampler_state"], version)
        payload["_archive_boundary"] = dict(json.loads(meta), version=version, snapshot_digest=expected.hex())
        return payload


def check_window(payload, cut, db):
    """Results queued at the cut must agree with durable UUIDs at that cut."""
    state = payload["sampler_state"]
    if payload.get("method") in ("dynesty", "multinest"):
        if (state.get("pending_uuids") or not state.get("native_sampler_blob") or any(
                state.get(key) != cut["rows"] for key in ("pool_call_index", "next_sample_index", "checkpoint_index"))):
            raise ValueError("nested checkpoint has outstanding evaluations")
        state["verified_cursor"] = cut["rows"]
    if payload.get("method") == "adaptivebridson" and (
            state["next_sample_index"] != cut["rows"] or state.get("pending_uuids")):
        raise ValueError("incomplete generation at checkpoint")
    pending = {v["uuid"]: i for i, v in state.get("unfinished", {}).items()}
    pending.update(state.get("pending", {}))
    feedback = {item["uuid"] for _, item in cut["feedback"]}
    if len(feedback) != len(cut["feedback"]) or not feedback.issubset(pending):
        raise ValueError("feedback outside checkpoint window")
    for uid in pending:
        historical = uid in cut.get("replay", ())
        condition = "digest IS NULL" if historical else "digest IS NOT NULL"
        hit = db.execute(f"SELECT 1 FROM expected WHERE uid=? AND {condition} AND rowid<=?",
                         (uid, cut["rows"])).fetchone()
        if (historical and not hit) or bool(hit) != (uid in feedback):
            raise ValueError("archive/feedback disagreement at checkpoint")
    if "unfinished" in state:
        for _, item in cut["feedback"]:
            index = pending[item["uuid"]]
            status = item["terminal_status"]
            if item["sample_index"] != index or status not in ("Completed", "Failed"):
                raise ValueError("invalid completion at checkpoint")
            del state["unfinished"][index]
            state["completed_count" if status == "Completed" else "failed_count"] += 1
        if (state["completed_count"] + state["failed_count"] != cut["rows"]
                or state["failed_count"] != cut["failed"]):
            raise ValueError("incomplete archive prefix")
    elif feedback:
        payload["replay_feedback"] = cut["feedback"]


def _product_entry(digest, name, kind, value=None):
    digest.update(json.dumps([name, kind, value], ensure_ascii=True).encode())


def _disk_product(path, *, sync):
    """Match tar.add's sorted depth-first traversal without following links."""
    import stat

    digest = sha256()

    def visit(current, name):
        info = current.lstat()
        if stat.S_ISDIR(info.st_mode):
            _product_entry(digest, name, "dir")
            for child in sorted(current.iterdir(), key=lambda p: p.name):
                visit(child, name + "/" + child.name)
            if sync:
                sync_dir(current)
        elif stat.S_ISLNK(info.st_mode):
            _product_entry(digest, name, "link", os.readlink(current))
        elif stat.S_ISREG(info.st_mode):
            _product_entry(digest, name, "file", info.st_size)
            if sync:
                with current.open("rb") as stream:
                    os.fsync(stream.fileno())
        else:
            _product_entry(digest, name, "special")

    visit(path, path.name)
    return digest.digest()


def check_products(handle, root, *, sync=False):
    """Stream one metadata digest per shard, stable across SAMPLE packing."""
    records = handle.get("records", ())
    from functools import lru_cache
    import tarfile

    @lru_cache(maxsize=4)
    def packed(archive):
        if archive.is_symlink():
            raise ValueError("unsafe checkpoint archive path")
        products = {}
        sizes = {}
        with archive.open("rb") as stream:
            if sync:
                os.fsync(stream.fileno())
            with tarfile.open(fileobj=stream, mode="r|gz") as tar:
                for item in tar:
                    parts = item.name.split("/", 3)
                    if len(parts) < 3:
                        continue
                    top = "/".join(parts[:3])
                    name = item.name.split("/", 2)[2]
                    if len(parts) == 3:
                        products[top] = sha256()
                    if top not in products:
                        raise ValueError("missing packed product directory")
                    digest = products[top]
                    if item.isdir():
                        _product_entry(digest, name, "dir")
                    elif item.issym():
                        _product_entry(digest, name, "link", item.linkname)
                    elif item.isfile() or item.islnk():
                        # Tar represents repeated inodes as links to earlier files.
                        size = sizes[item.linkname] if item.islnk() else item.size
                        sizes[item.name] = size
                        _product_entry(digest, name, "file", size)
                    else:
                        _product_entry(digest, name, "special")
        return {key: digest.digest() for key, digest in products.items()}

    @lru_cache(maxsize=4)
    def collisions(bucket):
        import re
        return tuple(path for path in root.glob(bucket + "__*.tar.gz")
                     if re.fullmatch(bucket + r"__[0-9]{4,5}\.tar\.gz", path.name))

    def archived(bucket, uid, names):
        keys = [f"{bucket}/{uid}/{name}" for name in names]
        base = root / (bucket + ".tar.gz")
        if base.exists():
            try:
                products = packed(base)
                if all(key in products for key in keys):
                    return [products[key] for key in keys]
            except (tarfile.TarError, EOFError):
                if not collisions(bucket):
                    raise
        # The packer publishes before pruning. Never mix products from two tars.
        for path in collisions(bucket):
            products = packed(path)
            if all(key in products for key in keys):
                return [products[key] for key in keys]
        return None

    digest = sha256()
    for offset in range(0, len(records), 512):
        for raw in records[offset:offset + 512]:
            record = json.loads(raw)
            if not record.get("product_list"):
                continue
            bucket = Path(record.get("bucket_dir") or "").name
            parent = root / bucket if bucket else root
            uid = record["uuid"]
            folder = parent / uid
            names = record["product_list"]
            if any(not name or name in (".", "..") or Path(name).name != name
                   for name in (uid, *names)) or (bucket and not bucket.isdigit()):
                raise ValueError("unsafe checkpoint product path")
            if parent.is_symlink() or folder.is_symlink():
                raise ValueError("unsafe checkpoint product directory")
            values = None
            try:
                if folder.is_dir():
                    values = [_disk_product(folder / name, sync=sync) for name in names]
                    if sync:
                        sync_dir(folder)
                        sync_dir(parent)
            except FileNotFoundError:
                values = None
            if bucket and (values is None or (root / (bucket + ".tar.gz")).exists()):
                # A concurrent prune can leave a directory looking empty.
                # Prefer its already-published archive in that window.
                values = archived(bucket, uid, names) or values
            if values is None:
                if not bucket or not (root / (bucket + ".tar.gz")).exists():
                    raise FileNotFoundError(folder)
                raise ValueError("missing packed checkpoint product")
            for value in values:
                digest.update(value)
    if sync and root.is_dir():
        sync_dir(root)
    return digest.hexdigest()


def history_digest(directory, start, end, *, sync=False):
    digest = sha256()
    if end < start:
        raise ValueError("chain history regressed")
    with (directory / "chain_history.csv").open("rb") as stream:
        stream.seek(start)
        while stream.tell() < end:
            block = stream.read(min(end - stream.tell(), 1024 * 1024))
            if not block:
                raise ValueError("truncated chain history")
            digest.update(block)
        if sync:
            os.fsync(stream.fileno())
            sync_dir(directory)
    return digest.hexdigest()


def commit_cut(path, payload, queue, owner, parent_pid):
    """Child process only. Nothing on the scan thread waits for HDF5 or fsync."""
    from jarvishep2.management.general import BOARD
    from jarvishep2.queue.redis_queue import _redis_text
    from jarvishep2.io.database import _open_hdf5_readonly

    cut = payload.pop("_cut")
    marker = cut["marker"]
    epoch = marker.split(":")[1]

    def validate():
        if (os.getppid() != parent_pid or queue.get_control_lock_owner() != owner
                or _redis_text(queue.r.hget(BOARD, "epoch")) != epoch):
            raise RuntimeError("checkpoint lost its run")

    deadline = time.monotonic() + 120
    while True:
        validate()
        reply = queue.r.get(marker)
        if reply:
            break
        if time.monotonic() > deadline:
            raise TimeoutError("checkpoint archive marker not acknowledged")
        time.sleep(.05)
    high = int(reply)
    with closing(sqlite3.connect(Path(cut["index"]).as_uri() + "?mode=ro", uri=True)) as index:
        check_window(payload, cut, index)
    directory = Path(cut["database"]).parent
    previous = {}
    shards = []
    if Path(path).exists():
        with closing(sqlite3.connect(path)) as db:
            prev = _previous(db)
            if prev:
                previous = json.loads(prev[1])
                shards = previous["shards"]
    if len(shards) > high:
        raise ValueError("archive checkpoint regressed")
    for n in range(len(shards) + 1, high + 1):
        file = _shard(directory, n)
        with file.open("rb") as stream:
            os.fsync(stream.fileno())
        with _open_hdf5_readonly(str(file)) as handle:
            count = len(handle["records"]) if "records" in handle else 0
            shard = dict(count=count, samples=cut["samples"], **file_fingerprint(str(file)))
            if cut["samples"]:
                shard["products"] = check_products(handle, directory.parent / "SAMPLE", sync=True)
        shards.append(shard)
    sync_dir(directory)
    if sum(s["count"] for s in shards) != cut["rows"]:
        raise ValueError("archive marker row count mismatch")
    boundary = dict(rows=cut["rows"], failed=cut["failed"], shards=shards, marker=marker,
                    scan_id=logical_scan_id(cut), requested=cut["requested"],
                    captured=cut["captured"], committed=time.time())
    state = payload["sampler_state"]
    if "_history_end" in payload:
        end = payload.pop("_history_end")
        chunks = previous.get("history", [])
        start = chunks[-1][0] if chunks else 0
        if end != start:
            chunks.append((end, history_digest(directory, start, end, sync=True)))
        boundary["history"] = chunks
    if state.get("fixed_points"):
        from jarvishep2.sampling.sample_checkpoint import atomic_pickle
        identity = state["dataset_id"]
        points = Path(path).parent / ("points-" + identity + ".pickle")
        if previous.get("dataset_id") == identity:
            digest = previous["points_digest"]
            if not points.is_file():
                raise FileNotFoundError(points)
        else:
            coords, uuids = payload.pop("_points")
            atomic_pickle(str(points), dict(format=payload["format"], version=payload["version"],
                          config_id=payload["config_id"], dataset_id=identity, coordinates=coords, uuids=uuids))
            digest = file_fingerprint(str(points))["sha256"]
        payload.pop("_points", None)
        state["points_digest"] = digest
        boundary.update(dataset_id=identity, points_digest=digest)
    boundary["committed"] = time.time()
    version = publish(path, payload, boundary, validate=validate)
    # Receipt keys expire. A cleanup error after commit cannot undo publication.
    return version, boundary


def _legacy_seal(source, directory, scan_id, *, samples=False):
    """No committed SQLite cut. Bind the actual final archive to its legacy input."""
    from jarvishep2.io.database import discover_samples_hdf5_shards
    from jarvishep2.runtime.checkpoint_legacy import _records

    rows = failed = 0
    for record in _records(directory):
        status = record.get("status", "Completed")
        if status not in ("Completed", "Failed"):
            raise ValueError("nonterminal legacy archive record")
        rows += 1
        failed += status == "Failed"
    files = [Path(item) for item in discover_samples_hdf5_shards(directory)]
    products = {}
    if samples:
        from jarvishep2.io.database import _open_hdf5_readonly
        for path in files:
            with _open_hdf5_readonly(str(path)) as handle:
                products[path.name] = check_products(handle, path.parent.parent / "SAMPLE")
    history = Path(directory) / "chain_history.csv"
    if history.exists():
        files.append(history)
    return dict(scan_id=scan_id, rows=rows, failed=failed, source=source.name,
                input=file_fingerprint(str(source)), **({"products": products} if samples else {}),
                files={p.name: file_fingerprint(str(p)) for p in files})


def _completion_source(core):
    path = Path(core.checkpoint_file())
    if path.name != NAME and getattr(core, "_resume_checkpoint_source", None):
        return Path(core._resume_checkpoint_source)
    return path


def record_completion(core, archive):
    """Seal successful output independently of the asynchronous sampler writer."""
    from jarvishep2.sampling.sample_checkpoint import atomic_write_bytes, METHODS
    from jarvishep2.cardload.task_config import sampling_method

    if (not getattr(core, "_scan_completed", False) or core._interrupt_requested
            or getattr(core.sampler, "_management_draining", False)
            or sampling_method(core.config).lower() not in METHODS):
        return
    path = _completion_source(core)
    if not path.is_file():
        return  # No checkpoint for a short scan.
    if core.redis.get_control_lock_owner() != core._control_lock_owner:
        raise RuntimeError("lost scan ownership before completion")
    data = dict(task_id=core._checkpoint_task_id, scan_id=archive.manager.scan_id,
                rows=archive.initial_results + archive.records)
    if path.name != NAME:
        samples = bool(getattr(archive, "first_bucket", None) or getattr(core.sampler, "config", {})
                       .get("Runtime", {}).get("store_samples"))
        data["legacy"] = _legacy_seal(path, core._resolve_database_dir(), data["scan_id"],
                                      samples=samples)
        if data["legacy"]["rows"] != data["rows"]:
            raise ValueError("legacy completion row count differs")
        if core.redis.get_control_lock_owner() != core._control_lock_owner:
            raise RuntimeError("lost scan ownership before legacy completion")
    atomic_write_bytes(str(path.with_name("completed.json")), json.dumps(data).encode())


def completed_outcome(core):
    """Never isolate successful output behind an older snapshot."""
    from jarvishep2.run_outcome import RunOutcome

    payload = core._resume_checkpoint_payload or {}
    path = Path(core.checkpoint_file()).with_name("completed.json")
    if not path.exists():
        return None
    data = json.loads(path.read_bytes())
    boundary = payload.get("_archive_boundary")
    legacy = data.get("legacy")
    if legacy and not boundary:
        source = _completion_source(core)
        if source.name == NAME or legacy != _legacy_seal(
                source, core._resolve_database_dir(), data["scan_id"], samples="products" in legacy):
            raise ValueError("legacy completion evidence changed")
        boundary = legacy
    if (not boundary or data["task_id"] != core._checkpoint_task_id
            or data["scan_id"] != logical_scan_id(boundary)
            or data["rows"] != boundary["rows"]):
        raise ValueError("scan already completed, refusing rollback to an older checkpoint")
    if boundary is not legacy:
        verify_prefix(core._resolve_database_dir(), boundary)
    core._logger.info("Scan already completed, verified %s archived rows", boundary["rows"])
    payload.pop("sampler_state", None)
    payload.pop("replay_feedback", None)
    return RunOutcome(archived=boundary["rows"], failed=boundary["failed"],
                      completed=boundary["rows"] - boundary["failed"],
                      extras={"already_completed": True})


def verify_prefix(directory, boundary):
    directory = Path(directory)
    start = 0
    for end, digest in boundary.get("history", ()):
        if history_digest(directory, start, end) != digest:
            raise ValueError("chain history prefix changed")
        start = end
    for n, shard in enumerate(boundary["shards"], 1):
        file = _shard(directory, n)
        if file_fingerprint(str(file))["sha256"] != shard["sha256"]:
            raise ValueError(f"checkpoint shard changed: {file}")
        if shard.get("samples"):
            from jarvishep2.io.database import _open_hdf5_readonly
            with _open_hdf5_readonly(str(file)) as handle:
                products = check_products(handle, directory.parent / "SAMPLE")
                if "products" in shard and products != shard["products"]:
                    raise ValueError(f"checkpoint product tree changed: {file}")
    if sum(s["count"] for s in boundary["shards"]) != boundary["rows"]:
        raise ValueError("checkpoint prefix count differs")


def isolate_current_tail(core, boundary):
    """Recheck under the run lease and a SQLite write reservation before moving files."""
    path = Path(core.checkpoint_file()).resolve()
    if path.name != NAME:
        raise RuntimeError("checkpoint disappeared during takeover")
    with closing(sqlite3.connect(path.as_uri() + "?mode=rw", uri=True)) as db:
        db.execute("BEGIN IMMEDIATE")
        latest = db.execute("SELECT version, digest, boundary FROM snapshots "
                            "ORDER BY version DESC LIMIT 1").fetchone()
        if (latest is None or latest[0] != boundary["version"]
                or latest[1].hex() != boundary["snapshot_digest"]
                or logical_scan_id(json.loads(latest[2])) != logical_scan_id(boundary)
                or path.with_name("completed.json").exists()):
            raise RuntimeError("checkpoint changed during takeover, restart to load the latest state")
        if core.redis.get_control_lock_owner() != core._control_lock_owner:
            raise RuntimeError("lost control lease before checkpoint isolation")
        isolate_tail(core._resolve_database_dir(), boundary)


def isolate_tail(directory, boundary):
    """Only after validation and exclusive startup. Keep discarded files for diagnosis."""
    import re

    directory = Path(directory)
    high = len(boundary["shards"])
    tail = directory / (".after-checkpoint-" + uuid4().hex)
    for file in list(directory.glob("samples*")):
        match = re.fullmatch(r"samples(?:\.(\d+))?\.(?:hdf5|csv(?:\.md5)?)", file.name)
        if match and (match[1] is None or int(match[1]) > high):
            tail.mkdir(exist_ok=True)
            file.rename(tail / file.name)
    history = directory / "chain_history.csv"
    if "history" in boundary and history.exists():
        import shutil
        end = boundary["history"][-1][0] if boundary["history"] else 0
        if history.stat().st_size > end:
            tail.mkdir(exist_ok=True)
            with history.open("r+b") as stream, (tail / history.name).open("xb") as suffix:
                stream.seek(end)
                shutil.copyfileobj(stream, suffix)
                suffix.flush()
                os.fsync(suffix.fileno())
                stream.truncate(end)
                os.fsync(stream.fileno())
    if tail.exists():
        sync_dir(tail)
        sync_dir(directory)


def logical_scan_id(boundary):
    # First-generation checkpoints used the initial lease epoch as identity.
    return boundary.get("scan_id") or boundary["marker"].split(":")[1]


def retire_orphan_board(queue, owner, boundary):
    """Retire a dead local Opera-only epoch. Never infer Calculator quiescence."""
    retire_epoch(queue._ctrl(), owner, logical_scan_id(boundary))


def retire_epoch(client, owner, scan_id, *, guarded_epoch=None, guarded_pools=None):
    """Only the directory guard may supply a proven quiescent Calculator epoch."""
    from dataclasses import replace
    from jarvishep2.management.delivery import keys
    from jarvishep2.management.general import BOARD, PERMIT
    from jarvishep2.queue.redis_queue import CONTROL_LOCK, _redis_text

    old, epoch, pools, scan = client.hmget(BOARD, "owner", "epoch", "pools", "scan_id")
    if not old or not epoch:
        return
    inventory = json.loads(pools or "[]")
    if guarded_epoch is not None and _redis_text(epoch) != guarded_epoch:
        return
    if inventory and (not guarded_epoch or inventory != list(guarded_pools)):
        return
    epoch = _redis_text(epoch)
    parts = _redis_text(old).split(":", 2)
    if (len(parts) != 3 or parts[0] != os.uname().nodename or not parts[1].isdigit()
            or _redis_text(scan or epoch) != scan_id):
        return
    try:
        os.kill(int(parts[1]), 0)
    except ProcessLookupError:
        cleanup = [CONTROL_LOCK, BOARD, PERMIT, *keys(epoch)]
        for name in inventory:
            cleanup.extend(replace(guarded_pools[name], epoch=epoch).keys())
        client.eval("""
            if redis.call('GET', KEYS[1]) == ARGV[1]
                and redis.call('HGET', KEYS[2], 'owner') == ARGV[2]
                and redis.call('HGET', KEYS[2], 'epoch') == ARGV[3]
                and (redis.call('HGET', KEYS[2], 'scan_id') or ARGV[3]) == ARGV[4]
                and (redis.call('HGET', KEYS[2], 'pools') or '[]') == ARGV[5]
            then return redis.call('DEL', unpack(KEYS, 2)) end
            return 0
        """, len(cleanup), *cleanup, owner, old, epoch, scan_id, pools or "[]")
