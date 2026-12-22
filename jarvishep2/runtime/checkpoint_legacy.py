"""One-time read-only reconciliation before importing a pre-SQLite snapshot."""

from contextlib import closing
import json
from pathlib import Path
import sqlite3

from jarvishep2.io.database import _open_hdf5_readonly, discover_samples_hdf5_shards
from jarvishep2.sampling.sample_checkpoint import COMPLETION_METHODS, MCMC_METHODS


def _records(directory):
    for number, shard in enumerate(discover_samples_hdf5_shards(directory), 1):
        if Path(shard).name not in ("samples.hdf5", f"samples.{number:04d}.hdf5"):
            raise ValueError("legacy DATABASE has a gap in sealed shards")
        with _open_hdf5_readonly(shard) as handle:
            records = handle.get("records", ())
            for start in range(0, len(records), 256):
                for raw in records[start:start + 256]:
                    yield json.loads(raw)


def reconcile_legacy(directory, payload, method):
    """Reject ambiguous history before Redis reset. Only mutate a validated copy."""
    state = payload["sampler_state"]
    finite = method in COMPLETION_METHODS
    pending = {}
    limit = state.get("next_sample_index")
    if finite:
        from jarvishep2.sampling.completion_sampler import CompletionSampler
        pending = CompletionSampler.validate_completion_state(state)
        outstanding = state["unfinished"].copy()
    elif method in MCMC_METHODS:
        progress = state.get("progress", state)
        proposed = progress.get("total_proposed")
        if type(proposed) is not int:
            raise ValueError("missing legacy MCMC proposal count")
        limit = proposed - progress.get("log_counters", {}).get("prior_rejected", 0)
        pending = set(state.get("pending", state.get("pending_uuids", ())))
    elif state.get("pending_uuids") or any(
        state.get(key, limit) != limit for key in ("pool_call_index", "checkpoint_index", "accepted_index")
    ):
        raise ValueError("legacy checkpoint has no idle engine boundary")
    if type(limit) is not int or limit < 0:
        raise ValueError("invalid legacy checkpoint cursor")

    rows = failed = recovered_failed = 0
    # An unnamed SQLite database is temporary and can spill to disk.
    with closing(sqlite3.connect("")) as db:
        db.execute("PRAGMA cache_size=-4096")
        db.execute("CREATE TABLE seen(uid TEXT PRIMARY KEY, idx INTEGER UNIQUE)")
        for record in _records(directory):
            uid = str(record.get("uuid") or "").strip()
            status = record.get("status", "Completed")
            if not uid or status not in ("Completed", "Failed"):
                raise ValueError("invalid legacy DATABASE terminal record")
            idx = None if method in MCMC_METHODS else record.get("sample_index")
            if method not in MCMC_METHODS and (type(idx) is not int or not 0 <= idx < limit):
                raise ValueError("legacy DATABASE row outside checkpoint")
            try:
                db.execute("INSERT INTO seen VALUES (?,?)", (uid, idx))
            except sqlite3.IntegrityError as exc:
                raise ValueError("duplicate legacy DATABASE UUID or index") from exc
            if finite and (idx in outstanding or uid in pending):
                if pending.get(uid) != idx:
                    raise ValueError("legacy unfinished UUID/index mismatch")
                del outstanding[idx]
                recovered_failed += status == "Failed"
            elif uid in pending:
                raise ValueError("legacy MCMC pending feedback cannot be reconstructed")
            rows += 1
            failed += status == "Failed"

    if rows != limit - (len(outstanding) if finite else 0):
        raise ValueError("legacy DATABASE count differs from checkpoint")
    if finite:
        if failed != state["failed_count"] + recovered_failed:
            raise ValueError("legacy DATABASE failure count differs from checkpoint")
        payload["sampler_state"] = dict(state, unfinished=outstanding,
                                        completed_count=rows - failed, failed_count=failed)
    payload["_legacy_counts"] = {"rows": rows, "failed": failed}
