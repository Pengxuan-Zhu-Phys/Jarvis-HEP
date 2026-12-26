# Changelog

User guides and reference documentation are available in
the [online documentation](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/).

## Unreleased
- Check Minuit2 in the matching ROOT runtime when root-config cannot
  query that feature. Distinguish missing features from failed probes.
- Report live and busy Workers, measured command time, evaluation quantiles
  and accurate success percentages. Stabilize the ETA and print final progress.
  Raise the configurable automatic archive check limit to 128 MiB.
- Add optional Calculator output cleanup, batched JSON file pairs and
  Worker-local Python functions. Keep point-level feedback and recovery.
- Give Workers one shared five-second grace period on Ctrl+C. Report
  last recorded Calculator process groups after a forced Worker stop
  and warn users to wait for external jobs before resume. Keep the
  existing directory ownership checks and expose `extras.resume_warning`
  in the interrupted CLI JSON result.
- Test the MultiNest and Dynesty iteration-limit warning through Jarvis
  logging, independently of which sampler ran first.
- Stop immediately when managed Redis startup fails. Report the current
  attempt's error and avoid cleanup requests through a failed connection.
- Let the controller drain the Archiver on Ctrl+C. Workers stop taking new
  samples and finish their current Calculator wait under the existing permit.
  Report counts after the final flush and show a quoted resume command when
  a checkpoint exists. An interrupted run still exits with code 130.
- Report completed, failed and running samples every 10 seconds. Estimate
  remaining time only for known evaluation totals, using work since resume.
  Keep proposal milestones in files and show one performance table. Limit
  repeated failure examples per Worker and keep full diagnostics in the logs.
- Show the Calculator module, exit code and final diagnostic in failure
  examples. Report result and log locations after a scan. Leave unmeasured
  evaluation times empty and label wall time per successful sample separately.
- Centralize reserved variable names in `card/reserved_variables.yaml`.
  Validate archive, likelihood, MCMC, nuisance and feedback fields in
  context. Report conflicting names together with paths and rename guidance
  on stderr and in the JSON issues for validate, run and check.
- Derive AdaptiveBridson feedback fields from the same expression names as
  workflow dependencies. Keep lowercase `e` as a variable and exclude constants.
- Update regression coverage for duplicate variable diagnostics and preflight
  exit codes. Grid, Random, Bridson and CSV now check that a refused second
  run preserves the original HDF5 data and CLI outcome byte for byte.
- Reject sample names that shadow expression constants such as `E` during
  YAML validation (JV2-VAR-014). Flag parser names such as `beta` when
  used as variables in Worker expressions. Constant expressions still work.
- Report a `ValueError` during scan or check execution as a runtime failure
  (exit 1), with a traceback in text mode. Preflight errors still return 2.
- Verify resumed scans against the cumulative `archived_total` in
  `run_outcome.json` and `run --json`. Keep the existing `archived` count.
- Use the CSV sampler's existing row count for the CLI plan when known.
  Reporting never performs an extra input scan to obtain a total.
- Document background runs, progress checks, targeted stops and checkpoint
  recovery in the agent contract. Search for `stop a running scan` to find
  the termination command and its help.
- Warn about expression variables with no declared source (JV2-EXP-002).
  The normal validation gate accepts warnings. Use `--strict` to reject them.
- Add `run --json`, `check --json` and optional `run --skip-render-plots`.
  Refuse a fresh run over existing samples without a checkpoint. Keep the
  final CLI outcome in DATABASE/run_outcome.json (DATABASE/test for checks).
  Agent results flag interrupted or incomplete archives and summarize
  common failure messages from bounded Worker and Factory log excerpts.
- Return exit 2 when a stop is declined or `kill --yes` lacks a target.
  Confirmation hints preserve the selector and `--no-force`. Use `ps --json`
  for process groups. Piped banners omit color and CLI errors point to help.
- Rename a sealed SAMPLE bucket atomically after its archive is durable,
  before deleting its files. Interrupted cleanup can leave a hidden
  .pruning directory without blocking checkpoint verification.
- Keep a completed result while the archive is full and management is
  running. Retry the guarded commit without recomputing the point or
  blocking the recovery loop.
- Use gzip level 1 by default for SAMPLE buckets to reduce compression
  time. Archives may be larger. Set `EnvReqs.V2.sample_directory.compress_level`
  to an integer from 0 to 9 to override the default.
- Let a finished scan wait for the last SAMPLE buckets while packing makes
  progress. Large buckets no longer turn a completed scan into a failed run
  after 10 seconds. Packing without progress for 60 seconds is still stopped.
  Show final packing progress and let Ctrl+C skip remaining compression.
  Verify the retained SAMPLE directories and completed archives before success.
- Keep a running scan alive when a replacement Worker fails to initialize
  or disconnects during activation. Wait for exit before retrying the slot.
  Initial pool startup still fails fast.
- Treat failed execution commands, including signals and confirmed
  timeouts, as failed points. Allow time for process-group termination
  before the Worker gives up. Keep unverified writers isolated.
- Let built-in samplers in normal scans wait for slow Worker feedback
  beyond one hour. Keep short control polls, explicit timeouts and the
  existing archive, check and plugin deadlines.
- Prefer valid Profile1D scores over NaN when selecting the best probe
  and narrowing the search interval. Fail the sample if every score is NaN.
- Include outputs declared by individual Calculator modes in agent archive
  checks. A wholly missing mode output now fails the check even when the
  other declared outputs are present.
- Reuse existing flat SAMPLE directories on checkpoint resume. Workers
  preserve earlier files and accept the same UUIDs as on a fresh scan.
  Old files left in a reused directory may appear in the product list.
- Bound UUID memory in agent archive checks using the existing temporary
  SQLite index above 4,096 distinct IDs. Close it on success or read errors.
- Release the checkpoint writer's snapshot and archive boundary before
  signalling readiness for the next snapshot, including after a write error.
- Clear stale in-flight UUIDs when restoring counters on a reused Redis
  instance so a replayed task increments and decrements the running count once.
- Service checkpoint requests when independent MCMC chains reject all
  proposals locally. Save the chain progress and history boundary even
  when no Worker feedback arrives.
- Stop waiting for a PackID when a parallel Calculator on the same Worker
  requires recovery. Active writers still finish before Worker exit, and
  normal contention still waits for a free pack.
- Bound Python memory during CSV UUID validation. After 4,096 distinct
  nonempty IDs, move the set to temporary SQLite storage. Close the index
  before replay or on validation failure. CSVs without a UUID column skip
  this check.
- Keep filtering inside Grid, Random, Bridson and CSV while servicing
  control and checkpoint requests every 256 consecutive rejections.
  Dispatch any partially filled batch at that point. Warn on screen at
  most once per minute during prolonged rejection streaks.
- Reject duplicate sample variable definitions in task YAML before running
  a scan or check. The diagnostic identifies the variable and both YAML
  locations. Repeated input references and local Opera aliases remain valid.
- Store Opera column units once per scan in `DATABASE/unit_execution.json`.
  Worker results, HDF5 rows and CSV exports omit the per-sample unit audit.
  CSV replay ignores the old `_jarvis_units` column. Check batches keep their
  own unit table in `DATABASE/test`. Resume checks the task and checkpoint
  against the table without reading every row for units. Use a new scan
  name for checkpoints created with the previous unit format.
- Remove the retired `five` argument and duplicate EggBox scan from archive
  tests. Keep the restart assertion in the existing Factory test.
- Stream Grid candidates and seek directly by index during checks, scans
  and resume. Grid checkpoints no longer write a point cloud. Start a new
  scan name for older Grid snapshots containing a fixed data set.
- Use fixed CSV points or sampler proposals for `Jarvis check`. Keep short
  batches, report empty selections and propagate sampler errors. Feedback
  samplers draw check points from the configured priors with selection applied.
- Preserve YAML booleans in Calculator selection. A false condition skips
  PackID acquisition and shared-mode scheduling. A true condition runs normally.
- Honor Opera module selections during scans and Profile1D reevaluation.
  A skipped call leaves observables and unit provenance untouched.
- Remove `Operas.Modules[].timeout_sec` and its background thread. Delete
  this field from existing cards. Workers wait for each Opera call to finish.
  Calculator and `Jarvis check` timeouts are unchanged.
- Log scan state changes, Worker replacement, Calculator recovery, task
  retries and archive restarts through the existing Jarvis loggers. Include
  checkpoint replay counts and feedback timeout details without logging
  routine PackID allocations or heartbeats.
- Render Profile1D probe values, best likelihood, status and attempt count
  with the Sample logger's formatting convention.
- Skip stale CSV exports when a live HDF5 shard is empty or missing.
  Keep existing files and reuse valid sealed shards when plotting.
- Use only available CSV records in Jarvis check and surface empty inputs
  or invalid columns without generating random replacement points.
- Include rejected steps in MCMC log-likelihood diagnostics. Report undefined
  statistics for constant traces and keep hot replicas out of cold-chain summaries.
- Propagate malformed nested feedback and Redis errors immediately instead
  of polling until the likelihood timeout. Ordinary empty reads still wait.
- Exclude manager pauses that begin during a blocking feedback read, including
  nested sampling. Count overlapping archive and Calculator waits only once.
- Use the current Worker result for archived UUID, status, sample index and
  product metadata even when a replayed CSV contains fields from an earlier run.
- Recheck the Calculator wait allowance for outstanding samples when a
  concurrent reader delivers part of a nested sampling batch at timeout.
- Defer a failed Sample's final submission to the next management tick when
  the archive is full, keeping the manager responsive and the attempt tracked.
- Let managed feedback samplers resume after temporary pauses without consuming
  their feedback timeout. Drain pending results without starting new proposals.
- Match Sample monitor details to the current UUID and Worker PID so a task
  switch or a retry on a replacement Worker cannot show a stale step or start time.
- Show quarantined PackIDs separately from free and busy slots in the monitor
  overview and Calculator details using the existing pool snapshot.
- Retire a dead Worker's FileOperation PID once the service has exited.
  Reusing that PID no longer delays Pack recovery or Sample retries.
- Check for queued feedback before timing out when a Calculator finishes
  after a long wait for a PackID. Preserve MCMC chain routing and the
  normal feedback path.
- Prevent a retried Sample from reading stale output. After all previous
  writers exit, the Worker starts with a clean `@Sdir` and keeps the original
  UUID and bucket. With Sample storage enabled, the previous directory remains
  under `SAMPLE/.retry-*` for diagnosis and is excluded from bucket archives.
- Clear each dead Worker's Calculator PID and start time only after its
  process group exits. Reuse of that group ID can no longer delay recovery
  of other Packs held by the same Worker.
- Reduce per-Sample Redis traffic. Workers publish `busy` once at task claim
  and check the Sample monitor subscription in the same transaction.
  Periodic heartbeats continue during long calculations.
- Lower the default Factory snapshot rate from 120 Hz to 2 Hz. Explicit
  refresh rates still apply. Each monitor frame reads Calculator occupancy,
  quarantine counts and PackID owners together.
- Skip ranking queries when only one shared Calculator mode remains.
  PackID acquisition and YAML tie order are unchanged.
- Remove obsolete Factory and archive compatibility code, the old executor
  comparison script and the test-only Pack recovery shortcut. Recovery tests
  now use the same ownership and writer checks as live scans.
- Return independently drained Packs without waiting for slower sibling groups. Keep the Sample isolated until all its writers have exited.
- After confirmed Worker death, time isolated Calculator groups independently. Verify ownership and process identity before TERM and KILL, then require writer exit before rebuilding and retrying.
- Gate managed Calculator shell commands on PID publication. Record the session leader birth time in the existing writer slots so recovery can reject a recycled PID.
- Record elapsed shadow installation time per physical Pack and compute recovery waits from the last successful install.
- Preserve unarchived SAMPLE/test directories on retries and synchronize replacement UUIDs with sample metadata.
- Charge parallel Dynesty proposals once across checkpoints and batch retirement. Use evaluated calls in nested summaries and require v2 native snapshots for Dynesty and MultiNest.
- Stop admission when an unknown Calculator writer strands a revoked Worker task, even if another PackID is free.
- Retire verified Calculator directories after failed checks while isolating failed archive queues and retaining the error and journal.
- Make repeated Jarvis check runs append safely across sparse sample indices and reused UUIDs without opening formal checkpoints.
- Remove the retired distributed checkpoint builder and its missing-fingerprint fallback. Test Mapper drift through the SQLite reader and atomic dataset writes through the live codec.
- Clear only the failed Calculator job’s invocation if command preparation, opening logs or writer slot allocation fails before spawning.
- Check SAMPLE product metadata across local directories and numbered archives. Reject conflicting copies and refresh the archive inventory during concurrent packing.
- Use Dynesty’s cumulative likelihood calls for batch admission, including live-point setup. Finish already admitted work across restarts without charging returned live points twice.
- Require versioned SQLite checkpoints for built-in samplers. Retire legacy file readers, migration, duplicate engine writes and unindexed writer takeover. Existing files are preserved. Plugin storage is unchanged.
- Stop admission when unknown writers permanently quarantine an entire Calculator pool. Keep waiting for busy Packs and known groups.
- Distinguish pre-spawn pipe exhaustion from uncertain post-spawn transport errors without extra per-job I/O.
- Recheck the SQLite snapshot identity, completion seal and lease before isolating any output on resume.
- Verify nested SAMPLE paths, entry types, link targets and file sizes across directory packing with one metadata digest per sealed shard.
- Seal legacy completions against their source checkpoint, final HDF5 files and chain history when no SQLite snapshot was published.
- Verify legacy AdaptiveBridson UUIDs independently of completion order and include acceptance indices in new samples.
- Track Worker writer files by device, inode and size and reject missing or substituted evidence on same-boot takeover.
- Carry nested sampling iteration and call budgets across repeated resumes. Refuse old in-flight dynamic batches with unprovable call limits.
- Invalidate stale Shadow installs on verified takeover of interrupted or rebuild-pending Packs, including after Redis loss.
- Clear proven Calculator exec failures and keep uncertain writers quarantined without stopping unrelated recovery.
- Resume Calculator scans under a new PackID pool after local controller, Worker and subprocess checks. Preserve sampler state and published results, and release Pack reservations before recording scan completion.
- Skip the extra full CSV parsing pass for sources without explicit UUIDs.
- Verify legacy finite scan UUIDs against their ordered source, including selections and CSV identities.
- Honor disabled checkpoints for SQLite and prevent implicit reuse of prior scan output.
- Validate pending MCMC feedback across successive restarts against its verified archive prefix.
- Drive SQLite snapshot requests from the manager and detect nonresponsive idle writers.
- Protect sealed scans from rollback when the last asynchronous checkpoint lags completion.
- Keep directory products valid when SAMPLE buckets are packed.
- Release imported checkpoint data, avoid hydrating clouds during unit checks and reuse MCMC progress counts.
- Use logical CSV records consistently, normalize sampler names and verify collision-suffixed SAMPLE archives.
- Bind checkpoint identity to LibDeps declarations and resolved executable and source files, excluding build parallelism.
- Reconcile legacy HDF5 history once before migration and enforce UUID uniqueness across verified runs.
- Supervise checkpoint writers, retry failed captures and rebuild adaptive baselines after restarts.
- Carry the logical scan ID across lease epochs for repeated Opera-only crash recovery.
- Preserve rejected legacy checkpoints and stop startup on incompatible or declined resumes.
- Sync sealed shards in the checkpoint writer, verify workflow and SAMPLE products on resume, and save the final finite batch after workers drain.
- Save Dynesty and MultiNest only at idle engine barriers with matching engine, pool and archive cursors. Keep legacy snapshot readers.
- Checkpoint AdaptiveBridson at feedback barriers with transactional site deltas and persistent historical exclusion keys.
- Resume all eight MCMC methods at chain or exchange boundaries, replay durable feedback and verify the streamed history prefix.
- Enable lazy checkpoints for Random, Grid, Bridson and CSV. Restore only missing work and persist fixed coordinates once.
- Publish versioned SQLite checkpoints against sealed HDF5 shards and isolate uncommitted output on resume.
- Add the built-in checkpoint activation policy and a single lazy writer.
  Decide once after ten active minutes and skip scans already halfway done.
- Roll back unpublished Calculator directory reservations after preflight
  failure or early shutdown. Preserve changed markers and published runs.
- Log long-running samples every five minutes with UUID, waiting Calculators,
  held packs and local process IDs. Rate-limit repeated Worker warnings.
- Replace exited Workers while their old attempts and packs remain isolated.
  Requeue after local Calculator groups and FileOperation exit. Reinstall
  affected shadow copies on the next exclusive claim, including warm caches.
- Wait for busy Calculator slots until release or shutdown. Report contention
  on Worker heartbeats and credit overlapping waits once per pending task.
- Bind a SAMPLE bucket once per pending UUID across Worker retries. Complete
  its counters with the guarded result and ACK, including retry exhaustion.
- Give ArchiveManager sole authority to replace a writer after checking
  persisted batches. Track the writer during Worker startup, quiesce the pool
  even if startup fails, and publish manager state changes to the monitor.
- Require a registered Worker generation for queue access, task completion
  and Calculator calls. Retire the UUID-only acknowledgement and bare PackID
  cleanup paths. A delayed reply can only confirm its own attempt.
- Restrict Watchdog to observations. A stale heartbeat cannot trigger a
  process kill, task retry or PackID release. Retry only a revoked attempt
  after the manager has checked for outstanding writers.
- Read Calculator occupancy and Worker ownership from the current manager
  epoch in external monitors. Count quarantined packs separately from free slots.
- Record rejected Calculator points as failed samples after confirmed execution
  exit or an invalid result read. Keep unconfirmed writers and incomplete
  installations isolated, including shared-mode packs.
- Reuse a bounded Calculator thread pool within each Worker and a Portal
  event loop per execution thread. Drain sibling calls after a failure and
  discard loops with unfinished work before returning a Calculator pack.
- Check Calculator selection once before claiming a pack and skip file-service
  requests for unsaved inputs. Preserve temporary output copies and terminal
  events while grouping file-only subprocess lines from the same pipe read.
- Detach Calculator sample logs after failed installation or initialization.
  Reuse an already installed ordinary PackID without reopening its installation
  log or reading its stamp. Shared modes still check the on-disk stamp.
- Run every scan with the five managers through `Jarvis run TASK.yaml`.
  Remove the experimental `--manager-team` flag and its path shortcut.
  Existing task cards, Worker counts and internal Watchdog defaults still apply.
  Python scans and module checks use the same `TaskFactory`.
- Coordinate task retries, Worker replacement, Calculator ownership and archive
  delivery under one controller. Quarantine unconfirmed writers. On a clean
  interrupt, finish active calls and verify archived rows before releasing
  ownership. Resume accepts checkpoint replays of historical UUIDs while
  rejecting duplicate writes within the new run.
- Limit unflushed scan results to 8,192 rows and 64 MiB of encoded payloads.
  Workers wait for capacity before publishing results. Oversized results and
  waits exceeding 60 seconds report an error. These limits do not cap process RSS.
- Manager Team checks UUIDs and batch delivery against a per-run SQLite index
  in the database directory. A replacement writer can confirm a fully written
  batch or retry a proven unwritten batch after the old process exits. Partial
  writes and active SAMPLE bucket layouts require manual reconciliation.
- Skip unused per-point archive receipts for built-in completion samplers,
  retire sealed SAMPLE bucket state to a disk journal, stream HDF5-to-CSV
  exports and spill large resume index gaps to temporary storage. Allow space
  for these files when planning long scans.
- Add a compact agent checklist, complete Grid and MCMC templates and method-aware variable examples.
- Expose operator_checks in validate and agent inspect. JV2-OPR-003 warns about an output
  absent from registered metadata and becomes an error under --strict. Python paths remain unverified.
- Add Jarvis agent results TASK.yaml [--check] --json for read-only archive checks.
  It exits 1 for unreadable or empty archives, wholly missing outputs or no finite declared
  likelihood. Review partial gaps even on exit 0. Run and check keep their execution exit codes.

## 2.1.5 — 2026-12-13
- Require Jarvis-HEP-Sampler 1.2.2 or later for plugins that use the scan card
  to score proposals.
- Require Jarvis-HEP-Portal 1.5.6 or later, which keeps SLHA blocks at several
  scales and labels mixed sfermions, and JarvisPLOT 2.1.17 or later.
- Require Jarvis-Operas 1.6.1 or later. With Typer 0.27 or later, the help pages
  of `Jarvis operas` stopped with an error in earlier versions.
- The bundled project catalog includes the updated EggBox example and the
  CMSSM-DM scans from the paper.
- Task cards can add packages to `EnvReqs.Python.Dependencies` while retaining
  project requirements. For a matching package name, only fields specified by the
  task override the defaults. An explicit empty list still clears the package checks.
- Jarvis orders per-point Calculator and Operas steps from their declared files,
  observables and expressions. The flowchart shows the same dependencies used by
  Workers. Existing `required_modules` entries still specify library prerequisites
  or additional execution order. Validation reports dependency cycles and
  ambiguous producers before a scan starts.
- `Jarvis run --resume` on a scan that has no points left to calculate keeps the
  existing `run_summary` files. Before, it replaced the point counts, run time and
  speed of the original run.

## 2.1.4 — 2026-12-13
### Changed

- `Jarvis validate` checks calculator file actions and output bindings with schemas from the installed Jarvis-HEP-Portal (1.5.5 or later). `Jarvis man` and `Jarvis agent schema` expose the same rules.

- Generate all pairwise scan projections in `images/<scan>/plot.yaml` using
  JarvisPLOT's default styles. The card references sample and nested-result
  CSV files by relative path and shares one sample dataset across figures.
- Build shared libraries under `deps/build/` by default. Each LibDeps
  installation log under `deps/build/logs/` records the command, working
  directory, output, exit code and elapsed time for each step. An explicit
  `LibDeps.path` sets the build root.
- Exclude `deps/build/` from share and repro project archives.
- PyTorch is optional. Install it separately to use the DNN example from
  Jarvis-HEP-Sampler 1.2.2. Generational plugins can request the active scan
  card's parameter mapping, selection and likelihood when scoring proposals.

### Fixed

- `Jarvis project pack` rejects an explicit `--key` without `--encrypt` and
  rejects `--man --encrypt` before writing an archive or manifest.
- Concurrent `Jarvis project fetch` commands targeting the same directory can
  install only one copy. A failed or later fetch leaves the installed project intact.
- On macOS, `Jarvis project fetch` printed the `Jarvis sampler load` command for
  a packaged sampler with an extra `/private` at the start of the path. The
  command now names the installed file.
- Project downloads now cache each index separately and keep its last valid catalog
  when a refresh fails. The official project name and default download directory are now `EggBox`.
- Pass physical coordinates from fixed `Jarvis check` CSV files to CSV
  samplers. The checks use the card's configured parameter and UUID columns.
- `Jarvis run --resume` for a Dynesty or MultiNest scan whose engine had
  already finished before the interrupt now ends with exit 0. It does not run
  the engine again and submits no tasks. Before, it ended as failed with exit 1
  and no error.

### Compatibility and upgrade notes

- Starting with 2.1.4, existing task-card keys, commands and options retain
  their meaning. A replacement spelling keeps the old spelling as an alias.
- The CMSSM example uses Jarvis-HEP-Portal 1.5.4 for SLHA block writing and
  MSSM spectrum conversion. Use JarvisPLOT 2.1.17 for its paper figure styles.
- The 1.6.x releases included a Python port of
  Diver that was only an internal architecture test. It was not a supported
  sampler, and listing it in that README was a mistake. Jarvis-HEP 2.x does
  not include it. Upstream is
  [diveropt/Diver](https://github.com/diveropt/Diver)
  (copyright Elinore Roebber, Pat Scott and Diver Optimisation Solutions).
  Cite Martinez, McKay, Farmer, Scott, Roebber, Putze and Conrad, Eur. Phys. J. C
  77 (2017) 761, arXiv:1705.07959, for results that use Diver.

## 2.1.3 — 2026-11-14

### Changed

- Require `Jarvis run TASK.yaml` to start a scan. A bare task path is no longer
  a run alias. `-h` or `--help` for an unknown command, including
  `Jarvis opera --validate -h`, prints top-level `Jarvis -h`.
- Require `Jarvis-Operas>=1.6.0`. The default environment cards use the same
  minimum.
- Pause new Worker claims while sealed SAMPLE buckets fall behind packing.
  `EnvReqs.V2.factory.archive_backpressure` is enabled in the default
  environment (`high_water_sec: 10`, `low_water_sec: 3`). It applies only when
  SAMPLE storage and packing are on, and not during `Jarvis check`. Feedback
  and completion waits do not count measured admission delay against their
  timeout. Invalid settings report `JV2-ENV-038`.

### Fixed

- Resume allocates SAMPLE bucket numbers above archives and
  `DATABASE/archive_manifest.jsonl` already written for the scan, including
  collision-suffixed tar names.
- Keep packing-progress updates from interrupting a tar write that is already
  in progress. Stop Worker producers before draining the Archiver, and leave
  their Redis queues available until that drain finishes.

## 2.1.2

### Added

- Support optional `checkpoint(state)` and `resume(setup, saved)` hooks for both
  external sampler profiles. Plugins can run without the hooks. Resumable
  plugins use `runtime.pickle` and the source bound to the scan. Use a new scan
  for plugins with older `state.pkl` checkpoints.
- Export `DATABASE/best_fit.json` at the end of a generational scan when the
  installed sampler SDK supports the plug-in's optional `best_fit` hook.
- Support `Jarvis --refs --json` for structured framework and sampler citations.
- Accept `Jarvis -V` as an alias for `-v` and `--version`, including JSON output.

### Fixed

- Allow unit-aware scans to resume through the shared checkpoint protocol.
  Resume verifies the unit identity in the checkpoint, manifest and archived rows.
- Use shared log-likelihood scoring for built-in MCMC, nested samplers and
  generational plugins. Keep zero density distinct from evaluation failure.
- Keep HDF5 writing and scan finalization moving while SAMPLE buckets are
  compressed. If compression exceeds its shutdown window, remaining sample
  directories stay available unpacked.
- Align generated parameter-plot limits with finite sampling bounds, and use
  logarithmic axes for Log and Log-Normal variables, including direct Mapper aliases.
- Preserve canonical module metadata when using legacy import paths, avoiding
  relative-import deprecation warnings without changing module identity.
- Prevent watchdog recovery from combining different tasks' brief idle transitions
  into one timeout. Recheck task ownership before stopping a Worker and publish
  heartbeats in order so an older idle update cannot overwrite busy.
- Report a refused unit resume (`JV2-UNIT-004`) as critical and explain how to
  start a new scan without mixing incompatible rows.
- Report a stalled or stopped Archiver at the end of a scan with the number of
  rows still missing, instead of waiting for the full timeout.
- Keep the sample index on the failure row that the watchdog writes after the
  last retry.

- Preserve nuisance pass-condition failures as failed samples; reject unknown
  nuisance methods, target modes and failure policies before execution.
- Reject non-positive Log prior minima, and report numeric range violations
  directly instead of claiming an integer or float is not a number.
- Keep run and performance counters consistent across nested evaluations and
  Worker retries; use the sampling method name in run summaries.
- Use pipes for FileOperation IPC so killed Workers leave no named semaphore
  queues, and report a stopped FileOperation child promptly.
- Resolve project-local Python modules and `${LibDeps:path}` installation paths;
  reject unknown module dependencies and cycles.
- Keep a blank `LogL` column in CSV exports when every evaluation failed.
- Keep DATABASE archiving fast in long fresh Dynesty and MultiNest scans. Each
  batch no longer re-reads all stored rows to look for duplicates.
- Show generational plugin budgets and a valid calculator-pool example in `man`;
  remove internal milestone text and unrelated nested-method smoke messages.
- Keep only the encrypted archive after a successful `project pack --encrypt`.
- Include the bundled Dynesty licence, author credits and provenance in wheels
  and source distributions.
- Give manifest packages the same project root directory, checksums and
  `.jarvis-pack` records as profile packages. Resolve relative archive outputs
  beside the manifest and preserve file/directory distinctions in exclusions.
- Exclude `.redis/` and `.jarvis2/` runtime directories from share and repro
  packages, including manifest packages with directory includes.
- Show relevant archiver, sample-directory and module-check examples in
  validation errors, and clarify which default environment sections are loaded.

### Changed

- Require `Jarvis-HEP-Sampler>=1.2.1` for host contract 4. The SDK requirement
  has no upper bound. Also require `Jarvis-Operas>=1.5.2` and `JarvisPLOT>=2.1.14`.
- All built-in samplers resume from `runtime.pickle`. Grid and Bridson reuse the
  coordinates and UUIDs stored in `all.pickle` on the first run. Dynesty and
  MultiNest restore the engine from `runtime.pickle`. Use a new scan if you only
  have an older nested checkpoint. `nested_engine.pkl` remains available for
  offline tools.
- MCMC resume restores chain state and replays pending evaluations with their
  original UUIDs and coordinates. Scans without Operas units can import a
  compatible MCMC `state.pkl` if `runtime.pickle` is absent.
- DATABASE is append-only. A fresh scan appends to an existing DATABASE.
  `--resume` can evaluate samples after the last checkpoint again, so some
  rows can appear twice.
- Report the configured checkpoint filename in `Jarvis agent inspect`.
- Allow 30 seconds for the same idle in-flight task, expire Worker heartbeats
  after 60 seconds, and check Workers every 2 seconds by default.
- Write one `images/<scan>/plot.yaml` per scan with the sample plot and any
  available level-set overlay or Dynesty/MultiNest diagnostics. The manual
  `gen-plot-yaml` command produces the same card as scan finalization.

## 2.1.1 — 2026-10-27
### Changed

- Remove the bundled `LatinHypercube` implementation and built-in catalog
  entry. The same algorithm is available as an explicitly loaded external
  sampler in Jarvis-HEP-Sampler's
  [`examples/LatinHypercube.py`](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP-Sampler/blob/main/examples/LatinHypercube.py).
- Require `Jarvis-HEP-Sampler>=1.2.0` without an upper bound. Default
  environment cards and runtime dependency checks use the same minimum.
- Require `Jarvis-Operas>=1.5.1` for the public unit-contract API.

### Added

- Support optional Opera input/output `unit` bindings through registered
  Jarvis-Operas contracts. Inputs declare the source unit; outputs select the
  stored unit. `unit_policy: strict` requires confirmed input units, while
  `canonical` records assumptions for inputs without a source declaration.
- Preserve canonical results and record identities when projecting output units.
  Store units and per-call audit in HDF5 and CSV, including when
  `store_samples: false`. Downstream unit-enabled Operas consume recorded sources.
- Accept JSON Pointer entries in unit-enabled modules alongside dot paths;
  output `entry: ""` preserves the complete canonical result. Unit diagnostics
  identify the affected binding and retain the underlying JO error code.

- Run external feedback samplers through the SDK's generational ask/tell
  interface. `Jarvis sampler load SliceMCMC.py` followed by `Jarvis run` now
  evaluates proposals in Workers and returns LogLikelihood to the plugin.
  The SDK's `SliceMCMC.eggbox.task.yaml` demonstrates the Opera path with a
  20,000 global trial limit.
- Save posterior transitions in `DATABASE/chain.csv`, separately from all
  trial evaluations in `samples.csv`. Sampler summaries distinguish proposal
  budgets, actual Worker evaluations, selection rejects, failures and retained draws.
- Restore feedback plugins from the scan's own source and complete durable
  barriers. Recovery replays unfinished proposals deterministically, deduplicates
  archived evaluations and truncates chain output to its checkpointed prefix.
- Versioned plugin feedback distinguishes valid `-inf` log density from missing
  or invalid scores and calculator failures. Generational evaluations reject
  boolean, NaN and positive-infinite scores; existing built-in feedback stays
  compatible.

- Download the PDF manual with `Jarvis download-manual`, with support for a
  specific GitHub Release, destination path and JSON output. Existing files
  require `--force`; failed downloads preserve the previous copy.
- Show installed versions of all five Jarvis packages below the `Jarvis -v`
  banner. `--version --json` provides the same inventory as structured data.
  Text output respects `NO_COLOR` and omits color codes when redirected.

### Fixed

- Format tiny elapsed times correctly in progress records instead of interpreting
  scientific-notation digits as milliseconds.

- Emit budget progress and periodic algorithm summaries for external feedback
  samplers. Logs distinguish proposals, Worker evaluations, retained transitions,
  failures and durable recovery progress, including resumed runs and early stops.
- Save generational checkpoints at the configured heartbeat instead of at every
  256 evaluations. Archive/chain safety barriers still bound replay memory;
  checkpoint records show the actual saved generation, trial and chain cursors.
- Flush and fsync checkpoint temporary files before atomic replacement, then sync
  the parent directory on POSIX. Serialization or write failures preserve the
  previous checkpoint and clean up the temporary file.

- Keep Redis sampling statistics updating when host metrics are unavailable.
  If Redis fails, retain the previous statistics with a stale indicator while
  host metrics continue to refresh. Each source recovers independently, and
  repeated failures do not flood the log.

### Compatibility and upgrade notes

- `unit` remains optional; cards without unit requests need no migration.
  Function unit contracts are required when requesting conversion. Write
  dimensionless units as the string `"1"`, rather than the YAML number `1`.
- Unit checkpoint resume supports Grid, Random, CSV and Bridson. Changes to
  bindings, unit policy, function contracts or JO version reject incompatible
  resume state. Other samplers support fresh unit runs and reject unit resume.

- Native generational plugins require SDK 1.2.0 with host contract 3. Upgrade
  both HEP and SDK before loading SliceMCMC; plugin API and stream protocol stay 1.
- Use `Sampling.Bounds.max_evaluations` for the global proposal ceiling, including
  initialization, burn-in and selection rejects. It is not a retained-chain target.
  `Sampling.LogLikelihood` is required, and `FeedbackReturn.include_logl` cannot
  be disabled. Failure handling belongs to the plugin; SliceMCMC halts by default.

- Upgrade the SDK to 1.2.0 or newer, obtain `examples/LatinHypercube.py` and
  its matching `.task.yaml` card from Jarvis-HEP-Sampler, and load the file
  with `jsampler load` or `Jarvis sampler load` before starting a new scan
  using `Sampling.Method: LatinHypercube`. An unloaded method is no longer
  listed by `Jarvis sampler list` or accepted in a new task card.
- Keep existing scans' method names and checkpoints unchanged. Scans with a
  valid source binding resume from their saved source with `--resume`, even
  when the former package file or external registration is absent. Moving
  the example does not change the algorithm or the `centered` option.

## 2.1.0 — 2026-10-18

Requires `Jarvis-HEP-Sampler>=1.1.0` (no upper bound) and `packaging>=23.0`;
pip installs both with Jarvis-HEP.

### Added

- External sampler plug-ins through Jarvis-HEP-Sampler. `Jarvis sampler
  init|check|load|list|info|remove` is the same command as `jsampler`; a loaded
  plug-in is used as `Sampling.Method` like a built-in method.
- `LatinHypercube`, shipped as an official plug-in.
- A scan keeps the sampler source it started with. Reloading or removing a
  registration affects later scans only; `--resume` uses the bound source.
  Project packages include the sampler source each scan is bound to.
- `Jarvis man sampler.<Method>` and the `Jarvis man` sampler index include
  registered plug-ins, read from the registry without running plug-in code.
  Plug-in problems use the `JV2-PLG-*` codes.
- `Jarvis agent` describes the `Jarvis sampler` commands and their effects.

### Changed

- `--resume` follows the checkpoint only. Without a checkpoint, or with
  `checkpoint.enabled: false`, it warns and starts from scratch. Changing
  `Sampling.Bounds` or the selection invalidates the checkpoint.
- Bridson writes its point set once to `points.npy` and resumes from it
  without regenerating the points.
- Running a scan again over an existing `DATABASE/` recomputes every point.
  At the end, rows beyond the new scan size and duplicate indices are removed;
  shard files keep their names and unchanged shards are not rewritten.
- `Jarvis run` and `Jarvis check` stop before starting Redis when a registered
  external sampler uses a built-in method name. The error gives the exact
  `Jarvis sampler remove <name> --yes` command.
- Grid and CSV checkpoints record a fingerprint of the point set or the CSV
  file. If it changed, or the checkpoint comes from an earlier release,
  `--resume` discards the checkpoint and starts from scratch.
- An unknown `Sampling.Method` suggests the correctly cased name or
  `Jarvis sampler load`.
- `EnvReqs` Python dependency versions accept `>` as well as `>=`. The default
  environment cards require `Jarvis-HEP-Sampler>=1.1.0` and `packaging>=23.0`.

### Fixed

- `--resume` after an interrupted fresh run no longer counts rows left from
  the previous scan as done.

## 2.0.17 — 2026-10-15

First PyPI release since 2.0.14. It includes the changes prepared as 2.0.15
and 2.0.16 that do not need the Sampler SDK, and has no Jarvis-HEP-Sampler
dependency.

### Added

- `Jarvis redis info|check|install|start`, each with its own help and JSON.
  `install` and `start` print the steps for the detected system; normal scans
  still manage their own Redis.
- `Jarvis agent` for coding agents: CLI contract, search, bundled schema and
  templates, `inspect` for effective card values and their sources, and
  `request` for a feedback email draft (never sent).
- Validation JSON includes manual and navigation hints.

### Changed

- Explicit duplicate YAML keys fail with `JV2-YAML-003`, the field path and
  both locations. Legal merge overrides still work.
- Unknown manual paths and conflicting selectors fail with guidance.

### Fixed

- An unknown Operas function such as `nosuch.f(z)` fails validation with
  `JV2-EXP-001` and the YAML path.
- Worker start-up errors reach the control process; the scan stops and
  cleans up instead of waiting.
- `Jarvis monitor --once --json` prints one JSON object, reports unknown counts
  as `null`, and also returns JSON on errors.
- Passing a scan card to `plot` explains that a plot card is needed and points
  to `Jarvis gen-plot-yaml`.
- Conflicting CLI intent flags are reported before or after the subcommand.
- Scan CPU on macOS and Windows is an estimate from observed process deltas
  and no longer freezes when processes exit.
- Nested samplers report `engine returned` instead of claiming convergence
  when the engine gives no reason.

## Earlier releases

See [GitHub Releases](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/releases)
and [PyPI](https://pypi.org/project/Jarvis-HEP/#history).
