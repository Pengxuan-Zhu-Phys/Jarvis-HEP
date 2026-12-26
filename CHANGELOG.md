# Changelog

User guides and reference documentation are available in
the [online documentation](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/).

## 2.1.6 — 2026-12-27
### Compatibility and upgrade notes

- **Finish ongoing scans in their original environment.** Built-in samplers
  now use versioned SQLite checkpoints. They cannot resume from the
  `runtime.pickle` or `state.pkl` files written by earlier releases. Jarvis
  preserves those files. To start over, choose a new `Scan.name`. Plug-ins
  retain their own checkpoint formats.
- **Remove `Operas.Modules[].timeout_sec` from task cards.** Workers now wait
  for each Opera call to finish. Calculator timeouts and `Jarvis check --timeout`
  still apply. Run `Jarvis validate --strict TASK.yaml` before starting a scan.
- **Update readers of unit metadata.** Scans that track units now store them
  once in `DATABASE/unit_execution.json`. HDF5 rows and CSV exports omit
  `_jarvis_units`. Module checks keep a separate unit table in `DATABASE/test`.
- Validation rejects duplicate sample variables and names that shadow
  expression constants such as `E`. Lowercase `e` remains available.
  Undeclared expression inputs and outputs missing from an operator's
  registered metadata produce warnings that become errors under `--strict`.

### Running and resuming scans

- Fresh scans with checkpointing enabled start saving snapshots after ten
  active minutes if less than half the work is complete or the total is
  unknown. Keep the checkpoint directory and scan output together. Use
  `Jarvis run TASK.yaml --resume` with the same task definition. Work after
  the last snapshot can repeat. If results exist without a usable checkpoint,
  Jarvis refuses to overwrite them.
- Press Ctrl+C once to stop taking new samples. Workers share five seconds
  to finish current work, then Jarvis flushes the archive and reports the
  saved counts. If external Calculators may still be writing, wait for them
  to exit before resuming. The JSON result includes `extras.resume_warning`
  in this case.
- Jarvis replaces failed Workers and checks that previous writers have exited
  before reusing Calculator directories. Retried samples keep their UUIDs
  and get a clean working directory. The monitor shows quarantined slots
  separately from busy and free slots.
- Built-in samplers can wait more than an hour for slow Worker feedback.
  Explicit timeouts still apply. Time spent paused or waiting for a free
  Calculator slot no longer consumes the feedback timeout.
- Workers wait when unflushed results reach 8,192 rows or 64 MiB of encoded
  data. SAMPLE archives now default to gzip level 1. Set
  `EnvReqs.V2.sample_directory.compress_level` from 0 to 9 to adjust it.
  During final packing, Ctrl+C skips remaining compression and lets Jarvis
  verify the retained files.

### Calculator execution

Per-point commands remain the default. To reduce startup costs, set one
of the following options under `Calculators.Modules[].execution`.

- `clean_outputs: true` removes stale declared output files inside the
  Calculator or sample directory before writing inputs. Use separate paths
  for inputs and outputs.
- Set `batch_size` from 2 to 64 for a workflow that starts with a single
  Calculator. End one command with an unquoted `@BatchFiles` to receive
  input and output path pairs. The program must accept a single pair and
  be safe to retry. After a nonzero exit, Jarvis can retry individual pairs
  within the original timeout. Each point keeps its own result and feedback.
- `python_callable: "package.module:calculate"` loads a trusted function
  once per Worker. It accepts and returns a dictionary. Omit `commands`,
  `timeout` and `env_setup`.

Both batch and Python execution require one JSON input and one JSON output.

### Results and diagnostics

- `Jarvis run`, `Jarvis check` and `Jarvis ps` support `--json`.
  Use `Jarvis run TASK.yaml --skip-render-plots` to defer plotting.
  Preflight errors return 2, execution failures return 1 and interrupted
  scans return 130.
- `Jarvis agent results TASK.yaml --json` checks archived samples, UUIDs,
  declared outputs and likelihoods. Compare `execution_status` with
  `result_quality`. Use `--check` to inspect module checks. Interrupted,
  incomplete and all-failed archives return 1. Review partial gaps even
  when the command succeeds.
- After a resume, `archived_total` in `DATABASE/run_outcome.json` includes
  earlier shards. The automatic quality check now covers up to 128 MiB of
  HDF5 data. Set `JARVIS_AUTO_QUALITY_MIB=0` to disable the automatic check.
- Progress estimates use recent completions since startup or resume.
  `peak_active_workers` now counts Workers holding work. Use
  `peak_alive_workers` for live processes. The summary also reports
  utilization, total command time and approximate median, p95 and p99
  times for successful evaluations.

### Sampling and calculation fixes

- Grid generates points on demand. CSV replay rejects duplicate explicit
  UUIDs, and `Jarvis check` reports empty or invalid CSV input without
  substituting random points.
- Profile1D restores the best valid probe and fails the sample if every
  score is NaN. Opera and Calculator selections apply during reevaluation.
- MCMC diagnostics include rejected steps and exclude hot replicas from
  cold-chain summaries. Dynesty and MultiNest retain iteration and call
  budgets across restarts.
- When `root-config` cannot query Minuit2, Jarvis checks whether the matching
  ROOT installation can create the minimizer.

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
