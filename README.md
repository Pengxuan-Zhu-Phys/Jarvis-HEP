# Jarvis-HEP V2

Jarvis-HEP V2 is a distributed runtime for high-energy-physics parameter scans.
You describe a scan as a validated YAML task card; Jarvis generates parameter
points, evaluates external calculators and/or Python operators in parallel, and
archives observables, sample artifacts, logs, and run summaries.

The distribution is named `Jarvis-HEP` (current source version `2.1.6`). Its
Python import package remains `jarvishep2`, and it exposes a single user-facing
command: `Jarvis`.

## What V2 provides

| Capability | V2 implementation |
| --- | --- |
| Distributed execution | Redis-backed queue with Python `spawn` Workers |
| Parameter sampling | Stable catalog: `Random`, `Grid`, `Bridson`, `AdaptiveBridson`, `CSV`, `Dynesty`, and `MultiNest` |
| Your own samplers | [Jarvis-HEP-Sampler](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP-Sampler) plug-ins: write one Python file, `Jarvis sampler load` it, use it as `Sampling.Method` |
| HEP calculator integration | [Jarvis-HEP-Portal](https://github.com/Pengxuan-Zhu-Phys/Jarvis-Portal) for calculator file I/O |
| Python operators | [Jarvis-Operas](https://github.com/Pengxuan-Zhu-Phys/Jarvis-Operas) for registered operators and expressions |
| Reliability | Checkpoints, resume, graceful shutdown, and per-sample failure artifacts |
| Observability | Validation diagnostics, monitor snapshots, component logs, and performance summaries |
| Project workflow | Scaffold, validate, run, package, fetch, and inspect standalone projects |

`LatinHypercube` is an external sampler example in
[Jarvis-HEP-Sampler/examples](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP-Sampler/tree/main/examples).
With the updated SDK, load `LatinHypercube.py` before using
`Sampling.Method: LatinHypercube` in a new scan. Existing scans resume from
their saved sampler source.

The execution model is deliberately simple:

```text
Task YAML → sampler → Redis → Workers → Archiver
                                      ├─ DATABASE/samples.hdf5
                                      ├─ SAMPLE/<bucket>/<uuid>/
                                      └─ logs/<scan>/ + run_summary.*
```

## Installation

Requirements:

- Python 3.10 or newer
- A Redis-compatible server program (`redis-server`, `redis6-server`, or
  `valkey-server`) installed on the machine; Redis must be 6.2 or newer.
  You do not need to start a service: see below. On Windows, install and run
  both Jarvis-HEP and Redis inside WSL.

From PyPI:

```bash
python3 -m pip install Jarvis-HEP
```

From a source checkout:

```bash
python3 -m pip install -e .
```

Jarvis-HEP requires `Jarvis-HEP-Sampler>=1.2.2` (no upper bound); pip installs it with Jarvis-HEP. For development, install the sibling SDK checkout if you are changing it, then this checkout and the test tools:

```bash
python3 -m pip install -e ../Jarvis-HEP-Sampler
python3 -m pip install -e .
python3 -m pip install "pytest>=7.0" "fakeredis>=2.0" "colorlog>=6.0"
```

Install Redis, but do not start it as a service. Jarvis starts its own Redis
server for each scan and stops it when the scan ends. For example, on macOS:

```bash
brew install redis   # install only; no `brew services start redis`
```

If another Redis is already running on port 6379 (for example one started with
`brew services start redis`), Jarvis cannot use that port. For task cards that
load the project's default environment (the cards made by
`Jarvis project create` do), it picks the next free port and writes it into
`deps/environment_default.yaml`. Other task cards stop with a "port is already
used by another program" error instead.

After the first `Jarvis` command following installation, Jarvis checks whether a
Redis-compatible server executable (`redis-server`, `redis6-server`, or
`valkey-server`) is available. If it is missing, the command's normal output
is followed by a one-time, OS-specific installation hint (written to stderr so
JSON/stdout output remains usable). The hint is advisory only; Jarvis does not
install operating-system packages automatically. This is a PATH check on first
CLI use, not a hook run by `pip install`; it does not verify the server version.
The check marker is stored at `~/.jarvis/redis-install-check-v1`.

You can inspect the environment and read setup instructions at any time:

```bash
Jarvis redis                       # system, executable/version, install/start guidance
Jarvis redis check                 # repeat the PATH and bounded --version checks
Jarvis redis install               # print the installation commands for this OS
Jarvis redis start                 # explain automatic startup and optional manual debugging
Jarvis redis info --json           # machine-readable report; --json works on every topic
Jarvis redis --help                # list the info/check/install/start subcommands
Jarvis redis check --help          # help and options for this subcommand
```

Redis follows the CLI's group/subcommand help layout: the parent lists the
four commands, and each `Jarvis redis COMMAND --help` describes that command's
purpose and options. `--json` works before or after the subcommand, for example
`Jarvis redis --json check` and `Jarvis redis check --json`.

`Jarvis redis` and `Jarvis redis --json` retain the `info` default. `check` exits 1 if the
executable is absent, unusable, too old, or the runtime is native Windows.
These commands do not contact a server, test ports, start a scan, install
packages, or start services. `install` and `start` only print guidance; they do
not invoke the server even to read its version. A successful environment check
confirms the local executable, not a running service or scan readiness.

Installation guidance accounts for repository versions: Ubuntu 20.04/22.04 and
Debian 11 receive the official signed Redis APT repository steps; RHEL-family
8 systems receive the `redis:6` module instructions with the updated AppStream
requirement. Older releases without a verified recipe receive documentation
and upgrade guidance. Use `Jarvis redis install` for the full commands for
your detected system.

The default install includes every Jarvis runtime dependency: the Redis Python
client, `msgpack`, `aiofiles`, Textual Monitor, `Jarvis-HEP-Portal`,
`Jarvis-HEP-Sampler`, `Jarvis-Operas`, and [JarvisPLOT](https://github.com/Pengxuan-Zhu-Phys/Jarvis-PLOT).
Jarvis does not publish optional dependency groups.

See [Installation](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/tutorial/Installation/) for the complete guide and
[Standalone projects](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/running/project/) for how to pack a project.

External feedback samplers are supported with SDK host contract 4. Load the SDK's
`examples/SliceMCMC.py`, then run its `examples/SliceMCMC.eggbox.task.yaml` with
`Jarvis run`. Workers evaluate the real Opera and send LogLikelihood to the
plugin. The card caps global trials at 20,000; `DATABASE/chain.csv` contains
retained posterior transitions, while `samples.csv` contains all evaluations.
External samplers that define both `checkpoint(state)` and `resume(setup, saved)`
can resume from `runtime.pickle` with the same card. Plugins with neither hook
can run normally. `EnvReqs.V2.checkpoint.heartbeat` controls snapshot requests
(default 30 seconds). The checkpoint process writes snapshots independently
of evaluation archiving. The feedback adapter records the saved chain prefix. See
[Write and load your own sampler](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/samplers/external/).

## First run

The project scaffold includes a runnable Bridson + Operas example that does not
need an external calculator:

```bash
Jarvis project create MyScan
cd MyScan

Jarvis validate bin/quickstart_bridson_operas.yaml
Jarvis run bin/quickstart_bridson_operas.yaml
```

The scaffold also contains calculator, CSV, Dynesty, and MultiNest examples.
List the built-in examples with:

```bash
Jarvis man example
```

## Writing a task card

A task card is the YAML file that describes one scan. Every Jarvis command
(`validate`, `check`, `run`, `man`) reads the same set of fields:

- Every card needs three top-level sections: `Scan` (the scan name), `Sampling`
  (how parameter points are chosen), and `EnvReqs` (runtime settings).
- A card also needs at least one of `Calculators` (external programs) or
  `Operas` (Python functions) to compute results for each point.
- Settings for the chosen sampling method go under `Sampling.Bounds`, written
  in lowercase with underscores, e.g. `point_number`.
- Runtime settings go under `EnvReqs.V2`, for example the number of parallel
  `workers` and `checkpoint.heartbeat` (how often, in seconds, progress is
  saved so an interrupted scan can be resumed; minimum 30).
- To test your calculators on a few points before a full scan, use
  `Jarvis check TASK.yaml`.

`LibDeps` builds shared libraries before the scan starts. The default build
directory is `deps/build/`, with one installation log per library under
`deps/build/logs/`. Set `LibDeps.path` to use a different build directory.

A minimal card looks like this:

```yaml
Scan:
  name: my_scan

Sampling:
  Method: Random
  Bounds:
    point_number: 100
    seed: 7
  Variables:
    - name: x
      distribution:
        type: Flat
        parameters: {min: 0.0, max: 1.0}

EnvReqs:
  V2:
    workers: 2

Operas:
  Modules:
    - name: my_operator
      operator: my_package.my_function
```

Jarvis has a built-in manual for every field, so you don't need to guess names:

```bash
Jarvis man                         # interactive YAML authoring guide
Jarvis man --json                  # structured output for tooling and agents
Jarvis man sampler                 # sampler catalog
Jarvis man sampler.ToyMCMC         # reference independent-chain MCMC Bounds
Jarvis man sampler.mcmc-runtime    # MCMC multi-chain Redis pipeline design
Jarvis man yaml.EnvReqs.V2         # one YAML section
Jarvis man calculator.execution.output --type JSON
```

`Jarvis validate` checks a card for mistakes without starting a scan (and
without needing Redis). Run it before every `Jarvis run`.

An expression with no known source for a variable raises `JV2-EXP-002`.
Check spelling and any outputs supplied at runtime. For registered Operas,
`validate --json` and `agent inspect --json` include `operator_checks`.
`JV2-OPR-003` means the available metadata does not list the requested
output. Metadata may be partial. Python import paths remain unverified.
Use `Jarvis validate TASK.yaml --strict` to treat these warnings as errors.

Define each sample variable once in the YAML. Multiple modules can read the
same input. Give their outputs distinct names, even when their selections
are mutually exclusive or one module runs after the other. For example, two
Operas returning `entry: value` can use `name: rate_a` and `name: rate_b`.
If a variable is defined twice, validation reports both YAML locations and
stops before the scan starts.

### Naming variables

Use identifiers such as `energy` for sampling, Mapper and nuisance parameters.
Names are case-sensitive. Write `-energy/100` for a sampled energy. An external
field called `E` can still be read with `{name: energy, entry: E}`.

| Where a name conflicts | Examples |
| --- | --- |
| Expression constants and Python keywords | `E`, `pi`, `Pi`, `PI`, `Inf`, `I`, `class` |
| Sample identity and archive metadata | `uuid`, `status`, `sample_index`, `bucket_id`, `product_list` |
| MCMC chain identity | `chain_id`, `step`, `stage` |
| Nuisance profiling | `NuisanceLogL`, `nuisance_pass` |
| Fields requested in sampler feedback | `logL`, `observables`, `score_present` |
| Worker expressions using a built-in name as a variable | `beta`, `gamma`, `S`, `N`, `sum` |

`LogL` is valid as the explicit likelihood total. A module may supply it
directly when no likelihood step is configured. CSV replay can still read
archived metadata and use the configured UUID column.

`Jarvis validate`, `run` and `check` report conflicts on stderr before the
scan starts. With `--json`, inspect `issues` for the YAML path, reason and
suggested fix. For maintainers, the [reserved name list](jarvishep2/card/reserved_variables.yaml)
ships with Jarvis. Add names to an existing group or add a group with
`names` and `reason`. Changes apply to new processes.

### Optional Opera units

Opera input/output bindings accept an optional `unit`. Input units describe the
source number; output units select the stored number's unit. The expected units
come from the registered Jarvis-Operas function's `unit_contract`, never from
parameter names. For a registered function expecting GeV and returning pb:

```yaml
Operas:
  Modules:
    - name: Limit
      operator: my_physics.limit_prediction
      input:
        - {name: mass_GeV, entry: mass_TeV, unit: "TeV"}
      output:
        - {name: limit_fb, entry: value, unit: "fb"}
```

`mass_TeV: 0.2` reaches the function as `200.0` GeV. A result of `0.038332` pb
is stored as `38.332` fb. Omit `unit` to retain ordinary numeric calling behavior;
there is no card migration. Adding any unit enables JO processing. Optional
`unit_policy: canonical` also enables it with audited canonical assumptions;
`unit_policy: strict` requires confirmed sources for supplied contracted values.
Dimensionless units use the string `"1"`.

Unit-enabled entries accept dot paths or JSON Pointers. Output `entry: ""`
keeps the original record, including its unit, ID and provenance. Within a
sample, downstream unit-enabled Operas can use the current output units.

Each unit-enabled scan writes one `outputs/<scan>/DATABASE/unit_execution.json`.
Its `observable_units` table maps columns to declared units, for example
`{"mass": "TeV", "rate_fb": "fb"}`. It includes canonical output units when
no conversion is requested. Conflicting declarations and compound input
expressions do not establish a column unit. HDF5 and CSV rows omit the unit
audit. CSV replay ignores the old `_jarvis_units` column.

Resume checks the unit table and checkpoint against the current YAML,
registered contracts and Jarvis-Operas version. Start a new scan name for
older unit-enabled checkpoints. `Jarvis check` keeps a separate table in
`DATABASE/test/unit_execution.json`, with the first sample index of each
change in unit configuration.
See [Units](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/package/units/).

## CLI workflow

`Jarvis -v` shows the framework banner followed by a table of locally installed
Jarvis ecosystem versions. `Jarvis --version --json` returns the same inventory
as JSON. Each `Jarvis sampler|operas|plot|portal -v` command prints the child
distribution's official name and version, matching its standalone CLI.

```bash
Jarvis validate TASK.yaml          # validate only
Jarvis check TASK.yaml             # quick test of calculators on a few points
Jarvis run TASK.yaml               # execute a distributed scan
Jarvis run TASK.yaml --resume      # resume from a checkpoint
Jarvis convert TASK.yaml           # refresh DATABASE/samples.csv from HDF5
Jarvis monitor SCAN --json         # read one live monitor snapshot
Jarvis ps --json                   # list process groups, owners and PIDs
Jarvis kill SCAN                   # confirm before stopping the selected group
Jarvis --refs                      # print framework and sampler references
```

Additional integrations are available through native subcommands:

```bash
Jarvis project create MyScan
Jarvis project browse
Jarvis project fetch EggBox
Jarvis sampler init MySampler      # write your own sampler from a template
Jarvis sampler load MySampler.py   # then use Sampling.Method: MySampler
Jarvis portal man
Jarvis operas list
Jarvis gen-plot-yaml TASK.yaml
Jarvis plot path/to/plot.yaml      # Jarvis-PLOT is installed by default
```

A finished scan writes `images/<scan>/plot.yaml` and, by default, renders it.
Add `--skip-render-plots` to keep the YAML and skip automatic rendering.
This avoids the plotting engine's cache maintenance across registered projects.
Use `--skip-draw-flowchart` separately to skip the workflow diagram.
The card plots each pair of scan parameters, colored by `LogL` when available.
A one-parameter scan plots the parameter against `LogL`. A level-set contour
appears on its parameter plane, and Dynesty or MultiNest results add a runplot
to the same card. The figures use JarvisPLOT's standard paper styles and output
defaults. CSV paths are relative to the card, so the project can be moved as a unit.
`Jarvis gen-plot-yaml` regenerates the same card without rendering it.

Use `Jarvis COMMAND -h` for command-specific options. Screen logging defaults
to `WARNING`; use `--console-level INFO`, `--debug`, or `--silence` as needed.
File logs remain available under `logs/<scan>/`.

## AI agents and YAML assistance

Codex, Claude and other agents should start with the installed CLI contract:

```bash
Jarvis agent --brief --json        # short contract retains all rules/workflows
Jarvis man agent-readme --brief --json  # same contract, through the manual index
Jarvis agent --section commands --command run --json
Jarvis agent search "checkpoint heartbeat" --json
Jarvis agent inspect bin/task.yaml --section runtime --json
Jarvis agent schema --list --json  # small schema index
Jarvis agent schema --json         # bundled schemas; all references resolve locally
Jarvis agent template --json       # list task cards and Sampling fragments
Jarvis agent template random-operas --json
Jarvis validate bin/task.yaml --json
Jarvis agent --section workflows --json
Jarvis agent search "stop a running scan" --json
```

The contract includes the installed version, question routes, argument arrays,
command effects, authorization boundaries and authoring workflows. Follow the
installed `man` pages for field names and registered sampler options, and the
owning Portal/Operas/PLOT CLI for runtime behavior. The schema bundle describes
the bundled structural vocabulary; semantic checks still require `validate`.
`Jarvis agent schema --id URI` prints one original schema document or local
JSONPointer fragment from that bundle without fetching the URI. Sampler manual
pages include `options_schema`, `schema_argv` and `bounds_schema_argv`. Omit
`--brief` to read the full original contract; `--section` reads one section.
Search performs keyword discovery and returns real manual/help `next_argv`;
absence of a match is not proof that a feature is unsupported.

`inspect` explains the selected card's loaded defaults, merged environment,
normalized runtime, planned paths and validation, with field sources. Use
`--section paths|runtime|sources|validation|card|policies` to limit output.
Configured worker counts and Redis ports are distinct from runtime selection;
this query does not import user operators, probe ports or create scan resources.

Named templates print their exact YAML to stdout; `--json` adds artifact kind
and prerequisites. Some examples depend on the files copied by `project create`;
Sampling fragments provide a full base-template query and instructions to
replace its `Sampling` block, then validate the composed card. A full card needs
`Scan`, `EnvReqs` and at least one `Calculators` or `Operas` section. Agents should edit the user's
file within the requested scope, use each validation issue's `manual_argv` to
look up the correction, then validate again. Preserve scientific choices and
existing files. Repeated explicit YAML keys in tasks and selected default files
are rejected with the field and both source locations; legitimate YAML merge
overrides remain allowed. Unrecognized manual subtopics fail with parent
navigation instead of returning a misleading successful parent lookup.

`validate` does not execute calculators or start Redis/Workers. A successful
report does not prove runtime or physics correctness. `check` and `run` execute
configured code and create runtime resources. A scan starts only with
`Jarvis run TASK.yaml`. Existing user authorization remains valid, but YAML assistance alone
does not authorize execution, dependency installation or process termination.
CLI onboarding and dependency imports may initialize user caches even during
queries. JSON command output uses stdout; advisory diagnostics use stderr.

### Running and inspecting an authorized scan

Use `Jarvis check TASK.yaml --json` for a short execution test. Inspect those
rows with `Jarvis agent results TASK.yaml --check --json`. Each check appends
to `DATABASE/test`, so its row count can exceed the latest check's budget.

For a background run in a POSIX shell, keep diagnostics separate from the
final JSON object and retain the process ID to collect the exit status.

```bash
session=$(mktemp -d)
Jarvis run TASK.yaml --json --skip-render-plots >"$session/outcome.json" 2>"$session/stderr.log" &
control=$!
Jarvis ps --json
# Once startup completes, replace SCAN with the actual Scan.name.
Jarvis monitor SCAN --json
wait "$control"
```

Prefer Ctrl+C on a foreground scan for a graceful interruption. Before
stopping a group, verify its name, owner and control PID with `Jarvis ps SCAN
--json`. For an authorized non-interactive stop, `Jarvis kill SCAN --yes` can
escalate to SIGKILL. Add `--no-force` to allow only SIGTERM. Refusing a stop
returns 2. Verify termination before restarting. A forced stop can leave no
final JSON or usable checkpoint.

Usage and configuration errors before execution return 2. A runtime
failure returns 1. For an unexpected `ValueError` during a scan or check,
the terminal shows the traceback and JSON reports the error type and message.
An interrupted run returns 130. Check `extras.resume_warning` in the JSON
response before using `resume_command`. If external Calculators may still
be writing, wait for them to exit. Preserve the stopped scan and use
`Jarvis run TASK.yaml --resume --json` with its matching checkpoint.
When a short scan has results but no checkpoint, choose a new `Scan.name`
or move the previous results aside before starting again.

Read `Jarvis agent results TASK.yaml --json` after execution. When the CLI
returns a scan outcome, it writes `DATABASE/run_outcome.json`. A module
check uses `DATABASE/test/run_outcome.json`. A forced exit may leave an
old or missing file.
For a scan, this file and `run --json` include `archived_total` across all
shards. On resume, `archived` can count only new writes. Agent results
compare the full database with `archived_total` to verify completion.
`finished_normally` distinguishes a finished run from an interruption.
Inspect `execution_status` and `result_quality` separately. A finished run
can contain failed samples. Unknown completion requires review. Interrupted,
incomplete and all-failed archives return 1. `planned_points` counts candidates
before selection and can be null for adaptive methods. `failure_examples`
summarizes recent log excerpts and gives the source paths.

For a missing capability, produce an email draft with:

```bash
Jarvis agent request --title "Required feature" --description "Goal and constraints" --json
```

The recipient is `Jarvis.HEP.AI@mail.grokbot.com`, with the exact marker
`Resquest@Jarvis-HEP` (the spelling follows Jarvis-PLOT). Include installed version,
OS/Python/installation method, minimal YAML, commands and diagnostics, actual and
expected behavior, and scientific/compatibility constraints. Report directly in
a maintainer conversation; otherwise provide the draft for the user to submit.
The CLI does not send mail or write the draft to a file.
Use `--yaml`, `--commands`, `--diagnostics`, `--actual`, `--expected`,
`--constraints` and `--installation-method` to fill the matching draft sections.
These inputs are literal text; paths are not read and commands are not executed.
`missing_fields` identifies remaining blanks; `draft_ready` only means all required
text sections are filled, not that their contents were verified or mail was sent.

## Outputs

For a scan named `my_scan`, the project folder typically contains:

```text
outputs/my_scan/
├── DATABASE/
│   ├── samples.hdf5              # results for every evaluated point
│   ├── samples.csv               # same results as CSV, written when the scan finishes
│   └── run_outcome.json          # CLI exit status and counts for the last run
├── SAMPLE/
│   ├── 000001/<uuid>/             # files produced for each point (if kept)
│   └── 000001.tar.gz              # the same files, compressed in groups (if enabled)
├── run_summary.json              # counts, timing and speed of the run
├── run_summary.csv
└── run_summary.txt

logs/my_scan/
├── core.log                      # main process
├── sampler.log                   # choosing parameter points
├── archiver.log                  # writing results to disk
└── worker-00.log ...             # one log per parallel worker
```

While a scan is running, the Archiver alone owns `samples.hdf5`. Use
`Jarvis monitor SCAN --json` for progress. The Archiver reports rows after syncing a
batch to disk. Checkpoints can verify closed, numbered shards without
opening the active file.

`Jarvis plot` reads the CSV files listed in the plot YAML. During a scan,
those files only reflect previously exported data. The Archiver writes
the final CSV when it closes, before automatic plotting starts. After
the Archiver exits, you can read the original HDF5 `records` dataset or
run `Jarvis convert TASK.yaml` to regenerate the CSV files.

Built-in samplers store checkpoints in
`checkpoints/<scan>/<sampler>/checkpoint.sqlite`. Fresh scans enable
periodic snapshots after ten minutes of active scanning if progress is
below halfway or the total is unknown. Keep the checkpoint directory
and scan output together. To resume, use `Jarvis run TASK.yaml --resume`
with the same task definition. Work after the saved boundary can repeat.

Grid generates one candidate at a time, with the last axis changing fastest.
It restores the next candidate index and reconstructs unfinished coordinates
directly from their original indices. No Grid point file is needed. Start a
new scan name for older Grid checkpoints that stored the full point set.
Bridson still saves its point cloud once in `points-<id>.pickle`. Keep the
original input file unchanged for CSV replay.

Grid, Random, Bridson and CSV track unfinished samples by UUID. A terminal
Worker result completes each sample. MCMC checkpoints also preserve chain
state, random generators and pending proposals. Independent chains can save
with evaluations in flight. Coupled methods save after a full round.

**Stopping a scan.** Press `Ctrl+C` once. Workers stop taking new samples
and share a five-second window to finish current work. Closing the archive
and Redis can take a few more seconds. If a Worker must be stopped, a
Calculator it started can keep running. Jarvis reports the last recorded
process group IDs (PGIDs) when available. Wait for these jobs to exit before
reusing their directories. A PGID is diagnostic information only. Jarvis
still checks directory ownership, the saved snapshot and the archived
results before resuming.

**Finishing a scan.** During final SAMPLE compression, Jarvis displays a
notice after one second and repeats it every 30 seconds. It waits while
packing advances. In this phase `Ctrl+C` skips the remaining compression
and lets Jarvis finish verifying the results. Completed archives and
uncompressed directories can coexist. An incomplete archive or a missing
directory still fails verification.

**Saving disk space.** By default Jarvis keeps a folder of files for every
point under `SAMPLE/`. Bucket compression runs alongside HDF5 writes.
For large scans where you only need the numbers in
`DATABASE/`, set:

```yaml
EnvReqs:
  V2:
    store_samples: false
```

Calculators still run normally, but their files are written to a temporary
folder and deleted after each point. Results, error status for failed points,
resume data and the main logs are kept; per-point files and per-point logs
are not. See [`store_samples`](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/core/environment/#store_samples) for details.

### Reading scan diagnostics

Interactive terminals refresh one line. Redirected runs write one plain line per
update. The ETA uses up to 60 seconds of recent completions and waits for 15
seconds of activity after the first new result. It stays unavailable when the
scan has no target or the window has no completions. Restored rows count toward
progress but do not inflate the current run's throughput.

In `run_summary.json`, `peak_alive_workers` counts live processes and
`peak_active_workers` counts Workers simultaneously holding work. A batch
occupies one Worker. Mean busy Workers and utilization use the evaluation time
of committed attempts divided by wall time and, for utilization, configured
Workers. Startup and shutdown count toward wall time. These figures do not
measure CPU load. The mean and approximate median, p95 and p99 cover successful
evaluations. Shared batch costs are divided among the points.

External command time sums individual durations and can exceed wall time.
Time outside commands excludes the union of concurrent command intervals
and includes in-process Python work. Missing measurements remain null.
The automatic quality check reads up to 128 MiB of HDF5 shards by default.
Set `JARVIS_AUTO_QUALITY_MIB` to a non-negative integer to adjust the limit
or to `0` to disable the automatic check. Explicit `Jarvis agent results`
checks always inspect the full archive.

### Reducing Calculator startup costs

The default remains one command sequence per point. Choose at most one of
these options in a module's `execution` block.

- Set `clean_outputs: true` to remove stale declared output files before
  writing the inputs. Use separate paths for inputs and outputs. Only files
  inside the Calculator pack or the sample directory qualify. Remove any
  redundant cleanup command from `commands`.
- Use `batch_size` from 2 to 64 with a program that accepts consecutive
  input and output path pairs. Keep the existing JSON input and output
  specifications and replace the command list, for example

  ```yaml
  execution:
    batch_size: 4
    commands:
      - python3 lzeft_point.py @BatchFiles
    # Keep the input and output lists here.
  ```

  Jarvis expands the final unquoted `@BatchFiles` into quoted paths, one
  `input.json output.json` pair per point in a private temporary directory.
  Programs must accept a single pair as well. The Worker takes available
  points with the same plan without waiting to fill a batch. Grouping applies
  to a single Calculator as the first step, optionally followed by Operas
  and likelihood evaluation. Modes, nuisance profiling, unit execution and
  per-sample monitoring use one pair at a time. The pack is prepared once
  per group. A nonzero exit triggers one isolated retry per pair within the
  same Calculator timeout. A timed-out command is never retried this way.
  Use idempotent programs with independent outputs. Each point still has
  its own status, feedback and archive record. This option is independent
  of `EnvReqs.V2.batch_size`.
- Set `python_callable: "&J/calculators/model.py:calculate"` or
  `python_callable: "package.module:calculate"` in place of `commands`.
  Each Worker loads its function once per module. The function takes a
  JSON object as a Python dictionary and returns a JSON-serializable
  dictionary. Use trusted functions that can safely share a process and
  do not rely on mutable state from previous points. This mode runs inside
  the Worker and does not support command timeouts or `env_setup`.

Both batch and callable execution require one JSON input and one JSON output.
Jarvis uses private paths for the exchange and keeps the configured Portal
mappings and per-sample copies.

## Documentation

- [Online documentation](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/)
- `Jarvis man` — built-in manual for every task-card field, with examples
- [Installation](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/tutorial/Installation/) — installation and Redis setup
- [Command-line reference](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/core/cli/) — all commands
- [Standalone projects](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/running/project/) — packing and sharing projects
- [`store_samples`](https://pengxuan-zhu-phys.github.io/Jarvis-Docs/core/environment/#store_samples) — keeping or discarding per-point files
- [CHANGELOG](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/master/CHANGELOG.md) — changes in each release
- [Project template](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/master/jarvishep2/project_template/README.md) — what
  `Jarvis project create` puts in a new project

### Download the PDF manual

```bash
Jarvis download-manual                              # latest stable release, current directory
Jarvis download-manual --release v2.1.0 -o manual.pdf # specific release
Jarvis download-manual -o ~/Downloads --force         # replace an existing copy
Jarvis download-manual --json                        # machine-readable result
```

The command downloads the `Jarvis-HEP-Manual.pdf` attachment from a public
[Jarvis-HEP GitHub Release](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/releases).
The default `latest` follows GitHub's latest stable release; use `--release TAG`
to select a specific release independently of your installed package version.
A plain version such as `2.1.0` is accepted as `v2.1.0`.

`--output` (`-o`) accepts a file path or an existing directory. Existing files
require `--force`; a failed or interrupted download leaves the original file
intact. Downloads have a 256 MiB size limit and a 30-second network operation
timeout, configurable with `--timeout`. The downloaded file receives basic PDF
header, trailer and transfer-length checks before it is saved. If the release
or attachment has not been published, the command reports this clearly.
Downloading the manual does not require Redis or a GitHub login.

Coming from Jarvis-HEP 1.x? Version 2 replaces it and 1.x is no longer
developed. The command is still called `Jarvis`; check older task cards with
`Jarvis validate` before running them.

## Citation

If you use Jarvis-HEP in your research, please cite:

```bibtex
@article{Guo:2026jarvishep,
  title         = {Jarvis-HEP: A lightweight Python framework for workflow
                   composition and parameter scans in high-energy physics},
  author        = {Guo, Erdong and Jackson, Paul and Yang, Jin-Min and Zhu, Pengxuan},
  year          = {2026},
  eprint        = {2604.25557},
  archivePrefix = {arXiv}
}
```

Please also cite the sampling algorithms you use. `Jarvis --refs` prints the
references for Jarvis-HEP and for each built-in sampler.

## Development history

Jarvis-HEP has been developed since 2019. The first versions were not public
and were written by the authors without AI assistance. After ChatGPT was
released at the end of 2022, the developers began to use generative AI tools,
and that use widened over time. The tools include ChatGPT and Codex (OpenAI),
Claude Code (Anthropic) and Grok Build (xAI). They have assisted with writing,
porting and refactoring code, tests, bug fixes, review, packaging and commit
messages, and with design documents and user documentation.

The authors direct the work and are responsible for the code. Early AI
suggestions were reviewed, copied in by hand and tested manually. Checks now
also include automated tests and acceptance runs managed with
[Jarvis-Forge](https://github.com/Pengxuan-Zhu-Phys/Jarvis-Forge).

## Development

The [historical engineering review](.github/reviews/2026-12-20/README.md)
and its reproduction scripts target revision `96e2e046`. For the current
implementation, see the [Manager Team ledger](.github/reviews/2026-12-20/calculator-packs-ledger.md)
and [built-in sampler checkpoints](.github/reviews/2026-12-20/checkpoint-internal.md).

```bash
python3 -m pip install -e .
python3 -m pip install "pytest>=7.0" "fakeredis>=2.0" "colorlog>=6.0"
python3 -m pytest -q
```

The long-running AdaptiveBridson integration tests are skipped by default;
run them explicitly with `python3 -m pytest -q tests/test_adaptive_bridson.py`
when changing that sampler.

The long-running feedback-loop coverage in `tests/test_ensemble_samplers.py`
is also skipped by default; run it explicitly for EnsembleMCMC/DEMCMC/PT changes:

```bash
python3 -m pytest -q tests/test_ensemble_samplers.py
```

The slow distributed acceptance gates in `tests/test_distributed_acceptance.py`
are also skipped by default; run them explicitly when validating Worker/
Archiver performance:

```bash
python3 -m pytest -q tests/test_distributed_acceptance.py
```

`tests/test_distributed_resume.py`, `tests/test_mcmc_sampler.py`, and
`tests/test_worker_pool.py` are also excluded from the default suite. They
exercise interruption/checkpoint resume, multi-process sampler execution, and
Worker calculator-pool concurrency; run the relevant file explicitly after
changing those paths:

```bash
python3 -m pytest -q tests/test_distributed_resume.py
python3 -m pytest -q tests/test_mcmc_sampler.py
python3 -m pytest -q tests/test_worker_pool.py
```

`tests/test_variable_distributions.py` and `tests/test_worker_failure.py` are
also excluded from the default suite while their V1-card/schema fixture and
calculator-pool SIGKILL fixture are reconciled. Run either explicitly when
working on those paths:

```bash
python3 -m pytest -q tests/test_variable_distributions.py
python3 -m pytest -q tests/test_worker_failure.py
```

## License

Jarvis-HEP is released under the [MIT License](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/master/LICENSE). Bundled third-party
code keeps its own license (for example
[Dynesty](https://github.com/Pengxuan-Zhu-Phys/Jarvis-HEP/blob/master/jarvishep2/sampling/Source/Dynesty/LICENSE)).
