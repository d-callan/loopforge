# LoopForge Implementation Plan

This document is a self-contained implementation specification for **LoopForge** (`loopforge`) and its companion community registry (`loopforge-registry`). It is written so an independent engineering agent can implement the system end-to-end without prior context.

---

## 1. Architectural Principle

The system fuses two mechanisms:
1. **Immutable scientific intent + deterministic lowering + mandatory reference verification** ([Aschmann et al., 2026](https://arxiv.org/abs/2611.11100)): Isolate the scientific contract as a small, human-auditable YAML spec (`loop.spec.yaml`); lower infrastructure deterministically; constrain LLMs strictly to thin, replaceable domain glue; and gate acceptance on automated verification against the unmodified reference implementation.
2. **5-stage closed-loop genomics + reusable Parquet state** ([Focaloops](https://github.com/nekrut/focaloop)): Standardize execution around untouched community CLI binaries through *Sense & Route → Filter in Memory → Observe Live State → Gate on Convergence → Focus & Freeze State* (`.focaloop.tar.zst`).

**Hard boundary:** The agent **never** writes streaming pipe mechanics, random-block samplers, convergence math, Parquet serializers, or evaluation checks. Those live in pre-verified deterministic modules. The agent **only** writes the thin `DomainAdapter` (CLI flag mapping, stream filter predicate, and output-to-accumulator parser) and repairs it until the evaluation harness passes.

---

## 2. Repository 1: `loopforge`

### 2.1 Directory Layout

```text
loopforge/
├── pyproject.toml
├── README.md
├── IMPLEMENTATION_PLAN.md
├── src/loopforge/
│   ├── __init__.py
│   ├── cli.py                  # Typer CLI: validate-spec, build, eval, run, query
│   ├── spec/
│   │   ├── schema.py           # Pydantic v2 models for loop.spec.yaml
│   │   └── loader.py           # YAML load, schema + invariant validation
│   ├── registry.py             # Resolves loop names/aliases, gate metrics, backends, comparator fns; entry_points() plugins
│   ├── runtime/                # Deterministic, pre-verified infra (agent read-only)
│   │   ├── types.py            # Shared dataclasses: ReadRecord/ReadBatch/PilotConfig/FocusState/WaveObservation
│   │   ├── streamers.py        # ReadSource transport (byte-budgeted, SSRF-safe, retry/prefetch) + sort-bias guard
│   │   ├── pipes.py            # Zero-BAM FIFO/subprocess pipes, RSS + temp-disk accounting
│   │   ├── state.py            # Bounded-RAM Accumulator ABC & wave checkpointing
│   │   ├── gates.py            # Convergence gates (delta, noise/var ratio, breadth) + fallback
│   │   ├── data_assets.py      # Layered asset resolver (env/cache/CVMFS/download) + identity-pinned overrides
│   │   ├── archive.py          # .focaloop.tar.zst Parquet writer/reader + capability-driven validation
│   │   └── query.py            # Capability-dispatched query engine + sequential alpha-investing control
│   ├── backends/               # Optional swappable statistical backends (e.g., DE: pydeseq2 vs opt-in edgeR)
│   │   └── base.py             # Backend Protocol + Availability check (opt-in heavy deps stay external)
│   ├── adapter/                # Interface contract that agent-generated code must implement
│   │   └── base.py             # DomainAdapter ABC + SimpleNamespace-backed AdapterConfig
│   ├── lowering/               # Deterministic code/package generation (no LLM)
│   │   ├── runner_gen.py       # Emits standalone CLI entrypoint wrapping DomainAdapter + runtime
│   │   ├── container_gen.py    # Emits Dockerfile / Conda env YAML from pinned tool versions
│   │   └── workflow_gen.py     # Emits starter Galaxy XML scaffold (hand-finished); optional Nextflow/Snakemake extension hooks
│   ├── agent/                  # Constrained agentic workflow
│   │   ├── llm.py              # Model-agnostic OpenAI-compatible client + structured output
│   │   ├── sandbox.py          # Isolated workdir runner (no network/creds during adapter tests)
│   │   ├── prompts.py          # System/task prompts scoped to DomainAdapter contract
│   │   └── builder.py          # State machine: plan → gen → lint → dry_run → eval → repair
│   └── eval/                   # Reference-parity & resource evaluation harness
│       ├── runner.py           # Executes unmodified reference vs. generated loop side-by-side
│       ├── metrics.py          # Concordance (r, F1, Jaccard), rare-tail retention, order-bias
│       ├── resources.py        # Wall time, CPU-s, peak RSS, cumulative temp disk delta
│       └── report.py           # Emits eval_report.json + EVAL_REPORT.md + PASS/FAIL
├── tests/
│   ├── unit/                   # Streamers, gates, archive, spec validation, lowering
│   ├── fixtures/               # Tiny synthetic FASTQ/CRAM/reference + mock CLI tool
│   └── integration/            # End-to-end mock-agent + real-eval parity test
└── examples/
    └── kmer_count/             # Minimal runnable reference loop
        ├── loop.spec.yaml
        └── adapter.py          # Hand-written example adapter
```

### 2.2 `loop.spec.yaml` Schema (`src/loopforge/spec/schema.py`)

Every loop is defined by a declarative YAML file validated with Pydantic v2:

```yaml
spec_version: "0.1"
name: "expression-loop-example"
aliases: ["panexpr"]               # Optional legacy/CLI aliases
domain: "transcriptomics"          # transcriptomics | variants | chromatin | microbiome | assembly | annotation | other

core_tools:
  - name: "salmon"
    version: "1.10.3"
    container: "quay.io/biocontainers/salmon:1.10.3--h6dccd9a_2"
    role: "quantifier"
  - name: "fastp"
    version: "0.23.4"
    container: "quay.io/biocontainers/fastp:0.23.4--hadf994f_3"
    role: "trimmer"

data_assets:                       # Optional external reference panels/sketches (never bundled in wheel)
  - key: "host_depletion_sketch"
    required: false
    allow_user_override: true      # User override requires explicit --resource-<key>-release identity

backends:                          # Optional swappable statistical backends (anti-abstraction: only real categories)
  de:                              # Query modes like de_contrast dispatch through this category
    default: "pydeseq2"
    optional: ["edger"]            # Heavy opt-in deps (e.g. R) checked via Backend.available()

input_contract:
  formats: ["fastq.gz", "cram", "sra", "logan_unitig"]
  coordinate_sorted_allowed: false   # If false, runtime rejects sorted unindexed FASTQ
  slice_strategy: "random_block"    # Required when coordinate_sorted_allowed: false (anti chr1-bias)
  pilot_reads: 50000
  wave_byte_budget: 67108864       # Max bytes fetched per wave; adapters may also cap records/wave
  samples: "--samples <sheet.tsv>"  # sample_id → input URI(s); populates state_schema sample_id

stages:
  sense_and_route:
    detect_layout: true              # single-end vs paired-end, strandness
    allow_remote_slices: true
  filter_in_memory:
    description: "Trim adapters and drop rRNA/settled-abundant reads in FIFO pipe without BAM"
    forbidden_intermediates: ["*.bam", "*.sam"]
  state_schema:
    primary_key: ["sample_id", "feature_id"]
    counters:
      - { name: "est_counts", dtype: "float64" }
      - { name: "tpm", dtype: "float64" }
  convergence_gate:
    metric: "median_abs_log2fc_delta"
    threshold: 0.05
    min_waves: 2
    max_depth_fraction: 1.0          # --full-depth flag overrides gate to 1.0
  focus_pass:
    enabled: true
    trigger: "after_convergence"
    description: "Mask settled abundant features (k=31) and stream remaining reads for rare tail"

native_kernels: []                 # Entries: {name, artifact: <pkg path or sha256-verified asset>}; never LLM-generated

outputs:
  primary_files: ["quant.tsv", "de_results.tsv"]
  archive_format: "focaloop.tar.zst"   # Format name kept for Focaloop-ecosystem interop
  state_requirements:              # Capability-driven archive validation (files, prefixes, or Parquet tables)
    - { path: "state.parquet", kind: "file" }
    - { path: "metadata.parquet", kind: "file" }
  query_modes: ["warm_sql", "de_contrast"]  # Empty list [] = query explicitly unsupported (e.g. annotation-only)

reference_eval:
  reference_command: "salmon quant -i {index} -l A -1 {r1} -2 {r2} -o {out_dir}"
  # Template vars ({index},{r1},{r2},{out_dir}) must map to keys declared on each dataset
  # or reserved runtime vars ({out_dir}); spec/loader.py rejects unknown template vars.
  datasets:
    - id: "synthetic_cohort_small"
      source: "fixtures://rna_titration_mini"     # fixtures:// resolves via registry fixtures.yaml
      ground_truth: "fixtures://rna_titration_mini/truth.tsv"
      vars: { index: "fixtures://salmon_idx_mini", r1: "r1.fq.gz", r2: "r2.fq.gz" }
  comparison:                      # How eval compares primary outputs vs reference
    join_keys: ["feature_id"]
    columns:
      log2fc: { comparator: "pearson_r", threshold: "min_pearson_r" }
      est_counts: { comparator: "pearson_r_bottom_tertile", threshold: "min_rare_tail_r" }
  thresholds:
    min_pearson_r: 0.95
    min_rare_tail_r: 0.90            # Bottom 33% expressed features
    max_order_bias_delta: 0.02       # Drift between original vs shuffled input stream
    min_temp_disk_reduction_x: 5.0   # Resource thresholds warn by default
    enforce_resource_thresholds: false  # true => resource misses are FAIL, not WARN
```

**Static Invariant Checks (`spec/loader.py`):**
- Reject specs missing pinned `version` + `container` for every entry in `core_tools`.
- Reject `coordinate_sorted_allowed: true` if `convergence_gate` can stop before `1.0` without an explicit `slice_strategy: random_block`.
- Reject specs without at least one `reference_eval` dataset and numeric parity threshold.
- Reject `backends` categories outside the explicitly supported registry (anti-abstraction rule: avoid speculative interfaces like `peak-caller` that conflict with zero-BAM contracts).
- Reject `convergence_gate.metric` values that do not resolve to a registered `gates.py` evaluator via `registry.py`.
- Reject `reference_eval` template vars not declared on the dataset (`vars`) or in the reserved runtime set (`{out_dir}`).
- Reject `comparison.columns` referencing comparators not in the `metrics.py` comparator registry.
- Enforce actionable errors: all registry/spec lookup failures must name the registry, the missing key, and available options.

### 2.3 Deterministic Runtime Infrastructure (`src/loopforge/runtime/`)

Implement with zero LLM calls and full unit test coverage.

**`runtime/types.py`** defines the shared dataclasses every other module (and the `DomainAdapter` contract) uses: `ReadRecord` (name, seq, qual, mate info), `ReadBatch` (records + `network_bytes` + `local_bytes`), `PilotConfig` (detected layout/params), `FocusState` (settled-feature mask), `WaveObservation` (typed feature/sample deltas), `GateDecision` (converged, metric_value, wave_index, fraction_streamed), and `Availability` (backend probe result: available / unavailable + reason).

**`registry.py`** is the single resolution point for: loop names + `aliases` → specs, `convergence_gate.metric` → `gates.py` evaluators, `backends.<category>` → `Backend` implementations, and `comparison` comparator names → `metrics.py` functions. Third-party `entry_points()` loading normalizes `SelectableGroups` (Python 3.10+) and wraps factories so resolution returns instances lazily — a broken plugin fails only on its own name.

1. **`streamers.py` (Transport-Only Unification):**
   - `ReadSource` protocol (`open`, `read_batch(max_bytes) -> ReadBatch(records, network_bytes, local_bytes)`, `bytes_consumed`, `exhausted`, `close`) with shared `SourceBase` handling retry/backoff, byte accounting, prefetching, and SSRF URL validation.
   - Implementations: `LocalGzipSource`, `HttpRangeSource` (HTTP 206), `IndexedCramSource` (`.crai` random window order), `SraSource`, and `LoganUnitigSource`.
   - **Important semantic boundary:** Unify *transport and byte accounting* only—do **not** flatten domain record semantics (e.g., paired-end interleaving vs. per-sample cohort accounting); `DomainAdapter` adapts `ReadRecord` to its internal representation.
   - `SortOrderGuard`: Samples `pilot_reads` + tail check; if `coordinate_sorted_allowed=False` and read names/coordinates show genomic sort order in an unindexed file, raises `SortedStreamError` instructing the user to shuffle or index.
   - `ShuffledStreamer`: Deterministic seeded permutation wrapper used by `eval/` to test sampling-order invariance.
   - `build_source(uri, hints) -> ReadSource` factory (in `registry.py`): the one place new transports are registered so a new source kind becomes available to every loop without touching runtime code.

2. **`pipes.py`:**
   - `ZeroBamPipeline`: Launches `core_tools` connected via OS named FIFOs (`os.mkfifo` in `/dev/shm` or temp dir) or `subprocess.Popen` stdout→stdin chains.
   - Polls `/proc/<pid>/status` (or `resource.getrusage` / cgroup v2 `memory.peak`) for peak RSS and watches workdir for any files matching `forbidden_intermediates` (`*.bam`, `*.sam`), failing immediately if a tool leaks a forbidden intermediate to disk.
   - Supports pre-compiled native C99/OpenMP helper kernels (declared in spec, never LLM-generated inside `adapter.py`).

3. **`state.py` & `gates.py`:**
   - `Accumulator` tracks `current_state` and `previous_wave_state` in bounded-memory arrays/tables (`numpy` / `pyarrow`).
   - `gates.py` implements standard convergence evaluators:
     - `median_abs_delta(prev, curr, key, eps)`
     - `noise_to_biological_variance_ratio(counts_matrix)`
     - `breadth_stabilization(prev_cov, curr_cov)`
     - Returns `GateDecision(converged: bool, metric_value: float, wave_index: int, fraction_streamed: float)`.

4. **`data_assets.py`:**
   - Resolves external reference panels/sketches through the layered chain (`LOOPFORGE_DATA_DIR` → XDG cache → `sys.prefix`/CVMFS → verified download), respecting `LOOPFORGE_OFFLINE > per-call flag > LOOPFORGE_DATA_AUTO_DOWNLOAD > default`.
   - Supports `--resource-<key>` user overrides **only** with explicit `--resource-<key>-release` identity (refuses anonymous overrides).
   - Records resolved `(key, release, sha256, provenance)` in `metadata.parquet` and logs any cross-release transitions in `query_log.parquet` so re-queries never silently drift.

5. **`archive.py`, `query.py`, & `backends/`:**
   - Writes `.focaloop.tar.zst` containing `state.parquet`, `metadata.parquet`, `manifest.json` (`sha256` of every file + spec + container digest + resolved data assets), and `query_log.parquet`.
   - **Capability-driven validation & dispatch:** `archive.py` validates archives against `spec.outputs.state_requirements` (exact files, prefixes, or Parquet tables) rather than a hard-coded switch; `query.py` checks `spec.outputs.query_modes` and raises `QueryUnsupported` (listing supported modes) when unsupported.
   - `query.py` executes DuckDB/PyArrow SQL or Python predicates over `state.parquet` and updates an alpha-investing wealth ledger (`alpha_spend`, `alpha_wealth`) for sequential hypothesis testing.
   - `backends/base.py`: `Backend` protocol with `available(ctx) -> Availability` so optional heavy backends (e.g., R/`edgeR`) stay out of default containers and fail/skip cleanly when absent.
   - **Config & plugin discipline:** `AdapterConfig` is `types.SimpleNamespace`-backed (preserving `[]`/`in`/`del`, avoiding dict-method shadowing on param names like `items`/`keys`/`get`); external `entry_points()` discovery normalizes `SelectableGroups` for Python 3.10+ and wraps factories to return instances lazily.

### 2.4 Domain Adapter Contract (`src/loopforge/adapter/base.py`)

This is the **only** Python interface the agent implements:

```python
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Iterable


class DomainAdapter(ABC):
    def __init__(self, config: "AdapterConfig") -> None:
        """Spec-derived params via SimpleNamespace-backed config (supports []/in/del)."""
        self.config = config

    @abstractmethod
    def sense_pilot(self, pilot_records: Iterable["ReadRecord"]) -> "PilotConfig":
        """Inspect pilot slice; return layout/parameters for the core tool."""

    @abstractmethod
    def build_tool_argv(
        self,
        pilot: "PilotConfig",
        wave_idx: int,
        focus_mask_path: Path | None,  # runtime materializes FocusState here before focus waves
    ) -> list[str]:
        """Return exact CLI argv for the untouched core tool reading from stdin/FIFO."""

    @abstractmethod
    def filter_record(
        self,
        record: "ReadRecord",
        pilot: "PilotConfig",
        focus_state: "FocusState | None",
    ) -> bool:
        """Return True to pass record into the pipe, False to drop in memory."""

    @abstractmethod
    def parse_tool_output(self, wave_output_dir: Path) -> "WaveObservation":
        """Parse this wave's tool output dir into standardized feature/sample deltas."""

    def build_focus_mask(self, state: "Accumulator") -> "FocusState | None":
        """Optional: construct in-memory mask of settled features for focus pass."""
        return None
```

### 2.5 Deterministic Lowering (`src/loopforge/lowering/`)

Given a validated `loop.spec.yaml` + a passing `DomainAdapter` module:
- `runner_gen.py`: Generates a standalone Python CLI (`<loop_name>/run.py`) wiring `build_source()` → `ZeroBamPipeline` → `DomainAdapter` → `Accumulator` → `Gate` → `ArchiveWriter`, automatically exposing `--full-depth` and `--max-waves`.
- `container_gen.py`: Generates `Dockerfile` + `environment.yml` pinning exact `core_tools` versions + `loopforge-runtime`.
- `workflow_gen.py`: Generates a **starter Galaxy XML scaffold** (macro-pinned version/container + `<outputs>` for primary files and `focaloop.tar.zst`). Production Galaxy XMLs with nested `<conditional>` trees, collections, and data-table selectors remain **hand-finished** and validated with `planemo` / XML lint in CI. Optional workflow-target hooks (e.g., Nextflow DSL2 or Snakemake stubs) can be added as extensions.

### 2.6 Constrained Agentic Workflow (`src/loopforge/agent/builder.py`)

Executed via `loopforge build --spec <path> --out <dir> [--max-repairs 4]`:

1. **Plan:** Parse `loop.spec.yaml`, inspect `--help` output of the pinned `core_tools` inside their container, and summarize exact CLI flags/output formats.
2. **Generate Adapter:** Prompt LLM with `DomainAdapter` ABC, `spec`, and tool `--help` to emit **only** `adapter.py` + `test_adapter_unit.py`.
3. **Static Guardrails:**
   - AST check on `adapter.py`: require `DomainAdapter` subclass; forbid importing `subprocess`/`os.system`, opening FIFOs itself, direct network clients (`requests`/`httpx`/`urllib`), or writes outside its provided workdir — the adapter maps argv/filters/parsing only; `ZeroBamPipeline` owns process execution.
   - Run `ruff` + `mypy --strict` + `pytest test_adapter_unit.py`. **Trust note:** the agent's own unit tests are scaffolding, not the acceptance gate — acceptance is decided exclusively by the parity eval below.
4. **Dry Run:** Execute `lowering/runner_gen.py` on the spec's synthetic fixture in `sandbox.py` (isolated workdir, fixtures mounted read-only, no network/creds).
5. **Parity Eval (`eval/runner.py`):** Run unmodified `reference_command` vs. generated loop.
6. **Repair Loop:** On failure (lint, runtime, or parity below threshold), feed the **structured failure diff** (e.g., `pearson_r=0.81 < 0.95`, `rare_tail_r=0.72 < 0.90`, `forbidden intermediate created: tmp.bam`) back to the LLM to patch `adapter.py` only. Abort after `max_repairs` with full diagnostic bundle.

### 2.7 Reference-Parity Evaluation Harness (`src/loopforge/eval/`)

Executed standalone via `loopforge eval --spec <path> --adapter <path> --out <report_dir>` (requires a container runtime — Docker or Apptainer — for `core_tools[].container` execution):

1. **Baseline Run:** Executes `reference_eval.reference_command` in a clean temp directory using the pinned container; records wall time, CPU-s, peak RSS, and cumulative bytes written to disk.
2. **Closed-Loop Run:** Executes the lowered loop on the same dataset(s); records the same resource metrics + wave count + stopping depth fraction.
3. **Order-Invariance Run:** Executes the closed-loop run on a deterministically shuffled copy of the input stream (`ShuffledStreamer`) and measures result drift vs. the unshuffled closed-loop run. Applies to record-level sources; indexed/region-sliced sources (`.crai` windows, `logan_unitig`) are order-decoupled by construction and this check reports `SKIPPED`.
4. **Concordance & Integrity Checks (`metrics.py`):**
   - Joins primary outputs vs. reference outputs on `comparison.join_keys` and applies the `comparison.columns` comparators (registered in the `metrics.py` comparator registry: `pearson_r`, `spearman_r`, `pearson_r_bottom_tertile`, `precision_recall_f1`, `jaccard`, `max_abs_delta`), each gated by its named threshold — resource thresholds (`min_temp_disk_reduction_x`, etc.) emit WARN unless `enforce_resource_thresholds: true`.
   - Archive validation: `.focaloop.tar.zst` unpacks cleanly, `sha256` manifest verifies, `loopforge query` returns non-empty valid rows for every declared `query_modes` entry.
5. **Outputs:**
   - `eval_report.json` (all metrics, resource ratios, container digests, git commit, `verdict: PASS | FAIL`).
   - `EVAL_REPORT.md` (summary table comparing Reference vs. Generated Loop).

### 2.8 CLI Surface (`src/loopforge/cli.py`)

- `loopforge validate-spec <spec.yaml>`
- `loopforge build --spec <spec.yaml> --out <dir> [--max-repairs 4] [--mock-llm]`
- `loopforge eval --spec <spec.yaml> --adapter <adapter.py> --out <report_dir>`
- `loopforge run --spec <spec.yaml> --adapter <adapter.py> --samples <sheet.tsv> [--full-depth]`
- `loopforge run --loop <name> --samples <sheet.tsv>` — resolves spec + verified adapter via `registry.py` (installed package or `LOOPFORGE_REGISTRY`)
- `loopforge query <archive.focaloop.tar.zst> --mode <query_mode> [--sql "<query>"] [--alpha-spend 0.05]` — `--sql` implies `warm_sql`; other modes dispatch through declared `query_modes`/`backends`

---

## 3. Repository 2: `loopforge-registry` (Community Specs & Evals)

A separate lightweight repository modeled on **Galaxy IWC** (with optional community extensions for other workflow engines) where scientists contribute specs and inspect verified benchmarks without touching the core engine:

```text
loopforge-registry/
├── README.md
├── registry.json                   # Auto-generated index of verified loops + versions + badges
├── loops/
│   └── <domain>/<loop_name>/
│       ├── loop.spec.yaml          # Human-reviewed scientific contract
│       ├── fixtures.yaml           # Maps fixtures:// URIs to checksummed accessions/test data
│       ├── generated/              # Verified adapter.py + Galaxy XML scaffold (optional other targets)
│       └── evals/
│           ├── eval_report.json    # CI-signed parity & resource report
│           └── EVAL_REPORT.md      # Human-readable benchmark summary
└── .github/workflows/
    ├── pr-verify.yml               # Runs `loopforge validate-spec` + `loopforge eval` + planemo/XML lint on PRs
    └── publish.yml                 # Updates registry.json, pushes container/Bioconda/ToolShed PRs
```

### Community Contribution & Trust Flow
1. A contributor opens a PR adding `loops/<domain>/<loop_name>/loop.spec.yaml` (either with a self-written `adapter.py` or requesting CI/agent generation via `loopforge build`).
2. Reviewers **do not** have to audit complex streaming C/Python plumbing—they review the ~50-line `loop.spec.yaml` (core tool versions, convergence rule, parity thresholds) and the CI-generated `EVAL_REPORT.md` proving parity against the unmodified reference tool.
3. On merge, CI tags the release, updates `registry.json`, and publishes the container + Galaxy ToolShed wrappers (with optional downstream workflow-target exports).

---

## 4. Phased Implementation Milestones

Execute in order; each milestone must have passing tests before advancing:

- **M0 — Project Scaffold & Spec Schema:** `pyproject.toml`, `spec/schema.py`, `spec/loader.py`, `cli.py` (`validate-spec`), unit tests for valid/invalid specs (including sort-order invariant).
- **M1 — Deterministic Runtime, Registry & Archive:** Implement `runtime/types.py`, `registry.py`, `streamers.py`, `pipes.py` (with forbidden-intermediate watcher), `state.py`, `gates.py`, `data_assets.py`, `archive.py`, `query.py`, `backends/base.py`. Test using a deterministic mock CLI tool (e.g., a toy Python k-mer/word counter reading stdin).
- **M2 — Adapter Contract & Lowering:** Implement `adapter/base.py` and `lowering/{runner_gen,container_gen,workflow_gen}.py`. Verify a hand-written `examples/kmer_count/` (`loop.spec.yaml` + `adapter.py`) runs end-to-end and produces a valid `.focaloop.tar.zst`.
- **M3 — Evaluation Harness:** Implement `eval/{runner,metrics,resources,report}.py` and `loopforge eval`. Verify it catches a deliberately broken adapter (e.g., one that drops rare features or writes a `.bam` file) as `FAIL`, and passes the hand-written example.
- **M4 — Constrained Agentic Builder:** Implement `agent/{llm,sandbox,prompts,builder}.py` and `loopforge build`. Test with both a deterministic mock LLM (in CI) and a live LLM on `examples/kmer_count/loop.spec.yaml` + one real bioinformatics tool (e.g., `salmon` or `minimap2` on a tiny fixture).
- **M5 — `loopforge-registry` Bootstrap:** Create the companion repo layout, `pr-verify.yml` GitHub Action calling `loopforge eval`, and seed it with the first verified example + `eval_report.json`.
