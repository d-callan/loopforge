# LoopForge *(working name)*

**Trustworthy infrastructure + a constrained agentic workflow for building closed-loop genomics modules from declarative specs.**

## Motivation

Two complementary ideas point toward a safer, more scalable way to build scientific workflow infrastructure:

1. **Closed-loop genomics around unchanged tools ([Focaloops](https://github.com/nekrut/focaloop)):**
   Conventional bioinformatics workflows spend 30–50% of their steps moving, sorting, and indexing giant intermediate files (like multi-GB SAM/BAMs), process 100% of reads even when estimates have already settled, and throw away working state when done. Replacing passive file-staging glue around untouched community tools (Salmon, BWA-MEM2, MEGAHIT, etc.) with a 5-stage feedback loop (*Sense & Route → Filter in Memory → Observe Live State → Gate on Convergence → Focus & Freeze Apache Parquet State*) cuts temporary disk and compute by orders of magnitude while turning published cohorts into queryable `.focaloop.tar.zst` archives.

2. **Separating immutable scientific intent from generated orchestration ([Aschmann et al., 2026](https://arxiv.org/abs/2611.11100)):**
   Letting an LLM rewrite scientific algorithms from scratch is unsafe because subtle mathematical or statistical errors silently corrupt results. However, isolating the scientifically validated core as an immutable, human-auditable artifact allows deterministic tools + constrained LLMs to safely generate the surrounding data-handling and orchestration code—provided every generated artifact is rigorously verified against the reference implementation.

### Why combine them?

Focaloops demonstrates that the closed-loop pattern works across six core modalities, but without shared infrastructure and an automated parity harness, anyone wanting a **seventh** loop (e.g., single-cell, spatial, viral tiling, long-read methylation) is back to hand-writing complex streaming pipes or pointing an unconstrained coding agent at a blank repository and hoping it does not silently introduce sampling bias or drop rare signals.

**LoopForge** bridges that gap:
- **Deterministic Runtime & Lowering (`loopforge/runtime`, `loopforge/lowering`):** Pre-verified primitives for wave streaming, coordinate-sort bias guards, zero-BAM FIFO pipes, bounded-RAM accumulators, convergence gates, `.focaloop.tar.zst` Parquet archives, and packaging (containers, Bioconda, Galaxy XML scaffolds, with optional extensions for other workflow engines like Nextflow). The agent never reinvents systems plumbing.
- **Declarative Scientific Spec (`loop.spec.yaml`):** A small, human-auditable contract pinning the untouched community tool(s), convergence metric/threshold, forbidden intermediates, and reference parity requirements.
- **Constrained Agentic Builder (`loopforge build`):** Scoped strictly to writing the thin `DomainAdapter` (CLI flag mapping, in-memory filter predicate, output parser) and repairing it against structured test failures.
- **Reference-Parity Evaluation Harness (`loopforge eval`):** Automatically runs the generated loop side-by-side against the unmodified full-depth reference tool—checking global and rare-tail concordance, sampling-order invariance, zero-BAM compliance, resource reductions, and Parquet archive integrity.
- **Companion Community Registry (`loopforge-registry`):** A central, Galaxy IWC-style home where specs, generated loops, and their verified evaluation reports live together.

## Built for Community Contribution, Iteration & Inspection

LoopForge is designed so domain scientists—not just systems engineers—can **build, iterate on, and trust** new closed-loop modules:

- **Generate new loops from a ~50-line spec:** Write a `loop.spec.yaml` naming the pinned community tool(s), convergence rule, and parity thresholds, then let `loopforge build` generate only the thin `DomainAdapter` on top of the pre-verified streaming runtime.
- **Iterate safely with instant parity checks:** Want to tighten a convergence threshold, add a focus-pass filter, or bump a tool version? Change the spec or adapter and run `loopforge eval` to get an immediate side-by-side comparison against the unmodified full-depth tool (global concordance, rare-tail retention, order-invariance, temp-disk/CPU savings).
- **One inspectable home for loops *and* their evals (`loopforge-registry`):** Every contributed loop lives in a single directory alongside its `loop.spec.yaml`, Galaxy wrapper scaffolds (and any optional workflow-engine exports), and CI-signed `EVAL_REPORT.md` / `eval_report.json`. Reviewers and users don't have to take an agent's word for it—they can inspect the exact scientific contract, the reference datasets tested, and the parity numbers right next to the module.

## Documentation

- [`IMPLEMENTATION_PLAN.md`](IMPLEMENTATION_PLAN.md) — Self-contained architecture, schemas, module contracts, CLI specification, community registry design, and phased milestones (M0–M5) for an independent agent to implement from scratch.
