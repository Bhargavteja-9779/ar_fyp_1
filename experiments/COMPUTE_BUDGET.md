# Compute Budget — measured, not estimated

| Field | Value |
| --- | --- |
| Semester | WINSEM2026-27 |
| Class number | VL2026270505365 |
| Course code | BCSE498J |
| Course title | Project - II / Internship |
| Project title | ResistNet: Decoding Antibiotic Resistance Directly from Bacterial DNA |
| Type | PJT |
| Student | 20118 - RAGAVAN K |
| Credits | 5 |

**Hardware measured on:** 4 CPU cores, 15 GB RAM, **no GPU**, ~61 GB usable disk.
**Measured 2026-12-28.** Every figure below comes from a timing run on this machine, not
from an estimate.

## Measured rates

| Operation | Measurement | Basis |
| --- | --- | --- |
| AMR gene feature fetch (BV-BRC API) | 33.5 s per 60 genomes | real fetch, 4,976 rows returned, 83 genes/genome |
| → projected for 17,449 dual-labelled genomes | **2.7 h** | linear in genome count |
| → projected for all 66,589 genomes | 10.3 h | not required by the design |
| LogisticRegression, elasticnet (saga) | 3.0 s | 8,000 × 1,500 matrix |
| RandomForest, 300 trees | 2.8 s | same |
| LightGBM, 300 rounds | 0.7 s | same |
| **Mean single fit across three families** | **2.2 s** | same |

The model timings use a randomly generated matrix at realistic shape. That probe is an
engineering benchmark for scheduling only; it produces no research result and is never
reported as one.

Bulk FTP download was tested and is **not available** — the environment's proxy is HTTPS-only,
so `ftp://ftp.bvbrc.org` returns nothing. The API route above is therefore the only one.

## Projected experiment grid

Counting one "fit" as one train-plus-evaluate on one fold, with 5 repeats of 5-fold
cross-validation (25 fits) per cell, three model families, four split regimes, and **12
species–antibiotic pairs** carrying the full factorial:

| Experiment | Cells | Fits | Single-process |
| --- | --- | --- | --- |
| E2 label decomposition | 12 pairs × 4 conventions × 4 regimes | 14,400 | 8.8 h |
| E3 cohort decomposition | 12 × 5 admission rules × 4 regimes | 18,000 | 11.0 h |
| E4 intermediate conventions | 12 × 4 conventions × 4 regimes | 14,400 | 8.8 h |
| E7 robustness | reduced grid | ~5,000 | 3.1 h |
| **Total** | | **~52,000** | **~32 h** |

Fits are independent, so they parallelise across the 4 cores with `n_jobs=1` per fit, which
is more efficient than parallelising inside each fit. **Projected wall time: 10–14 h.**

## Total to a complete result set

| Stage | Wall time | Nature |
| --- | --- | --- |
| Phase C remainder — features, QC, species check, splits | ~4–5 h | mostly network-bound |
| Phase E implementation | low compute | writing and testing code |
| Phase F experiments | 10–14 h | CPU-bound, parallel |
| Phase G figures and tables | ~1 h | cheap |
| Phases H–L — manuscripts, reviews, dashboard, packaging | low compute | writing |

**Compute total: roughly 15–20 h of wall-clock, call it one to one and a half days** if run
continuously.

## Two constraints that affect the plan

**1. The container is ephemeral.** It is reclaimed after a period of inactivity, so a 10–14 h
run cannot be assumed to survive uninterrupted. Every experiment cell therefore writes its
result to disk as it completes and the runner skips completed cells on restart, so a reclaimed
container costs only the cell in flight. This is a requirement of the runner, not an
optimisation.

**2. The genomic language model baseline cannot be run here.** Embedding ~17,000 bacterial
genomes of roughly 5 Mbp each with DNABERT-2 or Nucleotide Transformer on 4 CPU cores with no
GPU is a multi-week job. The pre-registration already permits this outcome: it will be
reported as **not attempted, with the reason**, in the baseline table — not quietly omitted,
and not replaced by a weaker stand-in presented as equivalent.

## Levers if the budget needs cutting

Each is proportional and can be applied without changing the design:

- 8 pairs instead of 12 → about one third off Phase F
- 3 seed repeats instead of 5 → about 40 % off
- Dropping RandomForest, keeping LogReg and LightGBM → about 40 % off, since RandomForest is
  the slowest of the three

Hyperparameters are fixed a priori and documented rather than searched, which keeps the grid
from multiplying by a tuning budget. The pre-registered requirement is that the budget be
*identical across conventions*, and a fixed setting satisfies that.

---

## Correction, written after the grid had actually run

Everything above this line was a projection made before the corrected cohorts existed. It is
left in place rather than edited, because a budget that is quietly rewritten to match what
happened is not a record of anything. The measured figures are these.

### Per-cell cost was wrong by roughly 8x, and in the direction that matters

The original estimate of **2.2 s per cell** was measured on cohorts of about 1,500 genomes,
which were the only cohorts that existed at the time. They were that small because of a defect
in breakpoint resolution (see `REVIEW/protocol_deviations.md`, D-003) that silently excluded
*E. coli*, *K. pneumoniae* and *S. enterica* entirely. Fixing it brought in cohorts of 5,000 to
9,600 genomes.

| Quantity | Pre-fix projection | Measured after the fix |
| --- | --- | --- |
| Cohort size, typical | ~1,500 genomes | 1,471 to 9,588 genomes |
| Per cell, one process | 2.2 s | **16.7 s** |
| Remaining grid, one process | ~3.7 h | **~27 h** |
| Per cell, four shards | not considered | **3.2 s effective** |
| Remaining grid, four shards | — | **~5.1 h** |

The lesson is not that the estimate was imprecise. It is that the estimate was measured on a
cohort that a bug had made unrepresentative, so it was an accurate measurement of the wrong
thing. A timing probe inherits every defect of the data it probes.

### The parallel speedup was 5.2x on four cores

Sharding the grid across four processes raised throughput from 3.6 to 18.9 cells per minute.
The speedup exceeds the core count because the single-process measurement was taken while the
largest cohorts were in flight, so the two numbers are not a clean controlled comparison; the
useful figure is the absolute one, 18.9 cells/min.

Parallelism was available the whole time and was not used, because the models were already
configured single-threaded and the driver had simply never been asked to run more than one
cell at once. Before cutting any experiment from the grid on cost grounds, the cheaper
question is whether the machine is actually being used.

### What this did not require

No experiment was dropped, no seed count reduced, no cohort subsampled and no model removed to
make the budget fit. Sharding is an execution device: the same cells are computed with the same
seeds and written to the same paths. Had the grid still not fit, the pre-registered order of
cuts was to reduce seeds on the supporting experiments before touching the primary one -- but
that order was never reached.
