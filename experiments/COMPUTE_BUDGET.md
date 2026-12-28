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
