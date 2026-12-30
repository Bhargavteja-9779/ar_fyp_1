# ResistNet: Decoding Antibiotic Resistance Directly from Bacterial DNA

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

**Authors:** Bhargav Teja P N, Lanka Sree Chathurya, K. Arun Reddy, Ragavan K
(corresponding, ragavan.k@vit.ac.in)
School of Computer Science and Engineering, Vellore Institute of Technology,
Vellore, Tamil Nadu 632014, India

Supervised prediction of laboratory antimicrobial susceptibility testing (AST)
outcome from publicly archived bacterial genome assemblies. Applied machine
learning on public surveillance data and diagnostic informatics.

---

## What this project found

The project set out to predict resistance from genomes and ended up measuring
something more useful: **how much of a published accuracy figure is produced by
the data pipeline rather than by the genome.**

Holding the genome set fixed and varying one construction decision at a time
across 13,311 completed experimental cells:

- **How you split the data dominates everything else.** Replacing random
  splitting with study-aware splitting (holding out whole submitting
  laboratories) costs trained models 0.102–0.122 balanced accuracy
  (paired Wilcoxon *p* < 2×10⁻¹⁶, n = 93 cohorts). An untrained resistance-gene
  catalogue, which cannot carry population structure from training into test,
  scores **bit-identically** under both — which is how we know the effect is
  leakage and not a harder test set.
- **The apparent advantage of learning over that catalogue falls from 0.17 to
  0.05–0.07** once leakage is controlled.
- **It is not a weak-model artefact.** The highest-capacity model is the best
  under both protocols and still loses 0.1130 (n = 22 cohorts).
- **It is a feature-set property.** In the one ciprofloxacin cohort balanced
  enough to measure it, 13 quinolone-resistance-determining substitutions beat
  364 accessory-genome features 0.9667 to 0.6803 under study-aware splitting,
  and the leakage penalty collapses from 0.1683 to 0.0005.
- **And that is about causality, not count.** 10 capacity-matched sets of 13
  *random* accessory genes keep a penalty of 0.1492 in all 40 draw-models. They
  reach 0.6779 under a random split and 0.5287 — chance — under a study-aware
  one. What they appeared to know was the submitting laboratory.

**No model here is clinically usable, and the papers say so plainly.** Very
major error runs 0.24–0.46 on gene features against regulatory expectations in
the low single digits. The contribution is a measurement, not a predictor.

A second paper reports a data-quality defect found along the way: in a major
public archive, the field naming the testing method and the field naming the
measurement unit contradict each other for a large block of records, and the
contradiction **resolves in both directions** — neither field is authoritative.

## Deliverables

| What | Where |
| --- | --- |
| Paper 1 — *Predicting the laboratory, not the resistance* → *Frontiers in Microbiology* | `manuscripts/paper1_frontiers_microbiology/` |
| Paper 2 — *A disc is six millimetres across* → *Frontiers in Bioinformatics* | `manuscripts/paper2_frontiers_bioinformatics/` |
| Submission packages (DOCX, figures, cover letters) | `submission/` |
| Interactive dashboard (offline-capable, single file) | `dashboard/index.html` |
| Reviewer-risk report and readiness verdict | `REVIEW/risk_report.md` |
| Pre-registration and all 17 protocol deviations | `REVIEW/` |

Open `dashboard/index.html` in any browser. It needs no server and no network.

## Integrity

Every number in both manuscripts is machine-traced to a generated file under
`results/`. Nothing is simulated, placeholder or illustrative.

```bash
python3 scripts/verify_manuscript_numbers.py   # 336 and 154 claims, 0 untraced
python3 scripts/check_citations.py             # every reference cited and resolved
python3 -m pytest tests/ -q                    # 104 tests
```

Where something could not be verified it is marked **UNVERIFIED** with what was
tried — see `REVIEW/risk_report.md` §3. Negative results are kept, including a
Kolmogorov–Smirnov test that was tried and discarded as useless at this sample
size, and four pre-registered baselines not attempted for want of compute.

Two items in the submission are **not** derived from evidence and are marked in
the manuscript source for the authors to confirm: the CRediT contribution split
and the declaration of no funding.

## Repository map

| Path | Contents |
| --- | --- |
| `manuscripts/` | Both papers. Edit `manuscript.src.md`; `manuscript.md` is generated |
| `submission/` | Assembled packages, one folder per journal, plus shared supplementary |
| `dashboard/` | Single-file interactive dashboard |
| `scripts/` | Every experiment, figure, check and build step |
| `src/` | Cohort construction, split regimes, metrics, model runner |
| `results/` | Machine-readable outputs. Every manuscript number traces here |
| `data/interim/` | Derived records, features and QRDR residue calls |
| `REVIEW/` | Pre-registration, deviations, adversarial review rounds, risk report, handoffs |
| `tests/` | 104 tests, including guards on claims the papers make |

## Reproducing

```bash
pip install -r requirements.txt
```

```bash
python3 scripts/run_experiments.py
```

```bash
python3 scripts/make_figures.py && python3 scripts/build_dashboard.py
```

```bash
python3 scripts/package_submission.py
```

Experiment scripts cache per cell and are resumable; caches are gitignored and
regenerate. Data comes from the BV-BRC public archive — accession lists
sufficient to rebuild every cohort ship with the submission.
