# Phase F handoff — experiment execution and the competitive gate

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

**Model:** Sonnet 5.6 for execution; Opus 5 for the F-gate verdict below.
**Status:** grid complete. Gate verdict: **PASS with a stated scope limit.**

## What was run

14,212 cells over 15 organism–antibiotic pairs, four labelling conventions, five
admission rules, four Intermediate rules, four splitting protocols and five models.
Accounting (D-011a): 357 unrunnable, 544 that ran without producing metrics, **13,311
usable**. Three experiments each report zero cells remaining.

The grid was deleted and re-run from scratch after D-009 rather than patched, because a
partially-corrected grid mixes two label definitions and nothing downstream could be
trusted to say which cells came from which.

## The competitive gate

The pre-registration requires that results be at the level of recently accepted work on
the same problem, or that the gap be explained by a documented protocol difference.

**Our headline accuracies are lower than published ones, and that is the finding rather
than a shortfall.** The 2026 *E. coli* study in the target journal reports AUC
0.6691–0.9879 under a random 60:40 split. Our trained models reach 0.790 balanced
accuracy under random splitting and 0.67–0.69 under study-aware splitting. The
comparison is not clean — AUC and balanced accuracy are different quantities, and that
study states neither its breakpoint standard, its version, nor its handling of
Intermediate isolates — but the direction is consistent with our own measurement that
random splitting buys 0.10–0.12 balanced accuracy.

The gate passes on this reasoning: a paper whose claim is *that protocol choices inflate
reported accuracy* cannot be required to match inflated numbers. Matching them would
require adopting the protocol the paper argues against. What the gate does require is
that we report the inflated number too, which Section 3.6 does — both the random-split
figure and the leakage-controlled one, from the same models on the same cohorts.

**Scope limit, stated rather than hidden.** This is not a state-of-the-art accuracy
claim and no such claim appears in either manuscript. Four of eight pre-registered
baselines were not attempted, including the pretrained genomic language model. The
contribution is the decomposition and the control, not a leaderboard position.

## The control that carries the paper

The untrained catalogue is bit-identical under random, lineage and study splitting, and
the trained models lose 0.10–0.12 over the same cohorts. An untrained rule cannot leak,
so the invariance is what separates "leakage" from "these splits drew harder cohorts" —
and it cost nothing but the decision to include an incumbent as a baseline.

It also behaves correctly where it should fail: *E. coli* ciprofloxacin resistance is
predominantly a gyrA/parC point-mutation mechanism, invisible to an acquired-gene
catalogue, and the catalogue calls only 10% of those isolates resistant. That is the
incumbent's real limitation, not a handicap imposed on it.

## Carried forward

- **D-012**: 6,502 adjudicated genuine MIC records are excluded by the conservative gate
  and have not been re-admitted. Re-admitting them needs a full grid re-run. Expected
  effect small — the five affected pairs already hold 3,235–17,018 genuine-MIC records —
  but expected is not measured. Open limitation, into the Phase L risk report.
- **Temporal coverage**: forward-chaining tests 44.8% of a cohort against 99.5% for the
  other regimes. Temporal figures are not interchangeable with the others.
- **Baseline 5** (pretrained genomic language model) not attempted.
