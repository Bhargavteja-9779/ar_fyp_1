# Phase D handoff — Contribution and pre-registration

**Model:** Opus 5, high reasoning. **Status:** complete.

## What the contribution is, after Phase B closed nine directions

Phase B's stress test (`REVIEW/novelty_stress_test.md`) eliminated every direction that
consisted of building a better predictor. The surviving contribution is **not a model**. It is a
decomposition: *how much of a reported genome-based AST accuracy figure is attributable to
construction choices rather than to genotype?*

Four construction axes are varied against a fixed genome set:

| Axis | Levels | Experiment |
| --- | --- | --- |
| Labelling convention | deposited, record_own_standard, uniform_clsi, uniform_eucast | E2 |
| Cohort admission | all_lab, has_mic, names_standard, single_standard, qc_pass | E3 |
| Intermediate rule | exclude, merge_to_r, merge_to_s, three_class | E4 |
| Splitting protocol | random, lineage, study, temporal | all |

The design's load-bearing element is the **fixed-genome invariant**: when conventions are
compared, only genomes labelled under *every* compared convention take part, so a difference is
a labelling effect by construction and not a membership effect. E3 is the deliberate converse —
labelling held fixed, admission varied — and the pairing of the two is the decomposition.

## Pre-registered before any model was fitted

`experiments/PREREGISTRATION.md` fixes the hypotheses, the grid, the metrics, the five seeds
(20118–20122) and the falsification conditions. Two constraints in it are worth restating
because they are the ones that could be quietly broken later:

1. **Cohort selection is by size alone** — a minimum genome count and a minimum minority-class
   count — and never by any performance figure. The selection code has no access to
   performance.
2. **Seeds are part of the cell identity.** A cell is addressed by a hash of its own
   parameters, so a seed changed after seeing results produces a *different* file and leaves
   the original on disk. Post-hoc seed selection is made visible by the addressing scheme
   rather than merely forbidden by the protocol.

## Falsification conditions, stated in advance

The study fails, and would be reported as failing, if: construction axes move the headline
metric by less than the seed-to-seed variation; or the axis ordering is unstable across
species–antibiotic pairs; or the fixed-genome invariant cannot be satisfied for enough pairs to
generalise.

## What Phase D got wrong and Phase F had to correct

Recorded here rather than in the deviation log alone, because it bears on how much the
pre-registration should be trusted as a predictor of feasibility:

- **The compute projection was wrong by roughly 8×.** It was measured on cohorts that a
  breakpoint-resolution defect had left artificially small, so it was an accurate measurement
  of the wrong thing. `experiments/COMPUTE_BUDGET.md` carries the original projection intact
  with the correction appended beneath it.
- **The primary cross-convention metric was wrong.** The pre-registration named balanced
  accuracy. It is not comparable across label spaces of different size, and the conventions
  being compared do **not** share a label space. Changed to a very-major/major error
  decomposition (D-007), which *reverses* the apparent ranking.
- **Pair selection required all four conventions**, which excluded *E. coli* and
  *K. pneumoniae* outright; relaxed to the three year-independent conventions (D-002).

## Open at hand-off to Phase E

- **Four of the eight pre-registered baselines are not attempted**, and only two of the four
  have a pre-registered escape clause. The full status, and the correction of an earlier
  mistaken note in this file that described baseline 7 as a GLM when it is the pretrained
  genomic language model, are in `REVIEW/baselines_status.md`.
- Point-mutation features (gyrA/parC/rpoB) are **not** in the registered grid. They are the
  strongest available answer to "your features are too weak" and remain an optional extension,
  not a registered contribution.
