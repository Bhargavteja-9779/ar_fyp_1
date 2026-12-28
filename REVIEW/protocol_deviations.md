# Protocol Deviations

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

Every departure from `experiments/PREREGISTRATION.md` after it was locked, with its reason.
Recorded as it happened, before any result was interpreted.

---

## D-001 — E2's intermediate rule changed from `exclude` to `three_class`

**Pre-registered:** E2 (label decomposition) was to run with Intermediate excluded, matching the
most common convention in the field.

**Changed to:** `three_class`, retaining Intermediate.

**Why.** Excluding Intermediate before intersecting the conventions makes the label effect
**unmeasurable by construction**. A genome whose MIC sits near a breakpoint is exactly where two
conventions disagree; under `exclude` it becomes `I` under one convention, is dropped from that
cohort, and therefore falls out of the intersection. The fixed genome set can then only ever
contain genomes on which every convention already agrees.

**This was not a hypothesis — it was observed.** On *S. pneumoniae* / trimethoprim-sulfamethoxazole
the four conventions produced cohorts of 1,610 / 7,109 / 8,097 / 1,946 genomes, which intersected
to 1,336 genomes with **0.00 % label disagreement** across all four, and consequently identical
balanced accuracy to four decimal places under every model and split regime. Re-running the same
pairs under `three_class` exposed real disagreement, concentrated in CLSI-versus-EUCAST:
*S. pneumoniae*/tetracycline 1.56 %, *N. gonorrhoeae*/penicillin 1.30 %,
*S. pneumoniae*/trimethoprim-sulfamethoxazole about 9 %.

**Effect on the design.** None adverse. The effect of the intermediate rule itself is E4's
question, so it is still measured, just in the experiment built for it. 147 cells computed under
the flawed construction were deleted rather than reused.

**Worth reporting in the manuscript in its own right.** "Exclude Intermediate, then compare
labelling conventions on the shared genomes" is a natural analysis for someone to attempt, and it
silently returns a null. That is a methodological trap worth naming.

---

## D-002 — Pair selection requires three label conventions, not four

**Pre-registered:** every selected species-antibiotic pair was to support all four label
conventions.

**Changed to:** selection requires the three year-independent conventions (`deposited`,
`uniform_clsi`, `uniform_eucast`). `record_own_standard` is still run as an additional arm
wherever it is defined, and pairs where it is unavailable are reported as such.

**Why.** `record_own_standard` requires a record to name **both** a standard body and a year, and
only about 53 % of dual-labelled records carry a year. Requiring it at selection time reduced the
cohort to pairs from two species only.

**Effect.** Reported honestly: `record_own_standard` is defined on fewer pairs, so its arm has a
smaller n, which is stated wherever it appears rather than hidden by pooling.

---

## D-003 — Breakpoints resolve through a taxonomic chain, not species alone

**Pre-registered:** implied a species-level breakpoint lookup.

**Changed to:** each species resolves through an explicit most-specific-first chain
(species → genus → family → order), with `taxonomic_depth` recorded per row and the most specific
match always preferred.

**Why — this was a genuine defect, and a silent one.** CLSI and EUCAST publish many breakpoints
above species rank: Enterobacterales carries the Enterobacteriaceae breakpoints, *Acinetobacter*
the *A. baumannii* ones. A species-only lookup found **zero** usable breakpoints for *E. coli*,
*K. pneumoniae* and *S. enterica*, so every uniform-reclassification cohort for those species was
empty and all three dropped out of pair selection without any error being raised. *S. enterica*
has no species-level MIC breakpoint rows at all and depends entirely on its ancestors.

**Effect.** Breakpoint rows rose from 1,592 to 3,983, usable entries from 732 to 2,095, and pair
selection from 6 pairs across 2 species to **12 pairs across 4 species** — a substantial gain in
generality. Each chain was read from the source package's own taxonomy fields and checked to carry
MIC rows, not assumed.

---

## D-004 — Clinical site defaults to Non-meningitis

**Pre-registered:** did not specify a clinical site.

**Changed to:** `site_preference = "Non-meningitis"`, with meningitis run as a sensitivity arm.

**Why.** Several breakpoints exist **only** as site-qualified rows with no siteless fallback.
EUCAST 2026 meropenem for Enterobacterales is published as Meningitis (S ≤ 2, R ≥ 2) and
Non-meningitis (S ≤ 2, R ≥ 8) and nothing else. The lookup deliberately refuses to choose
arbitrarily between site-specific rows that disagree, so without a stated preference those pairs
resolved to nothing and returned empty cohorts.

Non-meningitis is chosen because these are predominantly bloodstream and general clinical
isolates, it is the broader indication, and it is the specification the nearest prior work used,
which keeps the cohorts comparable.

**This is an interpretive choice, not a fact in the data**, and it is one of the provenance
decisions this project exists to measure. It is therefore stated in the manuscript's methods, not
buried in code.

---

## D-005 — Majority baseline runs once, not across five seeds

**Pre-registered:** five seeds for every method.

**Changed to:** one seed for deterministic methods.

**Why.** The majority-class baseline has no stochastic component, so five seeds produced five
byte-identical results. Removing the redundancy cut 336 cells from E2 alone and changes no number.

---

## D-006 — `logreg_elasticnet` max_iter raised from 300 to 3000

**Why.** The saga solver emitted `ConvergenceWarning` on real cohorts at 300 iterations. An
unconverged model is an undertrained one, and the protocol forbids weakening a baseline. Raised to
3000 with `tol=1e-3`; warnings are gone. Cells computed under the old setting were deleted rather
than reused, since a cached result from different hyperparameters is not valid.
