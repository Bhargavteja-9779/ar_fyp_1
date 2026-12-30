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

---

## D-007 — Primary cross-convention metric changed from bACC to VME/ME

**Pre-registered:** balanced accuracy as the primary metric, with macro-F1, VME and ME alongside.

**Changed to:** for comparisons **between label conventions**, VME and ME are primary and balanced
accuracy is reported only within a matched label space. bACC remains primary for comparisons that
hold the convention fixed (model families, split regimes).

**Why — bACC is not comparable across label spaces.** Balanced accuracy averages recall over the
classes **present**, so its chance level is 1/k. For several species-antibiotic pairs EUCAST's S
and R breakpoints are adjacent and **no Intermediate range exists**, giving k = 2 where CLSI gives
k = 3. This holds in **24 of 24** complete E2 cells: `deposited`, `record_own_standard` and
`uniform_clsi` all have k = 3, `uniform_eucast` has k = 2.

Compared directly, `uniform_eucast` appeared **0.13–0.22 bACC better than every other convention
under all four split regimes** — a large, perfectly consistent effect that would have been an
attractive headline. It is 1/2 against 1/3 and nothing else.

**The corrected comparison reverses the conclusion.** On VME and ME, which are defined on S and R
only and so survive the change in k:

| Regime | VME deposited | VME uniform_clsi | VME uniform_eucast | ME deposited | ME uniform_clsi | ME uniform_eucast |
| --- | --- | --- | --- | --- | --- | --- |
| random | 0.388 | 0.386 | 0.394 | 0.015 | 0.014 | **0.145** |
| lineage | 0.434 | 0.417 | 0.442 | 0.043 | 0.050 | **0.158** |
| temporal | 0.566 | 0.570 | 0.439 | 0.008 | 0.008 | **0.367** |
| study | 0.926 | 0.861 | 0.850 | 0.002 | 0.364 | **0.575** |

Very major error — the clinically dangerous direction — is **essentially unchanged** across
conventions, and `uniform_eucast` is marginally **worse** than CLSI under random and lineage. Its
apparent advantage is bought with a roughly **ten-fold increase in major error**: collapsing to two
classes pushes the model to call more isolates resistant, which flatters balanced accuracy while
producing far more false-resistant calls.

**Effect.** `build_table` now emits `n_classes` and `label_distribution` for every row, and the
aggregator refuses to let a cross-convention bACC comparison stand: it counts cells whose
conventions differ in k, prints an explicit warning naming the mismatch, and falls back to VME/ME.
Without this the incomparable comparison could reappear at any later re-run.

**This belongs in the manuscript as a result, not only as a caveat.** Whether an Intermediate
category exists at all for a given organism-drug pair differs between standards, so comparing
model performance across standards on any class-averaged metric silently conflates "better labels"
with "fewer classes". That is directly on the project's thesis.

---

## D-008 — Pair count raised from 12 to 23, and species from 4 to 8

**Pre-registered:** the grid was to cover the species-antibiotic pairs meeting a minimum
cohort size of 150 genomes with at least 20 in the minority class, selected **by cohort size
only and never by score**.

**Changed to:** nothing in the rule. The rule was always 23 pairs; the runs were capped at 12.

**Why this is recorded as a deviation anyway.** The cap was not a decision. `--pairs 12` was
typed during debugging, when the breakpoint taxonomy defect (D-003) meant only 6 pairs
qualified and 12 was a generous ceiling. After that defect was fixed the ceiling was never
revisited, so the grid silently ran a subset of the pre-registered cohort while appearing to
run all of it. That is exactly the kind of undocumented narrowing the pre-registration exists
to prevent, and it is recorded for that reason rather than quietly corrected.

**Effect.** 12 pairs across 4 species becomes **23 pairs across all 8 species**, adding
*S. aureus*, *P. aeruginosa*, *N. gonorrhoeae* and *A. baumannii*. Selection remains by cohort
size alone; no score was consulted, and the previous 12 are the first 12 of the 23 under the
same ordering, so every completed cell remains valid and is reused rather than recomputed.

**No result from the 12-pair runs is reported as if it covered the full cohort.** Figures and
the dashboard state their own paired-cell counts, which move with the data.

---

## D-009 — Disk-diffusion records excluded regardless of their stated unit

**Pre-registered:** records were admitted to MIC-based analyses on the basis of
`measurement_unit == "mg/L"`.

**Changed to:** the testing METHOD is checked first, and records from methods that cannot
produce an MIC are rejected whatever the unit field says.

**Why — this was silently inverting labels, and it is the most serious defect found so far.**

The unit field in this archive cannot be trusted. **28,728 records carry
`laboratory_typing_method = "Disk diffusion"` together with `measurement_unit = "mg/L"`, while
holding a zone diameter in millimetres.** A further 232 carry the method string
`measurement_unit_mm`, which states the real unit outright, and also claim mg/L.

The evidence is unambiguous. For ciprofloxacin, values from disk-diffusion records that claim
mg/L have **median 31 and maximum 45**; values from genuine MIC methods for the same
antibiotic have **median 2**. Ciprofloxacin CLSI 2026 breakpoints are S ≤ 0.25, R ≥ 1 mg/L.

Read as an MIC, a value of 31 is extreme resistance. Read correctly, a 31 mm zone is plainly
**susceptible**. These are not merely noisy records: admitting them assigns the **opposite**
label to the isolates they describe, and the affected records concentrate in the largest pairs
in the study — *E. coli* ceftazidime (2,901), cefotaxime (2,900), piperacillin-tazobactam
(2,797), ampicillin (2,797), *S. pneumoniae* penicillin (2,772), *E. coli* ciprofloxacin
(2,733).

**How it was found.** Not by a test, and not by inspecting the pipeline. The student asked
whether any data was being left out for want of compute. Auditing that question surfaced
81,348 disk-diffusion records classed as unusable, and checking whether they *could* be used
revealed that a third of them were already in the analysis under a false unit.

**Effect.** `NON_MIC_METHODS` now rejects disk diffusion before the unit is consulted.
Gradient diffusion (Etest) is deliberately not on that list: it is a diffusion method that
reads a genuine MIC in mg/L. Cohorts shrink accordingly — *E. coli* ceftazidime 9,588 → 6,411
under uniform CLSI, ciprofloxacin 9,588 → 6,855 — and **23 pairs across 8 species still
qualify**, so the design is unchanged.

**All 4,818 cells computed before the fix were deleted, not reused.** No figure, table or
dashboard number from the contaminated run is retained anywhere. A regression test now asserts
that a zone diameter claiming mg/L is rejected and that genuine MIC methods still pass.

**This is reportable in its own right.** A pipeline that trusts the unit field of a public AMR
archive will silently invert labels on tens of thousands of records, and nothing in the data
announces it. That belongs in the paper's own argument about construction choices.

---

## D-010 — The catalogue baseline's gene set is restricted to acquired determinants

**Pre-registered:** baseline 2 is "catalogue-based (the clinical incumbent) — executed, not
cited", with no statement of how the catalogue would be constructed.

**Changed to:** the gene set for each antibiotic admits **only acquired resistance genes**,
taken from NCBI's AMRFinderPlus Reference Gene Catalog (`type = AMR`, `subtype = AMR`), with
two further interpretive rules recorded below.

**Why.** The pre-registration did not anticipate that constructing the catalogue is itself a
decision with the same character as the construction choices this study exists to measure. A
first implementation attributed every gene the archive associates with a drug and **called 99%
of genomes ciprofloxacin-resistant**, because the archive's calls include point-mutation
targets (gyrA, gyrB, parC, 16S, 23S) and intrinsic efflux components and regulators (acrA,
acrR, marR, soxS, emrAB, tolC). Those are associated with resistance because a *mutation* in
them, or their overexpression, confers it — not because they are present. Every wild-type
isolate carries them. A baseline built that way is not the clinical incumbent; it is a straw
man, and Rule 8 of the protocol forbids weakening a baseline.

Within-genome prevalence does not separate acquired from intrinsic in this dataset: gyrA is
called in only 60% of our *E. coli*, because annotation coverage is incomplete rather than
because 40% of *E. coli* lack a DNA gyrase. A prevalence threshold would therefore cut on
annotation coverage, not on biology.

**Two interpretive rules, recorded because each changes results and neither was
pre-registered:**

1. **Generic beta-lactam attributions do not count for carbapenems.** Carbapenemase activity
   is specifically annotated in the catalogue (subclass `CARBAPENEM`, 1,772 entries), so a gene
   annotated only as generic `BETA-LACTAM` is a beta-lactamase the curators did *not* judge to
   be a carbapenemase. blaTEM hydrolyses ampicillin and not meropenem. Without this rule almost
   every *Enterobacterales* isolate would be called meropenem-resistant.
2. **A carriage guard on ambiguous name matches.** The archive writes the same determinant two
   ways — `blaCTX-M` and also `CTX-M-15` and `CTX-M family` — so matching the literal string
   alone made the dominant ESBL invisible to the beta-lactam baseline. Reconciling the two
   conventions requires dropping a leading `bla`, and that introduces collisions: the catalogue
   contains a genuine carbapenemase named `blaCRP`, which the archive's intrinsic cAMP receptor
   protein regulator `CRP` then matches. Names cannot separate them. A carriage ceiling of 20%
   of annotated genomes is therefore applied **to prefix-stripped matches only**. The separation
   is wide and uses no labels: acquired determinants sit at 0.0–6.3% of annotated genomes,
   intrinsic regulators at 25–27%. It rejects exactly two symbols — `CRP` (25.4%) and `rho`
   (44.9%) — both intrinsic, and both are listed in `data/reference/catalogue_rule.json` so a
   reader can check them.

**Effect, and the direction of its bias.** Resulting rates are consistent with known
epidemiology: *S. aureus* penicillin 91% (blaZ carriage), *A. baumannii* meropenem 86%,
*K. pneumoniae* meropenem 28%, *E. coli* ampicillin 59%. *E. coli* ciprofloxacin is only
**10%**, which is correct rather than broken: fluoroquinolone resistance in *E. coli* is
predominantly conferred by gyrA and parC point mutations, which an acquired-gene catalogue
cannot detect at all.

That is a faithful property of the incumbent and not a handicap imposed here, but it means the
baseline **under-calls resistance**, inflating its very major error rate — and that is the
direction which flatters the trained models. The comparison is therefore **not conservative in
the baseline's favour**, and must not be presented as though it were.

**Also not pre-registered:** the catalogue cannot produce an Intermediate call, so in
three-class cells it is necessarily wrong about every Intermediate isolate. This too is a
property of the incumbent and is reported with it rather than corrected for.

---

## D-011 — Cells whose split regime is undefined were silently dropped; now recorded

**Found:** 28 Dec 2026, when the grid reported exit code 0 but a `--dry-run` re-enumeration
still listed 255 e2 and 102 e3 cells as "to run". Every shard had reported done, and no shard
log contained an error.

**Cause.** The driver chose folds and then dropped the cell if none could be made:

```python
folds = make_folds(cell.split_regime, gids, meta, cell.seed)
if not folds:
    continue          # nothing written, no reason recorded
```

A grouped split needs enough distinct groups to form folds and a temporal split needs enough
dated isolates. Where the archive's provenance metadata is too sparse, neither is defined. The
bare `continue` wrote nothing, so such a cell was **indistinguishable from a cell that had
never been attempted**: it reappeared as "to run" on every subsequent invocation, the grid
could never report itself complete, and the cell was absent from the results with no recorded
reason. That is precisely the silent exclusion this protocol forbids elsewhere.

**Which cells.** Counted over the completed grid, from the written records themselves
(`results/experiment_logs/`), **357 of 14,212 cells (2.51%)** are unrunnable — 170 study and
187 temporal. No random or lineage cell is affected. By arm:

| Arm | Split regime | Usable | Unrunnable | Lost |
| --- | --- | --- | --- | --- |
| free genome set | study | 1,836 | 34 | 1.8% |
| free genome set | temporal | 1,802 | 68 | 3.6% |
| fixed genome set | study | 1,547 | 136 | **8.1%** |
| fixed genome set | temporal | 1,564 | 119 | **7.1%** |

The two affected regimes are exactly the two that depend on provenance metadata, which is
incomplete in the archive: BioProject is present for 57.4% of genomes and collection year for
73.8%. The losses are therefore **not random** — they fall on the cohorts whose provenance is
sparsest, and they fall about four times harder on the fixed-genome-set arm, because
intersecting cohorts across label conventions shrinks each cohort and so removes the distinct
BioProjects and collection years that a grouped or temporal split needs.

**A correction to an earlier figure in this entry.** When the defect was first found, a
diagnostic that enumerated distinct *pair × convention × seed combinations* reported 50 of 110
study and 45 of 110 temporal combinations undefined, and those figures were briefly recorded
here as the loss. They are not: a combination is not a cell, and that basis excluded the arms
where the regimes are mostly defined. The cell-level rates above, read from the records, are
the correct ones and supersede them. The earlier figures overstated the loss roughly sixfold.

**Fix.** `write_unrunnable()` in `src/training/runner.py` now writes a record carrying
`"unrunnable": "no_folds_for_<regime>"`, no metrics, and the cohort size. The cell is counted,
is not retried forever, and carries a machine-readable reason. Aggregation must exclude records
with `unrunnable` set rather than treat them as results.

**Consequence for the analysis, which is not merely bookkeeping.** The split-regime comparison
is **unbalanced by construction**: study- and temporal-aware evaluation is available for only
about half the cells for which random and lineage-aware evaluation is available. Any statement
of the form "leakage-controlled splitting costs X balanced-accuracy points" must therefore be
computed on the **paired subset where both regimes are defined**, never by comparing marginal
means across regimes with different denominators. The missing-cell count is itself a reportable
result: on this archive, leakage-controlled evaluation is simply not always possible, and a
study that reports only the cells that worked would overstate how often it is.

### D-011a — Full accounting of the grid, and the denominator papers must quote

Completing the grid exposed a third category that neither "done" nor "unrunnable" describes.
The exact accounting, read from `results/experiment_logs/`:

| Category | Cells | Meaning |
| --- | --- | --- |
| Unrunnable | 357 | Split regime undefined for the cohort; no folds. Carries `unrunnable`. |
| Ran, no metrics | 544 | Folds existed, but **every** fold was skipped `empty_vocabulary`. |
| **Genuinely usable** | **13,311** | Produced pooled metrics. |
| Total records | 14,212 | |

**The 544 are not a defect.** A fold is skipped when the training genomes yield no features at
all, and 3,645 of 17,449 genomes in the archive carry zero AMR gene annotations. Where a cohort
is dominated by such genomes there is nothing for a gene-presence model to learn from. The
reason is already machine-readable in each record's `per_fold`, so nothing was hidden — but
these cells have an empty `pooled`, contribute to no average, and must not be counted as
results.

**Consequence.** The denominator for any statement about how many cells support a finding is
**13,311**, not 14,212 and not 13,855. An earlier working note in this session quoted 13,855
usable; that figure included the 544 and was wrong.

**Thin cells are disclosed, not filtered.** Test coverage was also measured per cell
(`test_coverage` in `results/paired_regime_analysis.json`). Under random, lineage and study
splitting mean coverage is 0.995 — essentially every isolate is tested exactly once. Under
temporal splitting it is **0.448**, because forward-chaining never tests the earliest block;
a temporal number therefore rests on a later and smaller set of isolates than a random,
lineage or study number for the same cohort, and the two are not interchangeable. Separately,
85 cells produce metrics from under 10% of their cohort. No coverage threshold has been added:
the pre-registration specifies none, and introducing one after seeing the results would be
selection on outcome. The counts are reported so a reader can judge them.

---

## D-012 — D-009's blanket "method beats unit" rule is too blunt; it also discards genuine MICs

**Found:** 28 Dec 2026, while quantifying the consequence of D-009 for Paper 2. The test was
meant to confirm that reading the disputed records as MICs inverts the label. It did not. On
the disputed records that carry a depositor phenotype, 3.62% of susceptible isolates were
called resistant — **lower** than the 7.79% seen in the genuine-MIC control scored against the
same breakpoints. A result in the wrong direction is a reason to look harder, not to drop the
test, and looking harder found that the premise was wrong.

**What is actually true.** The disputed block is **not one phenomenon**. Adjudicated per
species–antibiotic pair on the measured values (`scripts/method_field_adjudication.py`,
`results/method_field_adjudication.json`):

Of the 28,960 disputed records, 28,561 fall in pairs large enough to adjudicate (at least 100
disputed and 100 reference records); the other 399 are left unclassified. Shares are of 28,561:

| Verdict | Records | Share |
| --- | --- | --- |
| Zone diameters in mm — the **unit** field is wrong | 21,577 | 75.5% |
| Genuine MICs in mg/L — the **method** field is wrong | 6,502 | 22.8% |
| Ambiguous, consistent with a mixture | 482 | 1.7% |
| Not adjudicated — pair too small | 399 | — |

**Correction.** These shares were first recorded as 74.5% / 22.5% / 1.7%, computed against the
full 28,960-record block without saying so. They summed to 98.7% and so implied a partition
that excluded 399 records silently. Caught by `scripts/verify_manuscript_numbers.py`, which
could not trace "74.5" to any generated file.

The decisive discriminator is physical, not statistical: **a disc-diffusion zone is measured
from the edge of a 6 mm disc, so a zone diameter cannot be below 6.** Across the zone-verdict
pairs 0.0–0.1% of values fall below 6 and 100.0% are whole numbers; across the MIC-verdict
pairs 72.1–99.5% fall below 6 and only 3.4–60.2% are whole numbers. *S. pneumoniae* penicillin
is the clearest case: its disputed values have a median of 0.060 against 0.060 for that pair's
genuine MICs, and sit on the Etest scale (0.016, 0.023, 0.032, 0.047). Those are MICs. Their
method field says "Disk diffusion" and is simply wrong.

**A test that was rejected, and why.** The first version of the adjudicator used a two-sample
Kolmogorov–Smirnov p-value to decide whether disputed values matched genuine MICs. It
classified **nothing**: with thousands of records per pair the test rejects "same distribution"
for every pair, including one whose medians agree to three decimal places (p = 5×10⁻¹⁵⁸ at a
median ratio of 1.0). That is sample size, not effect size. The decision now rests on effect
sizes and the physical floor, which do not inflate with n. The KS statistic is still reported;
the p-value is retained in the output only so a reader can see the problem.

**Consequence for D-009, stated plainly.** D-009's remedy — trust the method field, drop every
non-MIC method — removes all 21,577 zone-diameter records, which is correct and necessary. But
it also removes **6,502 genuine MIC records**, which is a real loss of sound data. D-009 is
therefore **conservative rather than correct**: its errors are all in the direction of
discarding usable data, never of admitting an inverted label. For a clinical-prediction task
that is the right direction to err, which is why the rule stands.

**What has NOT been done, and why.** The adjudicated genuine-MIC records have **not** been
re-admitted to the cohorts, so no result in either manuscript uses them. Re-admitting them
would require re-running the full grid. The expected effect is small — the five affected pairs
already carry 3,235–17,018 genuine-MIC records each, so the additions are at most ~16% more
data for those pairs and none at all for the other 18 — but "expected to be small" is not a
measurement, and this is recorded as an open limitation rather than as a settled question. It
is carried into the Phase L risk report.

**Neither field in this archive is authoritative.** That is the finding, and it is stronger
than the one D-009 recorded. A pipeline cannot resolve the disagreement by preferring a field;
it has to look at the values.

## D-013 — Selective prediction (rule-out triage) added after the fact

**What changed.** A selective-prediction analysis was added that the
pre-registration does not contain: instead of requiring a model to call every
isolate, report Susceptible only when the estimated probability of resistance
is at or below a threshold and send every other isolate for full phenotypic
testing. Coverage and error are reported at accepted error rates.

**Why.** The pre-registered analysis establishes that no model here is usable,
because very major error runs 0.24-0.46 when every isolate must be called. That
is a true finding and it is retained unchanged. It is also not the question a
diagnostic laboratory asks, which is whether some part of the caseload can be
cleared early. The pre-registration did not anticipate the question; adding it
is a genuine extension, not a reinterpretation of a result that disappointed.

**Status: exploratory, and labelled as such in the manuscript.** It is not
presented as a confirmatory test and no pre-registered hypothesis is restated
in its terms.

**Guard against the obvious abuse.** Choosing the release threshold on the same
isolates used to report coverage would inflate coverage exactly as evaluating a
model on its training data does. Every reported operating point therefore
chooses the threshold on a calibration half and measures coverage and error on
a held-out half, averaged over 20 random halvings. The naive in-sample figure is
computed as well and stored beside each held-out figure, so the size of the
optimism is visible in the released results rather than hidden.

**Two error rates, not one.** The operational quantity is P(truly resistant |
reported susceptible), the error among released results. The regulatory
quantity is P(reported susceptible | truly resistant), the conventional very
major error. They are different numbers and both are reported; the thresholds
are selected against the first.

**Scope.** 15 qualifying species-antibiotic pairs, the four split regimes, three
trained models, five seeds, at admission `all_lab`, convention `uniform_clsi`,
Intermediate `exclude` -- the same configuration as the paper's admission axis.

---

## D-014 — A higher-capacity model added after the main results were complete

**What was added.** A fifth model arm (`lightgbm_large`: 800 trees, 63 leaves,
learning rate 0.05, minimum 5 samples per leaf) run at admission `all_lab`
across the four split regimes, 22 cohorts and five seeds.

**Why, and when.** The pre-registration fixed four model families. This arm was
added after the splitting result was in hand, in response to a standing
reviewer objection recorded in the risk report: that effects measured on weak
learners need not transfer to strong ones. It is therefore **post hoc and
exploratory**, and Section 3.10 says so.

**What it may not be used for.** It replaces no earlier result and no earlier
number was recomputed or reinterpreted in its light. It is an additional arm,
not a revision of the model set.

**The claim that was removed before publication.** The first version of this
analysis reported a slope of the leakage penalty against model skill of +0.39
and read it as "the penalty grows with capacity". That reading was wrong. The
slope was produced by the majority and catalogue baselines anchoring the bottom
of the range; across the four trained models the sign reverses, and those four
span 0.0064 of random-split balanced accuracy, which cannot support a trend in
either direction. No slope is reported. A test (`test_capacity_ladder_does_
not_claim_a_trend_it_cannot_support`) now fails if one reappears.

**What bounds the answer.** The experiment varies model capacity, not feature
richness. Cohorts carry a mean of 208 and at most 408 binary gene indicators,
so a larger model has little additional signal available. The feature-richness
objection is not answered, and Section 3.10 states this rather than letting the
capacity result stand in for it.

---

## D-015 — Bibliographies rebuilt after a benchmark against the target journals

**What prompted it.** Recently published articles in both target journals were
harvested from CrossRef and their reference counts measured
(`results/benchmark/journal_corpus.json`). The median is 51 references in
*Frontiers in Microbiology* (IQR 38-77, n = 69) and 48 in *Frontiers in
Bioinformatics* (IQR 36-64, n = 90). The two manuscripts carried 11 and 9: the
2.9th and 1.1st percentile of their venues.

**The worse finding.** Of the 11 references in the first manuscript, 4 were
cited in the text. Of the 9 in the second, **none** were. The lists claimed an
engagement with the literature that the text did not contain.

**What was done.** 40 candidate works were resolved title-to-DOI against
Europe PMC, 31 by exact-title match; 9 free-text hits returned the wrong paper
and were discarded rather than cited. Six further entries were resolved against
CrossRef. Each was then cited at a point in the text where the claim it
supports is one its title and abstract can carry. The manuscripts are now
authored as `manuscript.src.md` citing works by handle, and
`scripts/resolve_citations.py` generates the numbered text and the reference
list from those handles, so the list *is* the set of cited works and an uncited
reference is not expressible. `scripts/check_citations.py` verifies this in the
generated output and runs in the test suite.

**What was not done.** No claim about a cited work's findings is made beyond
what its title and abstract support; where a specific numerical result from a
cited paper is quoted, it was already quoted in an earlier draft from a read
source. An earlier CrossRef-based pass is retained in
`results/benchmark/reference_candidates.json` and is **not** used: roughly half
its top hits were peer-review reports, preprints or supplementary files rather
than the articles sought.


---

## D-016 — Mutation-aware features, added after the main results

**What was added.** QRDR substitution features for *gyrA* (residues 83, 87) and
*parC* (80, 84) on the three qualifying ciprofloxacin cohorts, and a
three-way feature-set comparison (`genes`, `qrdr`, `genes+qrdr`) across the
four split regimes, four models and five seeds — 720 cells.

**Why, and when.** The pre-registration fixed the feature set as AMR gene
presence/absence. This was added after Section 3.10 found that the capacity
result was bounded by the representation and named the question as open. It
is therefore **post hoc and exploratory**, and Section 3.11 says so.

**What it changed in the paper's claims.** Two things, and both were
weakenings of earlier statements rather than strengthenings.

1. Section 4.3 asserted that the poor absolute error rates were "partly a
   property of the feature set". That was a conjecture stated as an aside.
   It is now measured: very major error under study-aware splitting in
   *E. coli* ciprofloxacin falls from 0.0993 to
   0.0375. The section's conclusion is unchanged —
   0.0375 is still above a device expectation in the
   low single digits — but the paper no longer asserts the cause without
   evidence, and the abstract now qualifies the 0.24–0.46 range as applying
   to gene features.
2. The limitation "absolute error rates are therefore pessimistic" was
   unquantified. It is now quantified for one case, and the main grid's
   absolute figures are described as a floor set by the representation.

**What it confirmed.** The leakage penalty in that cohort falls from
0.1683 with gene features to 0.0005 with mechanism
features — the behaviour of the untrained catalogue control in Section 3.6.
This supports the paper's explanation of its own headline effect. It is
reported as support, not as proof: it is one cohort.

**How the residues are called, and the failure mode avoided.** Positions are
located by anchoring on the conserved motif `HPHGD` rather than by absolute
index, so an allele with an indel or a different start codon does not produce
a wrong residue silently. A sequence without exactly one anchor, or a genome
whose duplicate annotations disagree, is recorded uncallable. 5 sequences were
uncallable and 9 genomes disagreed, out of 6,337.

**A bug worth recording, because it is this project's own subject matter.**
The first version queried the archive by gene symbol. Most genomes in these
cohorts are RAST-annotated and carry no gene symbol, only a product string,
so the query returned nothing for them — and returned it as an empty result
set with no error, which is indistinguishable from "this archive has no
gyrA". It wrote 6,337 records of absence before the hit rate (211 of 2,460)
made it obvious. The fetcher now matches on the product with a wildcard,
reaching 6,329 of 6,337, and raises rather than proceeds if a first batch
returns nothing at all. Paper 2 is about exactly this failure mode and it
still caught this project out.

**What the feature set does not cover**, and therefore what the result does
not bound: *gyrB* and *parE*, efflux-mediated and plasmid-mediated quinolone
resistance.

**Cohorts that could not carry the comparison, stated before the result.**
*K. pneumoniae* ciprofloxacin is 98.6%
resistant and *S. enterica* ciprofloxacin 3.8%.
At that imbalance balanced accuracy sits near chance and very major error is
driven to zero by a model that calls everything resistant. Only *E. coli* is
reported as informative; the pooled figures across all three
(+0.1373 under study-aware splitting) are reported too,
with that caveat attached.


---

## D-017 — Capacity-matched control for the mutation-feature result

**Why it exists.** D-016 reported that 13
QRDR features carry no leakage penalty where
364 accessory-genome features carry
0.1683, and explained it by saying a
feature set of causal determinants cannot encode population structure.

Reviewing our own draft, that explanation had a competitor we had not ruled
out: **thirteen inputs cannot memorise what 364
inputs can.** The absence of a penalty might have been a property of the
count. Writing the causal explanation without testing it would have been
asserting a mechanism we had not measured, which is the specific thing this
project is about.

**What was run.** 10 feature sets of 13 accessory
genes drawn at random from the same cohort's vocabulary, through identical
folds, models and seeds — 400 cells. Capacity-matched to the QRDR
set, causally meaningless. Draw membership is fixed per draw and shared
across every regime, model and seed, so a draw is a feature set rather than
a per-fold resample.

**Result.** The random draws behave like the full gene set, not like the
mechanism features: penalty 0.1492 against
0.1683 for all
364 genes and
0.0005 for QRDR. Positive in
40 of 40
draw-models (*p* = 1.8e-12), range 0.0017 to
0.2400. Count does not explain the QRDR result.

They also reach 0.6779 under a random split and
0.5287 under a study-aware one, which is chance.
Arbitrary accessory genes look like a working classifier until whole
laboratories are held out.

**Honesty note on the match.** The draws ask for 13 genes and
realise 12.5 on average, because the rarity filter
applied to every feature set in this paper drops a drawn gene that falls
below it inside a training fold. The control therefore has slightly *less*
capacity than the QRDR set, not more. The manuscript states both numbers.

**Status.** Post hoc, like D-016, and prompted by our own review rather than
a reviewer's. It strengthens a claim that was already made; it did not
change the direction of any result. What it changed is that Section 3.11
now reports a tested mechanism instead of a plausible one.

**What it still cannot do.** It covers one cohort. It does not show that
QRDR features are the only feature set without a penalty, and it says
nothing about the other 21 cohorts in the main grid.

## D-018 — Extending the mutation-feature comparison to three more cohorts

**What changed.** D-016 ran the mutation-aware comparison in the three
ciprofloxacin cohorts the project already held, of which only *E. coli*
was balanced enough to interpret. Re-checking the archive showed three
further ciprofloxacin cohorts that pass the same admission rules and
thresholds: *Neisseria gonorrhoeae* (574 genomes,
22.3% resistant), *Staphylococcus aureus*
(694, 36.7%) and
*Pseudomonas aeruginosa* (171,
74.3%). They were fetched and run.

**Why.** Section 3.11 carried the caveat "one cohort, one organism" three
times. Where the data to remove a caveat exists, removing it is better
than repeating it.

**What it needed.** Per-species wild-type residues. *S. aureus* carries
glutamate where *E. coli* carries aspartate at the second gyrA codon, and
*P. aeruginosa* carries threonine where *E. coli* carries serine at the
first. The HPHGD anchor itself needed no change: it landed on each
organism's published QRDR positions without being told them — gyrA 91/95
and parC 87/91 in *N. gonorrhoeae*, 84/88 and 80/84 in *S. aureus*, 83/87
and 87/91 in *P. aeruginosa* — and recovered the canonical substitutions
for each (S91F, D95G/A, S87R, S84L, S80F/Y, T83I, S87L). That agreement
was not designed in and is the strongest evidence available that the
calling method is sound rather than tuned to one organism.

**What it found, including against us.** Mechanism features reduce the
leakage penalty in 3 of the
4 usable cohorts and remove it in
1. In *N. gonorrhoeae* they do not reduce
it at all: 0.3587 with gene presence/absence and
0.3802 with the mutations. The model-free dose-response
passes there as elsewhere, so this is not a calling failure. It is the
argument's premise failing, and it is reported as prominently as the
*E. coli* result (0.1683 to 0.0005).

**Status.** Post hoc, like D-016 and D-017, and prompted by our own review.
Unlike those two it **weakened** the claim it tested, and the manuscript
was changed to the weaker claim rather than the finding set aside. The
abstract, the Introduction, Sections 3.11, 4.1 and 4.2 and the Limitations
all now state that mechanism features escape the penalty only to the
extent that the mechanism is not clonally distributed in that organism.

**What it still cannot do.** Four cohorts, one drug class, and three of
the four hold fewer than 700 genomes. It says nothing about drug classes
where resistance is carried by acquired genes, where the accessory genome
*is* the mechanism and no separation of the two is available.

## D-019 — Running the capacity control in every cohort, and a cache bug it exposed

**What changed.** D-017's capacity-matched control ran in *E. coli* only. It now runs in
all 4 cohorts the mutation comparison covers, with the draw matched to each cohort's
own realised QRDR feature count (13,
9, 6 and
5) rather than to *E. coli*'s thirteen everywhere.

**A bug found on the way, reported because it was ours.** The control cached its cells
keyed by draw, model and split regime. The organism appeared neither in the key nor in the
cell, so the aggregator read the whole cache directory and averaged across cohorts. With one
cohort this was harmless, which is why it survived earlier review; the second cohort made
every number wrong. It announced itself arithmetically: *P. aeruginosa* reported a mean of
8.9 features for a draw of 5. Each cohort now has its own cache directory and each cell
records its cohort, so a cell that cannot prove its origin is recomputed rather than trusted.
The 2,000 contaminated cells were discarded, not reused. **No published number was affected**:
*E. coli* ran first, when no other cells existed, and reproduces to the digit
(0.1492, positive in 40/40).
Every other cache in the project already keys by species; this was the one script written
for a single cohort.

**What the corrected control found, which is against us.** It supports the dissociation in
*E. coli* alone.

| Cohort | Genes | QRDR | Matched random | Reading |
| --- | --- | --- | --- | --- |
| *E. coli* | 0.1683 | 0.0005 | 0.1492 | mutations beat the matched draws outright |
| *S. aureus* | 0.4017 | 0.1203 | 0.1090 | mutations behave like any set of that size |
| *N. gonorrhoeae* | 0.3587 | 0.3802 | 0.3551 | every feature set carries the same penalty |
| *P. aeruginosa* | 0.0902 | 0.0693 | 0.0006 | control degenerate |

In *S. aureus* the mutations land on the control, so the fall from the full gene set is
explained by having few features and not by what they mean. In *N. gonorrhoeae* nine
arbitrary genes reach
0.8675 balanced accuracy
under a random split and the penalty varies by
0.0029
across draws, so very nearly any nine genes identify the clone.

**A verdict the script could not previously give.** *P. aeruginosa*'s draws score
0.5002 under random
splitting and 0.4995 under
study-aware splitting: chance under both. A feature set with no accuracy cannot lose any, so
reading its near-zero penalty as evidence that capacity explains the QRDR result inverts it.
The script now detects draws at chance and returns `control_degenerate_draws_at_chance`
instead of `capacity_explains_it`.

**Status.** Post hoc and prompted by our own review. Like D-018 it weakened the claim, and
further: the abstract, Introduction, Sections 3.11 and 4.2, the Limitations, the cover letter
and the dashboard now state the dissociation as demonstrated in *E. coli* and **not
established in general**. Figure 7 carries the control as a tick on each row, so a reader
sees directly that the *S. aureus* arrow lands on it.

**What it still cannot do.** It does not show the dissociation is absent elsewhere, only
that these cohorts do not demonstrate it. *P. aeruginosa* remains untested rather than
negative, and a larger cohort there would settle it.
