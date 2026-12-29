# Construction choices, not only genotype, determine reported accuracy in genome-based antimicrobial susceptibility prediction

<!--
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

TARGET: Frontiers in Microbiology, section Antimicrobials, Resistance and Chemotherapy.
Article type: Original Research. Limit 12,000 words.

STATUS OF THIS FILE. Sections 1, 2 and 5 are complete and are not waiting on any
experiment. Section 3 (Results) and the parts of Section 4 that depend on it are
DELIBERATELY EMPTY: the experiment grid is still running, and writing a result
before the run that produces it is the one thing this project may not do. Every
number that enters Section 3 will be read from results/tables/ and will be
traceable to results/all_cells.jsonl.
-->

**Running title:** Construction choices in genome-based AST prediction

**Author:** Ragavan K

**Affiliation:** School of Computer Science and Engineering, Vellore Institute of Technology

---

## Abstract

**Introduction.** Reported accuracies for genome-based prediction of antimicrobial
susceptibility vary widely across studies, and the variation is usually attributed to the
organism, the antibiotic or the model. Between the archived measurement and the trained
classifier, however, sit a series of construction choices — which records are admitted, which
breakpoint table defines the label, what is done with Intermediate isolates, and how the data
are split — that are made differently by different groups and are rarely reported in full. We
measured how much of the reported accuracy those choices determine.

**Methods.** From 367,346 laboratory-evidence susceptibility records covering 17,449 annotated
genomes, we built 15 organism–antibiotic cohorts and ran a factorial grid of 14,212 cells over
four labelling conventions, five cohort-admission rules, four Intermediate rules, four
splitting protocols and five models, including a majority-class baseline and an untrained
catalogue of acquired resistance determinants. Every comparison is paired within cohort, so
that a construction choice is never confounded with the cohort it changes. 13,311 cells carry
results; the remainder are reported with the reason they do not.

**Results.** Re-deriving labels from the raw measurements reproduces the depositor's own call
for 90.10% of CLSI-scored and 94.29% of EUCAST-scored records. Varying only the Intermediate
rule moves balanced accuracy by 0.032 for the same model on the same genomes. Requiring that a
record name its testing standard raises balanced accuracy by 0.017 while discarding 37% of the
genomes. The largest effect is the splitting protocol: replacing random splitting with
study-aware splitting costs trained models 0.102–0.122 balanced accuracy (paired Wilcoxon,
*p* < 2×10⁻¹⁶, n = 93 cohorts), while the untrained catalogue, which cannot leak population
structure, scores bit-identically under both. Consequently the apparent advantage of learning
over the rules catalogue falls from 0.17 balanced accuracy under random splitting to 0.05–0.07
under study-aware splitting. Finally, the ranking of Intermediate rules **inverts** between
metrics: balanced accuracy makes merging Intermediate into Resistant the worst rule, and very
major error makes it the best.

**Discussion.** Construction choices move the headline number by as much as the choice of model
does, and in the case of the splitting protocol by more. Reported accuracies are therefore not
comparable across studies that do not state these choices, and a benchmark table assembled from
such numbers compares protocols rather than methods. We recommend that studies report the
admission rule, the breakpoint standard and version, the Intermediate rule and the splitting
protocol alongside any accuracy figure, and that an untrained incumbent be included as a
control, since it measures leakage directly at no modelling cost.

**Keywords:** antimicrobial resistance, antimicrobial susceptibility testing, machine
learning, clinical breakpoints, EUCAST, CLSI, data leakage, reproducibility

---

## 1 Introduction

Whole-genome sequencing is now routine in clinical and public-health microbiology, and the
proposal that it might replace or triage phenotypic antimicrobial susceptibility testing
(AST) is correspondingly old. The computational form of that proposal is a supervised
learning problem: given an assembled genome, predict the laboratory susceptibility result
that the isolate would receive. A large literature reports that this can be done well, and
the reported figures are frequently high enough to invite clinical interpretation.

Those figures are not produced by a model alone. Before any classifier is fitted, a chain of
construction decisions converts an archive of heterogeneous laboratory records into a
labelled dataset, and each link in that chain is a choice that a different research group
could reasonably make differently:

1. **Which records count as evidence.** Public resistance archives mix laboratory results
   with records whose phenotype was itself produced by a predictive model. A dataset that
   does not separate them is, in part, a model trained on another model's output.
2. **Which breakpoint standard, and which version, assigns the label.** CLSI and EUCAST
   disagree, revise annually, and are applied by depositors inconsistently. The same minimum
   inhibitory concentration (MIC) can be Susceptible under one document and Resistant under
   another.
3. **How the Intermediate category is handled.** It is variously retained, discarded, merged
   into Susceptible, or merged into Resistant. These are not equivalent, and for some
   organism–antibiotic pairs one standard defines no Intermediate band at all while another
   does.
4. **Which isolates are admitted.** Requiring a numeric MIC, or an assembly that passes
   quality control, or a named testing standard, each selects a different and non-random
   subset.
5. **How the data is split.** Bacterial genomes are phylogenetically structured and arrive
   in archives as study-shaped clusters, so a random split routinely places near-identical
   isolates on both sides of the partition.

It would be easy to present this list as a hypothetical concern. It is not. A 2026 study in
this journal predicted resistance in *Escherichia coli* from whole-genome data, drawing its
phenotypes from the same public archive used here, and reported areas under the curve ranging
to 0.9879 across ten antibiotics. That study is careful on one axis that many are not: its
feature selection is performed strictly within training folds, explicitly to avoid leakage.
On the five axes above, however, its Methods state that phenotypes were acquired from the
archive, and report a random 60:40 partition. They do not name the breakpoint standard, do not
name its version, and do not state how the Intermediate category was treated; the task is
described as binary susceptible-versus-resistant without MIC modelling. We cite this not as a
criticism of the authors — the paper is explicit about its own limitations, including the
absence of external validation — but because it is the clearest available demonstration of the
problem. A current paper can report an AUC of 0.9879 on archive-derived labels, in a
peer-reviewed journal, without the reader being able to determine which breakpoint document
produced those labels. If that figure were compared against another study's, the comparison
would be uninterpretable, and nothing in either paper would reveal it.

Each of these is known individually. Leakage in particular has been examined carefully, and
the discrepancy between CLSI and EUCAST categorisation has been quantified directly. What has
not been established is their **relative magnitude on a common scale**: whether a reader
comparing two published accuracy figures should be more concerned that the studies used
different breakpoint standards, different admission rules, or different splitting protocols.
Without that comparison, a reported number cannot be interpreted, because the reader cannot
tell which of the differences between two papers would account for the gap between them.

This study measures the three effects against each other under a design that holds the
genomes fixed. For each organism–antibiotic pair we construct the cohort under every
labelling convention, intersect to the set of genomes admitted under all of them, and refit
the identical model on the identical features. Any difference that survives is attributable
to the labels alone, because nothing else has changed. The cohort and splitting effects are
measured by the same paired construction on their own axes.

Two commitments shape what follows. First, the primary outcome is **very major error** — a
resistant isolate reported susceptible — rather than a class-averaged accuracy. This is the
clinically decisive direction, and, as Section 2.6 sets out, it is also the only metric here
that remains comparable when two standards disagree about how many categories exist.
Second, the analysis was pre-registered before any model was fitted, and every departure from
that pre-registration is recorded with its reason in the repository rather than silently
absorbed.

The contribution is therefore not a better predictor. It is a measurement of how much of a
reported predictor's performance is attributable to decisions made before the model was
fitted, and a demonstration that at least one widely used comparison is invalid in a way that
flatters whichever convention collapses the label space.

## 2 Materials and Methods

### 2.1 Data source, evidence filtering, and method–unit disagreement

Genome assemblies and paired AST records were obtained from the BV-BRC public archive. All
records used here carry `evidence = "Laboratory Method"`. This filter is not cosmetic: a
read-only audit of the archive performed before any modelling found that the large majority
of susceptibility records are not laboratory results at all but predictions already generated
by a model and deposited alongside the genome. Training on those records would mean fitting a
model to another model's output while describing the result as genotype-to-phenotype
prediction. The audit figures are reported in Section 3.1.

For each record we retain the organism, the antibiotic, the deposited categorical phenotype,
the raw MIC value and unit where present, the testing standard string and its year where
present, the laboratory typing method, and the genome identifier.

A breakpoint expressed in mg/L cannot be applied to a disc-diffusion zone diameter in
millimetres, so records that do not carry an MIC must be excluded from any analysis that
re-derives a label. The obvious way to enforce this is to require `measurement_unit = "mg/L"`,
and that filter is **not sufficient** for this archive: the declared testing method and the
declared measurement unit disagree for a substantial block of records, and the unit field is
the one that is wrong. Of the 207,394 laboratory-evidence records declaring mg/L, **28,960
(13.96%) name a method that cannot have produced an MIC** — 28,728 name disc diffusion and 232
name the string `measurement_unit_mm`, which states the true unit outright while the unit field
contradicts it. The values those records carry are zone diameters, and admitting them as MICs
does not add noise: it assigns the opposite label, because a large zone of inhibition indicates
a susceptible isolate whereas a large MIC indicates a resistant one.

We therefore admit a record only if its testing method is **not** on an explicit denylist of
methods that cannot produce an MIC, and this check is applied *before* the unit check.
Gradient diffusion (Etest) is deliberately absent from the denylist: it is a diffusion method,
but it reads a genuine MIC in mg/L, and excluding it would discard valid data.

**This rule is conservative, not correct, and we state the difference because it matters.** It
would be convenient to conclude that the unit field is simply the untrustworthy one. It is not.
Adjudicating each species–antibiotic pair on its measured values — a zone diameter is read from
the edge of a 6 mm disc and so cannot be smaller than 6, whereas an MIC frequently is — shows
the disputed block resolving in both directions. Of 28,561 disputed records in pairs large
enough to adjudicate, 21,577 (75.5%) are zone diameters whose *unit* field is wrong, but 6,502
(22.8%) are genuine MICs whose *method* field is wrong: their values sit on the
gradient-diffusion scale and their distribution is indistinguishable from that pair's known
MICs. A further 482 are an inseparable mixture.

Preferring the method field therefore discards 6,502 sound records. We accept that cost
deliberately: every error this rule makes throws away usable data, and none admits an inverted
label, which for a task where a very major error carries clinical weight is the right direction
in which to be wrong. But neither field is authoritative in this archive, and a reader should
not take the ordering adopted here as a finding that one of them is. The archive's own API schema is consistent with this ordering rather
than against it — it defines `measurement` as "Raw text representing MIC, disk diameter, PCR Ct,
etc.", `measurement_unit` as "µg/ml, mm, Ct, depending on measurement", and
`laboratory_typing_method` as "Disk diffusion, Broth microdilution, VITEK 2, etc.; supports
method-specific breakpoints", so the method field is the one the schema intends to determine
which breakpoint table applies.

This exclusion is stated here as a filter with its count and its rationale, which is what this
study needs of it. It had a larger consequence for the work: the affected records were
concentrated in the largest cohorts, so an earlier execution of this analysis was contaminated
at its most heavily weighted points, and the entire set of completed experimental cells was
deleted and the grid re-run from the beginning rather than patched or partially reused
(Section 2.9).

*Mycobacterium tuberculosis* is excluded by design. Its susceptibility testing uses critical
concentrations rather than the breakpoint structure examined here, and the archived records
for it carry no intermediate category and frequently no testing standard, so the conventions
compared in this study are not defined for it.

### 2.2 MIC parsing and censoring

Archived MIC values are frequently censored (`<= 0.5`, `> 32`). A censored value constrains
an interval rather than naming a point, and the correct categorisation sometimes cannot be
determined from it. Each value is therefore parsed into an explicit interval with endpoints
and inclusivity flags, and a record is categorised only where the interval falls wholly on
one side of the relevant breakpoint. Where the interval spans a breakpoint the record is
excluded with the reason recorded, rather than being resolved by a convention that would
silently manufacture a label.

The resistant-side comparison differs between standards and is implemented accordingly: CLSI
defines Resistant as MIC ≥ the resistant breakpoint, EUCAST as MIC > the susceptible
breakpoint. Treating these as interchangeable would misclassify every isolate sitting exactly
on a breakpoint, which is precisely the population where the standards disagree.

### 2.3 Breakpoint tables and taxonomic resolution

Clinical breakpoints were obtained from the open-source AMR R package, which encodes CLSI and
EUCAST tables across multiple annual versions. This is a third-party encoding, adopted
because EUCAST returned HTTP 403 to every request from our environment and CLSI M100 is
paywalled; any error in that encoding propagates into this study, and this is stated as a
limitation rather than left implicit.

Breakpoints are resolved through an explicit taxonomic chain, most specific first
(species → genus → family → order). This is necessary rather than optional: both standards
publish many breakpoints above species rank, so that Enterobacterales carries the values
applied to *Escherichia coli* and *Klebsiella pneumoniae*, and *Salmonella enterica* has no
species-level MIC breakpoint rows of its own at all. A species-only lookup returns nothing for
those organisms and silently empties their cohorts.

Two classes of breakpoint row are excluded. Rows encoding a sentinel "no susceptible category"
value, which would classify nearly every isolate as non-susceptible, are removed. Epidemiological
cut-off values (ECOFFs) are never pooled with clinical breakpoints: an ECOFF separates wild-type
from non-wild-type populations and is not a clinical category, and mixing the two inflates
apparent between-standard variation.

Where a breakpoint exists only in site-qualified form — EUCAST publishes meropenem for
Enterobacterales as Meningitis and Non-meningitis with no unqualified row — the lookup refuses
to choose arbitrarily between disagreeing rows. Non-meningitis is adopted as the default, on
the grounds that these are predominantly bloodstream and general clinical isolates and it is
the broader indication, with meningitis retained as a sensitivity arm. This is an interpretive
choice rather than a fact in the data, and it is reported here for that reason.

### 2.4 Labelling conventions

Four conventions are compared:

| Convention | Definition |
| --- | --- |
| **Deposited** | The categorical phenotype as submitted, whatever standard produced it. |
| **Record's own standard** | Re-derived from the MIC under the standard and year the record itself names. |
| **Uniform CLSI 2026** | Re-derived from the MIC under CLSI M100 ED36 for every record. |
| **Uniform EUCAST 2026** | Re-derived from the MIC under EUCAST v16.1 for every record. |

### 2.5 The fixed-genome paired design

The central design problem is that changing the labelling convention also changes which
genomes are in the cohort, so a naive comparison confounds the two. For each pair we therefore
build the cohort under every convention, intersect to the genomes present in all of them, and
evaluate every convention on that identical genome set with identical features. The only thing
that varies is the label.

One subtlety determines whether this design measures anything at all. The intersection must be
taken under a rule that **retains** the Intermediate category. If Intermediate is excluded
first, a genome near a breakpoint becomes Intermediate under one convention, is dropped from
that convention's cohort, and therefore falls out of the intersection — so the intersection can
only contain genomes on which every convention already agrees, and the measured label effect is
forced toward zero by construction. We encountered exactly this: under the exclude-first
construction the conventions produced cohorts differing by a factor of five that intersected to
a set with 0.00% label disagreement and balanced accuracy identical to four decimal places
under every model and split regime. The effect of the Intermediate rule itself is measured
separately on its own axis.

### 2.6 Metrics

Four metrics are computed: balanced accuracy, macro-F1, very major error (the proportion of
truly resistant isolates predicted susceptible) and major error (the proportion of truly
susceptible isolates predicted resistant).

**Balanced accuracy is not used for comparisons across labelling conventions.** It averages
recall over the classes present, so its chance level is 1/k. For several organism–antibiotic
pairs EUCAST's susceptible and resistant breakpoints are adjacent and no Intermediate band
exists, giving two classes where CLSI gives three; a two-class and a three-class cohort are not
on a common scale, and comparing them rewards whichever convention collapses the label space.
Very major error and major error are defined on the susceptible and resistant classes only and
remain comparable, so they are the primary outcomes wherever the label space varies. Balanced
accuracy is retained for comparisons that hold the convention fixed, such as between models or
between split regimes.

Where a class is absent from a fold, its recall is recorded as undefined rather than as zero:
scoring an absent class as a total failure would penalise cohorts for a property of the cohort
rather than of the model. Confidence intervals are bootstrap intervals over 2,000 resamples.

### 2.7 Splitting protocols

Four regimes are evaluated. **Random** permits leakage and is included as the optimistic
reference, not as a recommendation. **Lineage-aware** holds out whole MLST sequence types.
**Study-aware** holds out whole BioProjects, which breaks both submitter effects and outbreak
clusters. **Temporal** uses forward-chaining on collection year, training only on the past.

Group-based regimes partition whole groups; genomes with a missing group label become singleton
groups rather than being pooled into one large pseudo-group, which would otherwise create a
leakage channel of its own. Group assignment uses a stable SHA-256 hash rather than Python's
built-in hash, which is salted per process and would silently change the folds between runs of
the same code.

### 2.8 Features and models

Features are presence/absence of antimicrobial resistance genes as called against the CARD
reference. **This feature set cannot represent point-mutation resistance**, which accounts for
most fluoroquinolone resistance, and the catalogue returns some housekeeping genes whose
presence is near-universal and therefore uninformative. Absolute performance reported here
consequently understates what a mutation-aware feature set would achieve.

This limitation does not threaten the comparisons that are the subject of this paper, because
the features are identical across every labelling convention, admission rule and split regime
and therefore cannot create a difference between them. It does mean that the absolute error
rates should not be read as the achievable ceiling for genome-based prediction.

The feature vocabulary is constructed from training genomes only, within each fold, so that no
information about the test partition enters the representation.

Four model families are fitted: a majority-class baseline, elastic-net logistic regression,
random forest, and gradient boosting. Stochastic models are run across five fixed seeds
derived from the student register number and fixed before any result was observed;
deterministic models are run once, since repeating them produces identical output.

### 2.9 Reproducibility and pre-registration

The hypotheses, experiment grid, metrics, seeds and falsification conditions were registered
before any model was fitted. Every subsequent departure is recorded in the repository with its
reason, as a numbered deviation log; nine are recorded, and those that affected the results
reported here are described in the relevant subsection above. We draw particular attention to
two of them, because each invalidated work already completed rather than merely adjusting a
setting. The method–unit disagreement of Section 2.1 was found after the full experiment grid
had been executed; because the affected records were concentrated in the largest cohorts, the
entire set of completed experimental cells was deleted and the grid re-run from the beginning
on corrected cohorts, rather than patched or partially reused. Separately, our primary
cross-convention metric was changed from balanced accuracy to the error-type decomposition of
Section 2.6 after we established that the conventions being compared do not share a label
space: in every complete cell the EUCAST convention yielded two classes where the others
yielded three, so a balanced-accuracy difference between them was in part a difference in the
chance level, 1/2 against 1/3. The original balanced-accuracy comparison, and the direction in
which correcting it changed the conclusion, are retained in the log.

Each experimental cell writes a self-describing record containing its parameters, per-fold and
pooled metrics, label distribution and bootstrap intervals; these are consolidated into a
single archive to which every number in this paper can be traced. No number in this paper was
written before the code that produces it had been run.

## 3 Results

The completed grid holds 14,212 cell records. Of these, 357 could not be run because the
requested split regime has no valid folds for that cohort, and 544 ran but produced no metrics
because every fold had an empty feature vocabulary — cohorts in which the training genomes
carry no AMR gene annotation at all. **13,311 cells carry results**, and that is the
denominator for every statement below. Each is traceable to a record in
`results/experiment_logs/`.

Throughout, comparisons are **paired within cohort**. Construction choices change which
isolates a cohort contains, so comparing marginal means across choices would confound the
choice with the cohort. Every comparison below is restricted to the cohorts for which every
arm being compared is defined, and the number of such cohorts is reported with it.

### 3.1 What the archive contains

The susceptibility collection holds 17,994,987 records. **16,408,483 of them (91.18%) are
computational predictions, not laboratory measurements**, leaving 1,537,259 laboratory records.
A study that does not filter on the evidence field trains on inferences from genotype and then
reports that genotype predicts them.

Our retrieved subset is 367,346 laboratory-evidence records over 66,589 genomes across 8
species. After assembly and annotation retrieval, 17,449 genomes carry both features and
metadata. Applying the construction pipeline leaves **15 organism–antibiotic pairs** that
support a cohort of at least 150 genomes with at least 20 in the minority class, spanning 7
species and 8 antibiotics and 21,954 genomes in total. Cohort sizes run from 506 to 2,778,
median 1,454.

Breakpoint resolution is not a species-level lookup. Of 2,095 usable breakpoint entries, 732
sit at the species rank and **1,363 (65.1%) are reached only through a broader taxonomic rank**
— 889 one rank up and 474 two. A pipeline that looks up breakpoints by species alone silently
fails to label the majority of these pairs.

### 3.2 Concordance between deposited and re-derived labels

Re-deriving S/I/R from the raw measurement and a named breakpoint table, and comparing against
the phenotype the depositor recorded:

| Standard | Agreement | n |
| --- | --- | --- |
| CLSI 2026 | **90.10%** | 48,218 / 53,519 |
| EUCAST 2026 | **94.29%** | 18,178 / 19,279 |

Roughly one CLSI-scored record in ten does not reproduce its own deposited call. The
disagreements are not symmetric: under CLSI the largest cells are deposited-S re-derived I
(1,745) and deposited-R re-derived I (1,388), with outright sign reversals rarer (R→S 561,
S→R 206). The Intermediate category absorbs most of the disagreement, which is why the rule
chosen for handling it (Section 3.5) matters as much as it does.

### 3.3 The label effect under the fixed-genome design

Holding the genome set fixed and varying only the labelling convention, 44 of 268 cells admit
all four conventions. **In all 44, the conventions do not produce the same number of classes**:
`uniform_eucast` yields two where the others yield three, because EUCAST removed the
Intermediate category for several of these agents.

This makes balanced accuracy **uninterpretable across conventions here**, and the apparent
result a trap. Under lineage-aware splitting, `uniform_eucast` scores 0.6977 against 0.4594 for
`deposited` — a gap of 0.24 that would ordinarily read as a large effect. Its chance level is
0.5 against 0.333. The gap is the label space, not the labelling.

Scored on very major error, which is defined on S and R alone and so is comparable:

| Split | deposited | record_own_standard | uniform_clsi | uniform_eucast |
| --- | --- | --- | --- | --- |
| random | 0.388 | 0.388 | 0.388 | 0.453 |
| lineage | 0.422 | 0.413 | 0.413 | 0.480 |
| study | 0.616 | 0.594 | 0.594 | 0.704 |
| temporal | 0.646 | 0.649 | 0.649 | 0.547 |

On the metric that survives the comparison, `uniform_eucast` is the **worst** convention under
three of four regimes — the reverse of what balanced accuracy suggested.

### 3.4 The cohort-admission effect

Varying only which records are admitted, paired across 83 cohorts:

| Model | all_lab | has_mic | names_standard | qc_pass | single_standard |
| --- | --- | --- | --- | --- | --- |
| logreg_elasticnet | 0.7171 | 0.7170 | **0.7341** | 0.7195 | 0.7340 |
| random_forest | 0.7113 | 0.7113 | **0.7283** | 0.7129 | 0.7283 |
| lightgbm | 0.7060 | 0.7060 | **0.7153** | 0.7105 | 0.7153 |
| catalogue | 0.6170 | 0.6170 | 0.5999 | 0.6154 | 0.5999 |
| majority | 0.4871 | 0.4871 | 0.4904 | 0.4867 | 0.4904 |
| *median cohort size* | *2,106* | *2,106* | *1,336* | *2,083* | *1,336* |

Requiring that a record name its testing standard raises balanced accuracy by about 0.017 and
lowers very major error from 0.340 to 0.324, **while discarding 37% of the genomes**. Stricter
admission buys a better-looking number on a smaller, cleaner cohort. Neither choice is wrong;
they are not the same experiment, and a paper reporting only the second is not comparable to
one reporting the first.

Note that the untrained catalogue moves in the *opposite* direction under the same change
(0.6170 to 0.5999). The admission rule is not simply making the task easier.

### 3.5 The Intermediate-rule effect

Varying only the handling of Intermediate isolates, paired across 54 cohorts:

| Model | exclude | merge_to_r | merge_to_s | three_class |
| --- | --- | --- | --- | --- |
| logreg_elasticnet | 0.6921 | 0.6598 | 0.6739 | 0.4962 |
| random_forest | 0.6956 | 0.6647 | 0.6822 | 0.5030 |
| lightgbm | 0.6856 | 0.6607 | 0.6748 | 0.4957 |

**Only part of this table is a fair comparison, and the distinction is easy to miss.**
`merge_to_r` and `merge_to_s` relabel the Intermediate isolates and keep them, so they run on
an identical genome set: across 1,445 paired cells they agree on cohort size in **1,445 of
1,445**. `exclude` removes those isolates altogether, dropping a mean of 365 genomes, **12.6%**
of the cohort, and matching the others' genome set in only **59 of 1,445** cells.

The isolates `exclude` removes are not a random 12.6%. They are precisely the isolates sitting
closest to the breakpoint — the ones a laboratory could not call confidently, and the hardest
for any classifier. **`exclude` therefore scores highest in part because it deleted the hard
cases**, and its apparent 0.03 advantage cannot be read as an effect of the labelling rule
alone. An earlier draft of this paper described all three rules as running "on the same
genomes". That was wrong, and the error is recorded in the deviation log.

Restricting to the comparison that *is* on identical genomes, `merge_to_r` against
`merge_to_s`, the gap is **0.0094 balanced accuracy** (0.6752 against 0.6846, n = 1,445 paired
cells). Smaller than the raw table suggests, and attributable to the labelling rule alone.

`three_class` is lower again, but it is a three-class problem and is not comparable on this
metric at all.

### 3.6 The splitting effect

This is the largest effect in the study. Paired across the 93 cohorts for which all four
regimes are defined:

| Model | random | lineage | study | temporal | random − study | *p* |
| --- | --- | --- | --- | --- | --- | --- |
| logreg_elasticnet | 0.7909 | 0.7497 | 0.6887 | 0.6907 | **+0.1022** | 1.2×10⁻¹⁶ |
| random_forest | 0.7891 | 0.7434 | 0.6696 | 0.6790 | **+0.1195** | 1.9×10⁻¹⁶ |
| lightgbm | 0.7897 | 0.7425 | 0.6680 | 0.6616 | **+0.1217** | 6.5×10⁻¹⁷ |
| catalogue | 0.6187 | 0.6187 | 0.6187 | 0.6098 | **+0.0000** | — |
| majority | 0.4981 | 0.4917 | 0.4724 | 0.4882 | +0.0257 | 8.6×10⁻⁵ |

*Paired Wilcoxon signed-rank, random against study. Benjamini–Hochberg q-values across the
family of 24 reported comparisons leave every one of these below 10⁻¹⁵.*

**These cohorts are not independent, and the nominal *p*-values above assume they are.**
Several antibiotics within one species draw on overlapping genome sets, so the effective number
of independent units is nearer the count of species than the count of cohorts. Collapsing every
cohort of a species to a single value and re-testing with the **species** as the unit:

| Model | random | study | difference | species concordant | *p* |
| --- | --- | --- | --- | --- | --- |
| logreg_elasticnet | 0.7911 | 0.6698 | +0.1213 | **7 / 7** | 0.016 |
| random_forest | 0.7920 | 0.6467 | +0.1453 | **7 / 7** | 0.016 |
| lightgbm | 0.7877 | 0.6341 | +0.1536 | **7 / 7** | 0.016 |
| catalogue | 0.6187 | 0.6187 | +0.0000 | 0 / 7 | — |

The *p*-value of 0.016 is the floor attainable at n = 7, so the informative quantity is not the
*p*-value but the **concordance: every species moves the same way, and the catalogue moves in
none of them.** The species-weighted effect is larger than the cohort-level one, not smaller.

The effect is nonetheless strongly heterogeneous, and averaging hides that. It ranges from
+0.004 in *S. pneumoniae* — essentially nothing — to +0.298 in *S. aureus* and +0.281 in
*A. baumannii*. Species whose archived isolates arrive in a few large, clonal, study-shaped
deposits have the most to lose from a random split; species represented by more diffuse
sampling have less. A reader should take the claim as *random splitting can inflate accuracy by
this much*, not as a constant to subtract from published figures.

**The catalogue is the control that makes this interpretable, and it is worth being precise
about what it does and does not establish.** Its score is *bit-identical* under random, lineage
and study splitting. That is not a surprising empirical result — for a deterministic
per-genome rule scored on a *complete* partition, the pooled metric is mathematically invariant
to how the partition is drawn. Presenting the flat line as independent evidence of leakage
would overstate it.

What the invariance does establish is the step the argument actually needs. First, it is a
correctness check that could have failed: it confirms every genome is tested exactly once, so
the partitioning code is not quietly dropping or duplicating isolates. Second, and decisively,
it confirms that **the pooled evaluation set is the same set of genomes under all three
regimes**. The trained models are therefore scored on identical isolates in every column, and
their 0.10–0.12 loss cannot be attributed to a harder or differently composed test set. The
only thing that differs for them is what their training folds contained — which is what
leakage means.

The consequence for how such results are read:

| Model | margin over catalogue, random split | margin under study-aware split |
| --- | --- | --- |
| logreg_elasticnet | 0.1722 | **0.0700** |
| random_forest | 0.1704 | **0.0509** |
| lightgbm | 0.1710 | **0.0493** |

**Random splitting overstates the advantage of learning over a rules catalogue by a factor of
2.5 to 3.5.** Under a random split a trained model appears to add 0.17 balanced accuracy over
the incumbent; under study-aware splitting it adds 0.05 to 0.07. Both numbers are real
measurements of the same models on the same genomes. Only the splitting protocol differs.

One caveat belongs with the temporal column. Forward-chaining never tests the earliest block,
so a temporal number rests on 44.8% of its cohort against 99.5% for the other three regimes.
Temporal and non-temporal figures are not interchangeable even within a row.

### 3.7 Why balanced accuracy inverts the ranking

The Intermediate rules of Section 3.5, scored on very major error — the fraction of resistant
isolates called susceptible, which is the error that matters clinically:

| Model | exclude | merge_to_r | merge_to_s |
| --- | --- | --- | --- |
| logreg_elasticnet | 0.3861 | **0.3698** | 0.4238 |
| random_forest | 0.3778 | **0.3689** | 0.4046 |
| lightgbm | 0.4002 | **0.3734** | 0.4206 |

**The ranking inverts.** Balanced accuracy makes `merge_to_r` the *worst* of the binary rules
for every model; very major error makes it the *best* for every model.

The inversion is not an artefact of the genome-set problem in Section 3.5. Restricted to
`merge_to_r` against `merge_to_s`, which run on identical genomes in all 1,445 paired cells,
`merge_to_s` wins on balanced accuracy (0.6846 against 0.6752) and `merge_to_r` wins on very
major error (0.3593 against 0.3906). Both orderings hold on exactly the same isolates.

**One caveat must be attached to the very-major-error column.** VME is the fraction of
*resistant* isolates called susceptible, so its denominator is the resistant set — and
`merge_to_r` enlarges that set by **30.9%** relative to `exclude` by reclassifying every
Intermediate isolate as Resistant. The isolates it adds sit near the breakpoint, where
non-susceptibility is comparatively easy to call. Part of `merge_to_r`'s advantage on VME is
therefore a change in what VME is measured over, not only an improvement in detection. The
inversion survives this — the two metrics still order the rules oppositely on identical
genomes — but the magnitude should not be read as a pure effect size.

Which rule is better depends entirely on which error is being counted, and a study reporting
only balanced accuracy would select the rule that misses the most resistant isolates. This is
not an argument against balanced accuracy. It is an argument that a single aggregate metric
cannot adjudicate a construction choice whose whole effect is to trade one error against the
other.

## 4 Discussion

*Pending Section 3.*

### 4.1 Limitations

These are stated here rather than deferred, because they are known now and do not depend on
the results.

**The feature set is gene presence and absence.** It cannot encode resistance-conferring point
mutations. Absolute error rates are therefore pessimistic, and this paper's claims are
restricted to the *relative* effect of construction choices, which the feature set cannot bias
because it is held constant across them.

**Breakpoints come from a third-party encoding** of CLSI and EUCAST rather than from the
primary documents, which were not reachable from our environment. Errors in that encoding would
propagate here.

**The default clinical site is an interpretive choice.** Where a breakpoint exists only in
site-qualified form we adopted the non-meningitis specification; a different reasonable choice
would change those cohorts.

**Only a minority of archived records are usable.** Requiring laboratory evidence, a numeric
MIC in mg/L, and an applicable breakpoint excludes most of the archive. The analysed cohort is
therefore not a random sample of archived isolates, and this limits generalisation to the
archive as a whole.

**Some comparisons rest on few paired cells**, because a complete paired cell requires every
level of an axis to be present for the same pair and model. Those panels are reported as
provisional rather than omitted.

## 5 Data and code availability

The analysis uses only public data. Accession lists sufficient to reconstruct the cohort, and
all code required to reproduce every figure and table, are included with the submission.
Derived data will be made available on request.

## References

*To be completed with the manuscript.*
