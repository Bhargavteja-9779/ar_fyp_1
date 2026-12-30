# Predicting the laboratory, not the resistance: data construction choices set reported accuracy in genome-based antimicrobial susceptibility prediction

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

**Running title:** Predicting the laboratory, not the resistance

**Authors:** Bhargav Teja P N, Lanka Sree Chathurya, K. Arun Reddy, Ragavan K\*

**Affiliation:** School of Computer Science and Engineering, Vellore Institute of Technology,
Vellore, Tamil Nadu, 632014, India

**\*Correspondence:** Ragavan K, ragavan.k@vit.ac.in

---

## Abstract

**Introduction.** Reported accuracies for genome-based prediction of antimicrobial
susceptibility vary widely across studies, and the variation is usually attributed to the
organism, the antibiotic or the model. Between the archived measurement and the trained
classifier, however, sit construction choices — which records are admitted, which breakpoint
table defines the label, what is done with Intermediate isolates, how the data are split —
that groups make differently and rarely report. We measured how much of the reported
accuracy they determine.

**Methods.** From 367,346 laboratory-evidence susceptibility records covering 17,449 annotated
genomes, we built 15 organism–antibiotic cohorts and ran a factorial grid of 14,212 cells over
four labelling conventions, five cohort-admission rules, four Intermediate rules, four
splitting protocols and five models, including a majority-class baseline and an untrained
catalogue of acquired resistance determinants, with a higher-capacity gradient-boosted arm
added afterwards to test whether the effects depend on weak learners. Every comparison is paired within cohort, so a choice is never confounded with the cohort it
changes.

**Results.** The largest effect is the splitting protocol: replacing random splitting with study-aware splitting costs trained models
0.102–0.122 balanced accuracy (paired Wilcoxon *p* < 2×10⁻¹⁶, n = 93 cohorts), while the
untrained catalogue, which cannot leak population structure, scores bit-identically under
both. Learning's apparent advantage over the catalogue consequently falls from 0.17 balanced
accuracy to 0.05–0.07, and the ranking of Intermediate rules **inverts** between metrics. In
deployment terms, a random split indicates 24.95% of isolates releasable at a 3% error among
released where study-aware splitting supports 14.88% (*p* = 1.67×10⁻⁵, n = 42). The effect
is not a property of weak models — the highest-capacity model is best under both protocols
and still loses 0.1130 (*p* = 3.34 × 10⁻⁶, n = 22 cohorts) — but it
is partly a property of the feature set. In *Escherichia coli*, 13
quinolone-resistance-determining substitutions raise study-aware balanced accuracy from
0.6803 to 0.9667 and collapse the penalty from 0.1683 to 0.0005. A capacity-matched control rules
that out there: 13 accessory genes drawn at random retain a penalty of 0.1492 in all 40
draw-models, falling from 0.6779 to 0.5287 — chance, so what they appeared to know was the
submitting laboratory. Across the 4 ciprofloxacin cohorts balanced
enough to measure, mechanism features reduce the penalty in
3 and remove it in 1, but the
control supports the dissociation in *E. coli* only: in the clonal *Neisseria gonorrhoeae*
matched random draws carry 0.3551 against
0.3802 for the mutations, and in *Staphylococcus aureus*
0.1090 against 0.1203. The
dissociation is demonstrated in *E. coli* and not established in general.

**Discussion.** No model here is clinically usable: very major error runs 0.24–0.46 on gene
features, against regulatory expectations in the low single digits, and mutation-aware
features narrow but do not close that gap. The contribution is a measurement, not a predictor.
Construction choices move the headline number by as much as the choice of model does, and the
splitting protocol by more, so reported accuracies are not comparable across studies that do
not state them, and a benchmark table assembled from such numbers compares protocols rather
than methods. We recommend reporting the admission rule, the breakpoint standard and version, the
Intermediate rule and the splitting protocol alongside any accuracy figure, and including an
untrained incumbent as a control, which measures leakage directly at no modelling cost.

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

Two families of method populate that literature. The first is rules-based: a curated
catalogue of resistance determinants is searched for in the assembly, and the isolate is
called resistant if a determinant for the drug is found. ResFinder [1], the
Comprehensive Antibiotic Resistance Database [2], AMRFinderPlus and its reference
gene catalogue [3], and species-specific tools such as Kleborate for
*Klebsiella pneumoniae* [4] work this way, as does PointFinder for the chromosomal
point mutations that acquired-gene catalogues cannot represent [5]. The second is
supervised learning on genomic features, which has been applied with gene presence/absence
[6,7], *k*-mers [8,9], pan-genome and structural
features [10], and rule-learning methods that return an interpretable classifier
[11]; it has been extended from the categorical susceptible/resistant call to regression
on the minimum inhibitory concentration itself [12,13], and packaged as
deployable predictors [14,15]. Comparisons between the two families have
generally found them competitive [16,17], which matters here because a rules
catalogue is the natural control for a learned model: it is the incumbent that learning must
beat to be worth its complexity.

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
this journal [18] predicted resistance in *Escherichia coli* from whole-genome data, drawing
its phenotypes from the same public archive used here, and reported areas under the curve
ranging to 0.9879 across ten antibiotics. That study is careful on one axis that many are not: its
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

Each of these is known individually, and in several cases well. Leakage and confounding in
genomic machine learning have a general statement [19] resting on a formulation of
leakage that predates the application [20]; the specifically bacterial version — that
population structure, not mechanism, can carry a classifier — is the central concern of
pangenome-wide association methods [21,22,23], and the tooling for
recognising lineage structure in a collection is mature [24,25]. Within AMR
prediction the problem has been examined carefully [26,7,27], and
agreement between independently built prediction pipelines on the same isolates has itself
been measured and found imperfect [28]. External validation of published predictors on
new collections has likewise found performance below the originating report [29],
and the effect of limited and imbalanced training data has been studied directly
[30]. The discrepancy between CLSI and EUCAST categorisation has been examined
directly: reviewing articles that applied both standards, Cusack et al. [31] found that 19 of
20 studies whose main aim was the comparison reported significant discrepancies in at least
one pathogen–antimicrobial combination, with EUCAST generally yielding lower susceptibility.
What has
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

Because a difference in balanced accuracy is hard to act on, Section 3.9 restates the largest
of these effects in operational terms. Instead of requiring a model to call every isolate, it
asks how much of a caseload a model could clear early at an error rate a laboratory would
accept, and shows that the answer measured on a randomly split dataset is roughly a third
larger than the answer the same cohorts support once study structure is respected. That
analysis was not pre-registered and is reported as exploratory.

Section 3.11 then asks what the splitting penalty is made of. The usual explanation — that a
model rewarded for recognising population structure will do so — is widely stated and rarely
demonstrated inside a cohort, and it predicts that features encoding a mechanism rather than
a lineage should not carry the penalty. In *Escherichia coli* they do not:
13 quinolone-resistance-determining substitutions keep a penalty of
0.0005 where 364 accessory-genome features keep
0.1683, and are the more accurate of the two. A capacity-matched control rules out the
arithmetic reading there, which is that thirteen inputs cannot memorise what 364 can.
Repeating both in every ciprofloxacin cohort balanced enough to carry them bounds the result
sharply: mechanism features reduce the penalty in
3 of 4 cohorts and remove it in
1, but the control supports the dissociation in *E. coli* alone. In
*Neisseria gonorrhoeae*, a clonal organism whose resistance mutations travel with the clone,
arbitrary genes and causal mutations are equally good clone labels. What carries the penalty
is what the features encode about population structure; that mechanism features escape it we
demonstrate in one organism and do not establish in general. That work was prompted by an objection to our
own draft, covers one drug class, and is reported as exploratory.

## 2 Materials and Methods

### 2.1 Data source, evidence filtering, and method–unit disagreement

Genome assemblies and paired AST records were obtained from the BV-BRC public archive
[32], whose curated susceptibility holdings have been described as a resource for exactly
this prediction task [33]. All records used here carry
`evidence = "Laboratory Method"`. This filter is not cosmetic: a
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
Adjudicating the disputed records on their measured values, rather than on either metadata
field, shows the block resolving in both directions: some are indeed measurements whose unit
field is wrong, but others are genuine concentrations whose *method* field is wrong, their
values sitting on the gradient-diffusion scale and their distribution indistinguishable from
that pair's known MICs.

Preferring the method field therefore discards sound records, and for the cohorts built here
that cost is **6,502 records**. We accept it deliberately: every error this rule makes throws away usable data, and none admits an inverted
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
Paired comparisons use the Wilcoxon signed-rank test [34] over cohorts, with
Benjamini-Hochberg correction across the families of tests reported in each section.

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
random forest, and gradient boosting. Penalised logistic regression is included as a
first-class competitor rather than a foil: across clinical prediction tasks a systematic
review found no performance benefit of machine learning over logistic regression
[35], and the protocol here forbids weakening a baseline to flatter a comparison. Stochastic models are run across five fixed seeds
derived from the student register number and fixed before any result was observed;
deterministic models are run once, since repeating them produces identical output.

A fifth, deliberately higher-capacity gradient-boosted model was added after the main results
were complete, for one purpose: to test whether the splitting effect is an artefact of weak
learners (Section 3.10). It uses 800 trees, 63 leaves, a learning rate of 0.05 and a minimum
of 5 samples per leaf, against 300 trees at library defaults for the standard configuration.
It was added as an additional arm and replaces nothing; no earlier result was recomputed or
reinterpreted in light of it.

### 2.9 Reproducibility and pre-registration

The hypotheses, experiment grid, metrics, seeds and falsification conditions were registered
before any model was fitted. Every subsequent departure is recorded in the repository with its
reason, as a numbered deviation log; twelve are recorded, and those that affected the results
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

That claim is checked mechanically rather than asserted. A script extracts every numeric
literal from this manuscript and searches the generated result files for it; quantities that
are arithmetic on a stored value, such as a percentage of a stored fraction, are listed
individually with the file and key they derive from. All 215 numeric claims in this text trace.
The check has already caught two faults in our own drafting: three figures quoted from an
unsaved interactive computation, and a set of percentages computed against an undeclared
denominator that silently excluded 399 records while reading as a partition.

### 2.10 Selective prediction: a rule-out operating point

Sections 2.1–2.9 evaluate models that must call every isolate. Section 3.9 relaxes that
requirement, because a diagnostic laboratory would not deploy a model that way. Allowing a
classifier to abstain and trading error against the share of cases it declines is an old idea
with a classical optimum [36]; what is specific here is that the abstention is one-sided
and the error budget is the one a laboratory would set. The rule evaluated is one-sided: report Susceptible from the genome when the model's estimated
probability of resistance is at or below a threshold *t*, and send every other isolate for
full phenotypic testing. The quantity of interest is **coverage** — the share of isolates
released early — at an error the laboratory would accept among those released.

Two error rates are distinguished throughout, because they are different numbers and
conflating them is the easy mistake. The **released error rate** is P(truly resistant |
reported susceptible): of the results released early, the share wrong in the direction that
harms a patient. This is the operational quantity and thresholds are selected against it. The
**very major error** is P(reported susceptible | truly resistant), the conventional
device-regulatory quantity, reported alongside.

Threshold selection is where this analysis can most easily be made to lie. Choosing *t* on
the same isolates used to report coverage inflates coverage exactly as evaluating a model on
its training data does. Every operating point below therefore selects *t* on a calibration
half of the out-of-fold predictions and measures coverage and error on the held-out half,
averaged over 20 random halvings. Two further guards proved necessary. Selecting the
highest-coverage threshold whose *point* estimate cleared the target did not survive the
split — a 3% target came back at 20% on held-out isolates, because the chosen threshold sat
exactly where the calibration sample happened to look clean. Selection therefore uses a
one-sided Clopper–Pearson upper bound on the released error rate at α = 0.05, and a threshold
must release at least 20 calibration isolates to be eligible at all. The naive in-sample
figure is computed as well and stored beside every held-out figure, so the size of the
optimism is visible in the released results rather than hidden.

This analysis was not pre-registered and is reported as exploratory; it is recorded as
deviation D-013 with its reasoning. It uses the 15 qualifying pairs at admission `all_lab`,
convention `uniform_clsi` and Intermediate `exclude` — the configuration of the admission
axis — across the four split regimes, three trained models and five seeds. Of 900 cells, 811
produced out-of-fold predictions; the remainder fell below the minimum cohort or minority-class
size and are reported rather than dropped.

### 2.11 A mutation-aware feature set for the fluoroquinolone cohorts

Section 2.8 records that gene presence/absence cannot represent point-mutation
resistance. For fluoroquinolones that is not a minor gap but the dominant mechanism, so for
the three qualifying ciprofloxacin cohorts we built a feature set that can represent it and
repeated the comparison.

The quinolone-resistance-determining regions of *gyrA* and *parC* were obtained from the
archive directly rather than by re-annotating assemblies. For each genome the two proteins
were retrieved and the residues at *gyrA* 83 and 87 and *parC* 80 and 84 read off; a
substitution relative to the wild-type residue becomes a binary feature such as
`gyrA_S83L`. Two further tokens per gene record that the gene was found and unmutated, or
could not be resolved, so that an unresolvable genome is distinguishable from a susceptible
one rather than silently resembling it.

**Residue positions are located by anchor, not by index.** Indexing at an absolute position
breaks on any allele carrying an indel or a different start codon. Each sequence is instead
anchored on the motif `HPHGD`, which is strongly conserved in both proteins and, in the
*E. coli* K-12 reference, ends immediately before the first residue of interest in each; the
two codons then sit at fixed offsets from it. A sequence not containing exactly one
occurrence of the anchor is recorded as uncallable rather than guessed at, as is a genome
whose duplicate annotations of the same protein disagree.

Of 6,337 genomes, 6,329 yielded at least one callable protein; 5 sequences were uncallable
and 9 genomes carried disagreeing copies. The 6,337 genomes resolve to only 366 distinct
protein sequences, which is why this is cheap.

**What this feature set does not cover**, since it bounds every result derived from it:
*gyrB* and *parE* carry their own quinolone-resistance regions and are not included; neither
is efflux-mediated nor plasmid-mediated quinolone resistance. It is a mutation-aware feature
set for the dominant mechanism, not a complete one. Dedicated tools exist for calling
resistance point mutations across the genome [5] and would cover more; the narrow
approach here was chosen because it is verifiable from the archive without re-annotation.

Three feature sets are then compared on identical cohorts, folds, models and seeds: the
standard gene presence/absence (`genes`), the QRDR substitutions alone (`qrdr`), and both
(`genes+qrdr`).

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

All four axes are placed side by side in **Figure 1**; the label-space problem of this
subsection is shown in **Figure 2**.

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
lowers very major error from 0.340 to 0.324, **while shrinking the median cohort from 2,106
genomes to 1,336, a reduction of 37%**. Stricter
admission buys a better-looking number on a smaller, cleaner cohort. Neither choice is wrong;
they are not the same experiment, and a paper reporting only the second is not comparable to
one reporting the first.

Note that the untrained catalogue moves in the *opposite* direction under the same change
(0.6170 to 0.5999). The admission rule is not simply making the task easier.

### 3.5 The Intermediate-rule effect

Shown in **Figure 3**.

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

Shown in **Figure 4**, with the untrained catalogue as the control series.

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

### 3.8 Is the splitting penalty constant, or does it depend on the other choices?

Reporting four construction axes on a common scale presumes the axes are roughly separable.
If the cost of random splitting itself depended on how records were admitted or how
Intermediate isolates were handled, then a single figure for "the splitting effect" would be
misleading and the advice *control your splits* would be incomplete. The question follows
directly from the paper's own framing, and we are not aware of a prior study that asks it.

We tested it by computing the random-minus-study gap **separately for each level of another
axis, paired within one (species, drug, model)**, so a difference between levels cannot come
from a different cohort or a different model.

| Axis held against splitting | *n* per comparison | Largest paired difference in the gap | As a share of the gap | Interaction at *p* < 0.05 |
| --- | --- | --- | --- | --- |
| Cohort admission rule | 63–66 | 0.0116 | 9.5% | no |
| Intermediate rule | 42–66 | 0.0173 | 13.9% | **yes**, two pairs |
| Labelling convention | 6–9 | 0.0539 | 28.4% | no, but **underpowered** |

**Against the admission rule the splitting penalty is effectively constant**, varying by under
a tenth of its own size across five admission levels. Against the Intermediate rule a
difference is detectable but small: the gap is 0.1327 under `merge_to_r` and 0.1215 under
`merge_to_s`, a difference of 0.0142 on a main effect of about 0.12. In both cases the
splitting penalty is close to additive, which is what licenses placing these axes on one
scale.

**For the labelling convention the question is open, and we report it as open.** Only 6 to 9
cohorts carry every convention paired, so the absence of a detected interaction here is not
evidence of absence.

One methodological warning belongs with this table, because the obvious way to compute it is
wrong. Read off the *marginal* means, the leakage gap appears to range from 0.1207 under
`uniform_clsi` to 0.2449 under `uniform_eucast` — a spread of 0.1243, which is 65% of the main
effect and would look like a dramatic interaction. It is not. Those marginals are computed
over different cohort sets, from 6 cohorts to 42, so the spread mixes an interaction with a
change of population. Paired properly within cohorts the largest difference is 0.0539. This is
the same error the paper is about, encountered in our own analysis, and the released code
records the marginal figure explicitly labelled as confounded so the two cannot be mistaken
for one another.

### 3.9 What a laboratory could actually automate, and what leakage hides

Every result above holds the model to calling each isolate, and on that basis none of them is
usable. A laboratory does not need that. It needs to know whether some part of the caseload
can be cleared early while the rest goes for culture. Under the rule-out rule of Section 2.10,
that question has an answer, and the answer depends on how the evaluation was split.

Accepting a 3% error among released results, a random split suggests that **24.95%** of
isolates could be reported susceptible from the genome without waiting for phenotypic testing.
Under study-aware splitting the same cohorts and models support **14.88%**. The difference,
paired within cohort and model across 42 cohort-models, is **10.07 percentage points** (paired
Wilcoxon, *p* = 1.67×10⁻⁵). At a 1% accepted error the figures are 11.47% and 6.07% (difference
5.40 points, *p* = 0.017); at 5%, 32.37% and 24.81% (difference 7.56 points, *p* = 1.01×10⁻⁵).

This is the paper's central finding expressed in the units a deployment decision is actually
made in. The leakage gap of Section 3.6 is a difference in balanced accuracy, and a reader may
reasonably ask what 0.10 balanced accuracy costs in practice. It costs, at a 3% error budget,
roughly 10% of the caseload: a laboratory sizing a genome-based triage step from a
randomly-split published accuracy would plan for a third more automation than the protocol
delivers.

Three qualifications matter more than the headline. First, in **19 of the 42 cohort-models
nothing at all can be released safely under either protocol** — the model cannot identify any
subset meeting a 3% error bound. The 10-point gap is therefore concentrated in the 23
cohort-models where rule-out is possible at all, and of those, 20 favour the random split and
3 go the other way (Figure 5A). Second, the held-out released error rate under study-aware
splitting averages **0.0067** against the 3% target, so the conservative selection delivers its
guarantee with room to spare; the price is the 19 cohorts where it refuses to release anything.
The corresponding very major error — the share of *resistant* isolates released — is **0.0666**,
still above device-regulatory expectations, which is why Section 4.3 does not retract its
conclusion. Third, the in-sample optimism is real and substantial: choosing the threshold on
the evaluation data would have added **4.95 percentage points** of apparent coverage under
study-aware splitting, which is half the leakage effect itself. This is the same optimism that
selecting any hyperparameter on the evaluation partition produces, documented for
cross-validated model selection generally [37,38]; it is worth separating
from the leakage effect because the two are additive here and a study could suffer both.

The ordering across regimes is not monotone everywhere (Figure 5B). At a 3% and 5% error
budget coverage falls steadily from random through lineage-aware and study-aware to temporal.
At a 1% budget temporal splitting (7.7%) exceeds study-aware (3.3%), on the 36 cohort-models
evaluated under all four regimes. We do not have a confident explanation; temporal evaluation
tests only 44.8% of each cohort (Section 3.6), and a different and smaller test population is
the obvious candidate. We report the exception rather than describing a trend the data do not
carry.

### 3.10 Is the splitting effect an artefact of weak models?

A reader may reasonably object that the models used here are modest, and that a stronger
learner would extract the resistance mechanism rather than the population structure and would
therefore be less disturbed by study-aware splitting. If that were so, the central measurement
of this paper would be a property of its models rather than of its data.

We tested it directly by adding the higher-capacity gradient-boosted configuration of
Section 2.8 and ordering all models by how well they do under the easiest protocol.

| Model, ordered by random-split skill | *n* cohorts | Random | Study-aware | Penalty | Paired *p* |
| --- | --- | --- | --- | --- | --- |
| Majority class | 22 | 0.4992 | 0.4659 | 0.0332 | not applicable |
| Catalogue (untrained) | 22 | 0.6153 | 0.6153 | 0.0000 | not applicable |
| Elastic-net logistic regression | 22 | 0.7847 | 0.6692 | 0.1155 | 9.54 × 10⁻⁷ |
| Random forest | 22 | 0.7849 | 0.6616 | 0.1233 | 9.54 × 10⁻⁷ |
| Gradient boosting (300 trees) | 22 | 0.7857 | 0.6532 | 0.1325 | 9.54 × 10⁻⁷ |
| Gradient boosting (800 trees, 63 leaves) | 22 | 0.7911 | 0.6780 | 0.1130 | 3.34 × 10⁻⁶ |

The highest-capacity model is the best model under random splitting
(0.7911) and also the best under study-aware splitting
(0.6780) — and it still loses
**0.1130 balanced accuracy** when the protocol changes
(paired Wilcoxon p = 3.34 × 10⁻⁶, n = 22
cohorts). Across the four trained models the penalty ranges from 0.1130 to
0.1325.

**We do not claim the penalty grows with model capacity, and the experiment cannot support
that claim.** The four trained models span only 0.0064 balanced accuracy
under random splitting, so any line fitted through four points over that range is leverage
rather than evidence; fitting one across all six rows returns a positive slope only because
the majority and catalogue baselines anchor the bottom of the range. What the experiment
establishes is narrower and sufficient: the penalty does not disappear at the top of the
ladder.

A second limit is worth stating plainly, because it bounds how far this answer reaches. The
experiment varies model capacity, not feature richness. Cohorts here carry a mean of
208 binary gene indicators and at most
408, so a higher-capacity learner has limited additional signal
available to it, and the near-identical random-split performance of all four trained models is
itself evidence that the representation, not the learner, is the binding constraint. A
mutation-aware feature set could behave differently, and this experiment says nothing about
that case. Section 3.11 tests it directly for the cohorts where the distinction matters most,
and finds that it behaves very differently indeed.

### 3.11 What happens when the features can represent the mechanism

Section 3.10 could not answer whether its result was bounded by the representation rather
than the learner, and named that as open. For the fluoroquinolone cohorts it can now be
answered, and the answer bears on both the absolute error rates reported throughout and the
explanation this paper gives for its own headline effect.

**The residue calls are right, and this is checkable without reference to any model.** In
*Escherichia coli* the proportion of isolates the laboratory called resistant rises with the
number of QRDR substitutions exactly as the mechanism predicts: 0.018
with none (1,594 isolates), 0.157 with one,
0.864 with two, 0.998 with three
and 1.000 with four. The stepwise accumulation of resistance
through successive target mutations is a textbook property of this drug class, and
recovering it from the archive is the strongest available evidence that the calls are sound.

**Four of six cohorts can carry the comparison, and which ones is reported before the result
rather than after it.** *Klebsiella pneumoniae* ciprofloxacin is
98.6%
resistant and *Salmonella enterica* ciprofloxacin is
3.8%
resistant. In cohorts that imbalanced, balanced accuracy sits near chance for a small feature
set and very major error is driven to near zero by a model that simply calls everything
resistant; neither number means what it appears to mean, and both are excluded here. The
remaining four are informative: *E. coli* at
36.0% resistant over 2,734 genomes,
*Staphylococcus aureus* at 36.7% over 694,
*Neisseria gonorrhoeae* at 22.3% over 574, and
*Pseudomonas aeruginosa* at 74.3% over 171. The
table immediately below is *E. coli*, the largest and the one the capacity control was run
in; the cross-cohort result follows it and is less tidy.

| Feature set | Features | Random | Study-aware | Leakage penalty |
| --- | --- | --- | --- | --- |
| Gene presence/absence | 364 | 0.8486 | 0.6803 | **0.1683** |
| Accessory genes drawn at random | 12.5 | 0.6779 | 0.5287 | **0.1492** |
| QRDR substitutions only | 13 | 0.9673 | 0.9667 | **0.0005** |
| Both | 378 | 0.9794 | 0.9726 | 0.0068 |

Figure 6 shows both the comparison and the check. Two things follow, and they point in
different directions for this paper.

**First, the absolute pessimism of the main results is substantially a property of the
feature set.** Thirteen mechanism features beat 364 accessory-genome
features by 0.2865 balanced accuracy under
study-aware splitting — 0.97 against 0.68. Adding QRDR features to the gene set improves
every regime: +0.0956 under random,
+0.1267 under lineage-aware, +0.1373 under
study-aware and +0.0482 under temporal, pooled over the 12
cohort-models. Section 4.3's statement that these models are not clinically usable is
unchanged for the archive as a whole, but the reason it gave — that the representation cannot
express the dominant fluoroquinolone mechanism — is now measured rather than conjectured.

**Second, and more important for this paper's central claim, what carries the leakage
penalty is what the features encode, not how many there are.** With gene presence/absence
the penalty in this cohort is 0.1683; with mechanism features alone it is
0.0005 — not merely smaller but absent.

The obvious competing explanation is capacity: thirteen inputs cannot memorise what
364 inputs can, so the missing penalty might be a property of
the count rather than the biology. We drew
10 feature sets of 13 accessory genes at random from the
cohort's vocabulary and ran them through identical folds, models and seeds, giving feature
sets capacity-matched to the QRDR set and causally meaningless. They realise
12.5 features on average rather than 13, because the
rarity filter applied to every feature set here drops a drawn gene that falls below it
inside a training fold, putting the comparison very slightly in the control's disfavour on
capacity.

They behave like the full gene set, not like the mechanism features. Their mean leakage
penalty is 0.1492 against 0.1683 for all
364 genes and 0.0005 for QRDR, it is positive in
40 of 40 draw-models
(*p* = 1.8 × 10⁻¹²), and no single draw escapes it
(range 0.0017 to 0.2400). Thirteen arbitrary accessory genes
reach 0.6779 balanced accuracy under a random split, which looks like
a working classifier, and 0.5287 under a study-aware one, which is
chance: essentially everything they appeared to know about resistance was the laboratory the
isolate came from. That is the behaviour of the untrained catalogue control in Section 3.6,
which scored bit-identically under both regimes because it cannot encode population
structure. The accessory genome tracks lineage; a model given it learns the lineage;
study-aware splitting removes the shortcut and the model falls back to what little mechanism
it encoded.

**The effect replicates in direction but not in magnitude, and in one cohort not at all.**
Running the same comparison in every cohort whose class balance can carry it gives four
answers rather than one.

| Cohort | Genomes | % R | Genes | QRDR | Matched random | Reduction |
| --- | --- | --- | --- | --- | --- | --- |
| *Escherichia coli* | 2,734 | 36.0 | 0.1683 | **0.0005** | 0.1492 (n=13) | 0.1678 |
| *Staphylococcus aureus* | 694 | 36.7 | 0.4017 | 0.1203 | 0.1090 (n=6) | 0.2814 |
| *Pseudomonas aeruginosa* | 171 | 74.3 | 0.0902 | 0.0693 | 0.0006 (n=5)* | 0.0209 |
| *Neisseria gonorrhoeae* | 574 | 22.3 | 0.3587 | 0.3802 | 0.3551 (n=9) | **-0.0215** |

The matched-random column draws that cohort's own realised QRDR feature count at
random from its accessory genome, so it is capacity-matched and causally
meaningless. \* Degenerate: the *P. aeruginosa* draws score 0.5002 under
random splitting and 0.4995 under
study-aware splitting, so they have no accuracy to lose and their near-zero penalty
carries no information.

Figure 7 shows the four cohorts together. Mechanism features reduce the leakage penalty in
3 of the 4 cohorts, by
0.1121 on average, and drive it to
zero in 1. The reduction in *S. aureus* is the largest in
absolute terms, from 0.4017 to 0.1203. **In
*N. gonorrhoeae* there is no reduction at all**: the penalty is
0.3587 with gene presence/absence and
0.3802 with the mechanism features, marginally *worse*.

That exception is the most informative single number in this section, and it is not a
failure of the residue calls — the model-free check passes in *N. gonorrhoeae* as it does
elsewhere, with resistance running 0.022 at zero substitutions
against 0.527 at three. It is a failure of the argument's
premise. The claim that mechanism features cannot carry a lineage assumes the mechanism is
not *itself* distributed clonally. *N. gonorrhoeae* is a strongly clonal organism in which
resistant lineages have disseminated, so in this cohort the QRDR genotype is very nearly a
clone label: a model given the mutations is still given population structure, and
study-aware splitting still takes something away from it. Where the same mutations arise
repeatedly across unrelated backgrounds, as in *E. coli*, they carry mechanism without
carrying lineage and the penalty goes.

**Run in all four cohorts, the capacity control narrows this further, and in one cohort
argues against us.** It was first run in *E. coli* alone. Only *E. coli* supports the
reading we drew from it.

In *Staphylococcus aureus* the matched draws carry
0.1090 and the mutations
0.1203. The mutations there behave like
any arbitrary set of the same size, so the fall from
0.4017 for the full gene set is
explained by having few features, not by what they mean. In *Neisseria gonorrhoeae*
the draws carry 0.3551 against
0.3587 for the full gene set and
0.3802 for the mutations:
every feature set carries the same penalty, which is what clonality looks like. Nine
arbitrary accessory genes reach
0.8675 balanced accuracy
there under a random split, and the penalty barely varies across draws
(0.3540 to
0.3569), so very nearly any
nine genes identify the clone.

In *Pseudomonas aeruginosa* the control does not discriminate at all, for the reason the
table notes: a feature set at chance under both regimes has no accuracy to lose, so its
near-zero penalty is not evidence that a set of that size cannot encode a laboratory.

The honest statement is therefore narrower than either the *E. coli* cohort or our earlier
draft claimed. **Within *E. coli*, what carries the leakage penalty is what the features
encode about population structure and not how many features there are**: there the matched
draws keep 0.1492 against
0.1683 for the full gene set while
the mutations keep 0.0005. That
dissociation is clean in one cohort of four; in the others the control either reproduces the
mutations' behaviour with meaningless features of the same size, shows every feature set
carrying the same penalty, or fails to discriminate. We therefore report the mechanism as
demonstrated in *E. coli* and **not established in general**. The condition under which it
fails — a clonally distributed mechanism — is itself supported by the *N. gonorrhoeae*
draws, where arbitrary genes and causal mutations are equally good clone labels.

**Three cautions.** Where resistance is carried by acquired genes the accessory genome *is*
the mechanism and no such separation is available, so nothing here
extends beyond mechanisms that are point mutations. The QRDR feature set is incomplete
(Section 2.11); *gyrB* and *parE* carry their own QRDRs, and efflux-mediated resistance is
not represented at all — which is the most likely reason *P. aeruginosa*, where efflux is
prominent, shows both the smallest gene-feature penalty and the smallest reduction, and
38.8% of its isolates with no QRDR substitution are
nonetheless resistant. And three of the four cohorts hold fewer than 700 genomes, so the
individual gaps are point estimates on modest samples; the pattern across them, not any one
of them, is what we claim.

## 4 Discussion

### 4.1 What the measurements say

Placed on a common scale, the four construction axes are not of comparable size. The splitting
protocol dominates: 0.10–0.12 balanced accuracy, against 0.017 for the admission rule and
0.0094 for the Intermediate rule once that comparison is restricted to identical genomes. A
reader comparing two published accuracy figures should therefore ask first how each study
split its data, and only then about its breakpoint standard or its handling of Intermediate
isolates. That ordering is the result; the existence of any one effect is not new.

The feature set behaves like a fifth axis, and in *E. coli* it is larger than three of the
four. Replacing 364 accessory-genome
features with 13 mechanism features moves study-aware balanced
accuracy by 0.2865 (Section 3.11), against
0.1683 for the splitting protocol in that cohort. We did not pre-register it as
an axis and cannot place it on the common scale, because it is available for one drug class
and measurable in 4 cohorts, in one of which it does not hold. It belongs in the ordering a reader asks about all the same:
*which features* is a construction choice, it is reported as rarely as the others, and where
the mechanism is a point mutation it is the one that matters most.

The labelling-convention axis is a different kind of problem. It is not that the conventions
produce different accuracies — it is that for every one of the 44 complete cells they produce
a different *number of classes*, because EUCAST has withdrawn the Intermediate category for
several of these agents. Balanced accuracy is not comparable across a change in label-space
size, and the convention that collapses three classes into two gains roughly 0.24 from the
change in chance level alone. Any benchmark table pooling EUCAST-labelled and CLSI-labelled
results on balanced accuracy is measuring the standards, not the methods.

### 4.2 What is actually new here

Each ingredient is known, and one of them is thoroughly known. Hu et al. [26] benchmarked four
prediction tools across 78 species–antibiotic combinations under random, phylogeny-aware and
homology-aware folds, and reported macro-F1 ≥ 0.8 in 81% of random-split experiments falling to
60% and 50% under the leakage-controlled schemes — alongside the rule-based ResFinder, which
held up comparatively well. Moradigaravand et al. [7] had already shown that population
structure *alone* reaches 0.79 accuracy in *E. coli*, which is the sharpest published statement
that a high headline accuracy need not demonstrate mechanism learning. Hicks et al. [27]
examined the parameters governing WGS-AST reliability, and broader surveys of the task have
mapped the methods and their reported performance [39,40]. **We are not reporting that
leakage exists, and any reading of this paper as doing so would be mistaken.**

What has not been done is the comparison this paper makes: **placing the splitting protocol
against the other construction choices on a common scale**, under a design that holds the
genome set fixed so that an effect is attributable to one decision. Hu et al. vary the split
and compare *methods*; we hold the method constant and compare *decisions*. Knowing that
leakage-aware splitting costs accuracy does not tell a reader whether it costs more than a
breakpoint-standard difference or an admission rule, and that is the question a reader facing
two incomparable published figures actually has. Our answer — splitting dominates, by roughly
an order of magnitude over the Intermediate rule — is the contribution.

Second, and following from the first, **we test whether the splitting penalty is constant
across the other construction choices** (Section 3.8). A reader told that leakage costs 0.12
cannot act on it without knowing whether that figure survives their own admission rule and
their own handling of Intermediate isolates. It largely does: the penalty varies by under a
tenth of its size across five admission levels and by about an eighth across Intermediate
rules. That is what makes a common scale legitimate rather than merely convenient, and it
converts a known phenomenon into transferable advice. We are not aware of a prior study that
reports it.

Third, **we show what the penalty is made of rather than only how large it is**. The
explanation offered for leakage in this literature — that models recognise population
structure instead of resistance — is widely stated and, as far as we can find, not directly
demonstrated within a single cohort. Section 3.11 demonstrates it constructively in *E. coli*: causal
resistance determinants carry a penalty of 0.0005 where the accessory
genome carries 0.1683, and a capacity-matched control of
13 randomly drawn genes carries 0.1492,
ruling out the feature count as the cause. Those random features reach
0.6779 under a random split and 0.5287 under a
study-aware one; the whole of their apparent skill was the submitting laboratory. Moradigaravand et al.
[7] showed that population structure alone predicts well; the complementary
statement — that removing it from the features removes the penalty while *improving*
accuracy — is the one we have not seen made.

Running the same comparison, and the same control, across
4 cohorts supplies the condition under which it holds, which
is the more useful half. The mutations reduce the penalty in
3 cohorts and remove it in 1,
and in *N. gonorrhoeae* do nothing
(0.3587 with genes,
0.3802 with mutations). The control is the stricter test and it passes
in *E. coli* only: in *S. aureus* the matched draws carry
0.1090 against
0.1203 for the mutations, so there the
mutations behave like any small feature set. We state the dissociation as demonstrated in
*E. coli* and not established in general, because a reader who took the *E. coli* row alone
would draw a conclusion the rest of the table does not support.

A fourth claim concerns the units the effect is reported in. The leakage literature reports it
as a drop in a classification metric, which leaves the reader to guess what the drop costs.
Section 3.9 converts it into coverage under an error budget: the share of a caseload a model
could clear early. Expressed that way the effect is 10.07 percentage points of caseload at a
3% released-error budget, and the measurement also exposes something a metric gap conceals —
that for 19 of 42 cohort-models the releasable subset is empty under either protocol, so the
gap exists only where rule-out is feasible at all. We are not aware of a prior study of
construction effects in this field that reports a deployment-relevant operating point, with
thresholds selected out of sample, rather than a metric difference. This analysis is
exploratory and was added after pre-registration.

A smaller methodological point, which we do not claim as novel given [26]'s use of ResFinder
across regimes, is worth stating as a practice: scoring an **untrained incumbent alongside the
models under every regime** costs nothing, and its invariance confirms that the evaluation set
is unchanged, so a drop in the trained models cannot be attributed to a differently composed
test set. The contrast between a model that loses 0.12 and a catalogue that loses nothing is
more interpretable than either number alone.

### 4.3 These models are not clinically usable

Nothing in this section should be read as suggesting otherwise, and we would rather say so
in a heading than in a caveat a reader can skip.

Very major error — a resistant isolate reported susceptible — runs between 0.24 and 0.46
across every model and regime here. Roughly a quarter to a half of resistant isolates would be
called susceptible. Regulatory expectations for a susceptibility testing device are in the low
single digits. **Nothing in this study is a candidate for clinical use**, and a balanced
accuracy of 0.79 under a random split should not be read as approaching one.

This is partly a property of the feature set, which encodes gene presence and absence and so
cannot represent the point mutations that drive fluoroquinolone and rifampicin resistance.
**That explanation is no longer a conjecture.** Section 3.11 adds QRDR substitutions for the
ciprofloxacin cohorts and, in *E. coli*, very major error
under study-aware splitting falls from 0.0993 on gene features to
0.0375 with the mutations included
(0.0361 for the best single model), with balanced accuracy at
0.9726.

That is a large improvement and it does not change this section's conclusion, which is worth
being exact about. A very major error of 0.0375 remains above the
low-single-digit expectation for a susceptibility testing device, it is one organism and one
drug, and it is calibrated and evaluated within the same archive. The honest statement is
that the pessimism reported here is partly an artefact of the representation and partly
real, that Section 3.11 separates the two for one cohort, and that even the better number is
not a clinical result. It is also a property of the task as posed on archive data. We report the absolute level plainly
because a reader who takes only the relative findings away could still leave with an inflated
sense of how well the underlying problem is solved.

Section 3.9 does not overturn this and should not be read as a route around it. Allowing the
model to abstain does identify subsets it calls reliably — under study-aware splitting the
released error rate holds at 0.0067 against a 3% budget — but three facts bound what that
means. In 19 of 42 cohort-models no releasable subset exists at all. Where one does, it covers
a mean of 14.88% of isolates, so the overwhelming majority of the caseload still requires
culture. And the very major error among the released, 0.0666, remains above device-regulatory
expectations even though the released error rate is far below the budget, because resistant
isolates are the minority: a small absolute number of missed resistant isolates is a small
share of everything released and a much larger share of everything resistant. Section 3.9 is
offered as a way of expressing the leakage effect in units a laboratory can plan with, and as
an upper bound on what retrospective archive data can support. It is not a validated triage
rule, and nothing here has been evaluated prospectively.

### 4.4 Recommendations

For authors: report the admission rule, the breakpoint standard **and its version**, the
Intermediate rule, and the splitting protocol alongside any accuracy figure. None costs more
than a sentence, and without them a number cannot be compared with another. The precedent for
this kind of checklist is established in clinical prediction modelling, where reporting
guidance is now explicit about the development-and-validation decisions a reader needs
[41]; the items above are the genotype-to-phenotype equivalents, and they are not
currently covered. Where a comparison
crosses labelling conventions, check whether the label spaces match before reporting a
class-averaged metric; where they do not, report an error rate defined on S and R alone.

For reviewers and readers: treat an accuracy figure from a random split on archive-derived
labels as an upper bound. Ask what the untrained incumbent scores on the same cohort.

For archive maintainers: the evidence field that separates laboratory results from
computational predictions is load-bearing, and 91.18% of the susceptibility records here are
predictions. Metadata quality in biomedical repositories is known to be uneven
[42] and the expectation that archived records carry machine-usable provenance
is now standard [43]; the evidence field is a case where the archive already provides what
is needed and a dataset builder has to choose to use it. A dataset built without that filter is substantially a model trained on another
model's output.

### 4.5 A note on our own transparency

This paper argues that undisclosed construction choices make results incomparable, and it is
submitted from a private repository with derived data available on request. That is a real
tension and we state it rather than pass over it. The pre-registration, the deviation log
recording all twelve departures from it, the accession lists, and the code required to
reproduce every number accompany the submission; the number-traceability check reported in
Section 2.9 was run against the final text. A reader who cannot access the repository can
still check every figure in this paper against the files that generated it.

### 4.6 Limitations

These are stated here rather than deferred, because they are known now and do not depend on
the results.

**The selective-prediction analysis is exploratory and narrow.** It was not pre-registered
(deviation D-013), it was run at a single admission rule, labelling convention and
Intermediate rule rather than across the factorial grid, and it rests on 811 of 900 attempted
cells. Its thresholds are chosen out of sample, but out of sample within the same archive: the
calibration and evaluation halves come from the same pooled out-of-fold predictions, so the
figures estimate what this data supports, not what a laboratory would obtain prospectively on
its own isolates. No prospective evaluation has been performed and none of these operating
points is a validated triage rule.

**The rule-out coverage figures are unstable across cohorts.** The means conceal a bimodal
distribution: 19 of 42 cohort-models release nothing at all, and some of the remainder release
most of the caseload. A mean coverage of 14.88% does not describe a typical cohort, and a
laboratory could not infer its own achievable coverage from it. The per-cohort values are
released in `results/selective_prediction.json`.

**The regime ordering for rule-out coverage is not monotone.** Temporal splitting exceeds
study-aware splitting at the 1% error budget, which we report in Section 3.9 without an
explanation we are confident in.

**The feature set is gene presence and absence** everywhere except Section 3.11. It cannot
encode resistance-conferring point mutations. Absolute error rates are therefore pessimistic,
and this paper's claims are restricted to the *relative* effect of construction choices, which
the feature set cannot bias because it is held constant across them. Section 3.11 quantifies
how pessimistic for one case: thirteen QRDR features raise study-aware balanced accuracy in
*E. coli* ciprofloxacin from 0.6803 to 0.9667, so the
main grid's absolute figures are a floor set by the representation rather than the
achievable level. Where resistance is carried by acquired genes rather than point mutations,
no separation between mechanism and population structure is available at all.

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

**The admission rule discards sound data.** Preferring the testing-method field over the
measurement-unit field removes 6,502 records that adjudication on their values identifies as
genuine MICs whose method field is mislabelled. The rule is conservative — it never admits an
inverted label — but it is not correct, and those records are absent from every cohort here.
Re-admitting them would require re-running the full grid and has not been done.

**Our absolute performance is below the published state of the art, and the comparison is
stated rather than avoided.** Across 57 cohort–model cells with every regime defined, 54.4%
reach macro-F1 ≥ 0.8 under random splitting, falling to 42.1% under lineage-aware and 15.8%
under study-aware splitting. Hu et al. [26] report 81% under random splitting, 60% under
homology-aware and 50% under phylogeny-aware folds. The *direction* agrees; the *level* does
not, and ours is lower. Three reasons account for it: our features are gene presence and
absence only, so point-mutation resistance cannot be represented at all; no hyperparameter
search was run; and our cohorts were selected for breakpoint coverage rather than for
predictability. These are different cohorts and different split definitions, so the figures
are not directly comparable and no equivalence is claimed. The paper's results concern
relative effects measured with the model held constant, which do not require matching
published accuracy — but a reader should know that the models underlying those relative
effects are not competitive predictors.

**Four of eight pre-registered baselines were not attempted**, including a pretrained genomic
language model, for want of compute. The comparison among the five that were run is therefore
narrower than planned, and no claim is made about how a sequence-model baseline would place.

**Model settings were fixed a priori and not tuned.** No hyperparameter search was performed
for any model family. The paper's claims concern the effect of construction choices, which is
measured with the model held constant, but the rankings *among* model families that appear in
the tables should not be read as a comparison of those families.

**Cohorts are not independent.** Several antibiotics within a species draw on overlapping
genome sets. The cohort-level tests are reported with that caveat and re-tested with the
species as the unit of analysis in Section 3.6; the effect survives, but any cohort-level
*p*-value here should be read as anticonservative.

**Temporal splitting evaluates less of each cohort.** Forward-chaining never tests the earliest
block, so temporal figures rest on 44.8% of a cohort against 99.5% for the other regimes, and
are not interchangeable with them.

**The effect of splitting is strongly heterogeneous across species**, from +0.004 to +0.298
balanced accuracy. The reported averages should not be treated as a constant correction to
apply to published figures.

## 5 Data and code availability

The analysis uses only public data. Accession lists sufficient to reconstruct the cohort, and
all code required to reproduce every figure and table, are included with the submission.
Derived data will be made available on request.

## Author contributions

<!-- AUTHORS: CONFIRM OR CORRECT THIS BEFORE SUBMISSION. Frontiers requires a
CRediT statement that every named author has agreed to. It is written here in
the form the journal expects; the division of labour below is the one the
submitting author must verify, not one this document can establish. -->

**BTPN:** conceptualization, methodology, software, formal analysis, investigation, data
curation, visualization, writing — original draft. **LSC:** methodology, validation,
investigation, writing — review and editing. **KAR:** software, validation, data curation,
writing — review and editing. **RK:** conceptualization, methodology, supervision, project
administration, writing — review and editing. All authors contributed to the article and
approved the submitted version.

## Funding

<!-- AUTHORS: CONFIRM. The statement below declares no external funding, which is the
correct wording only if no grant supported this work. -->

The authors declare that no financial support was received for the research, authorship, or
publication of this article.

## Conflict of interest

The authors declare that the research was conducted in the absence of any commercial or
financial relationships that could be construed as a potential conflict of interest.

## Figure captions

**Figure 1. The four construction axes on a common scale.** Mean spread in very major error
within each axis, measured with the genome set held fixed and every other axis pinned: split
regime 0.2722 across 16 paired cells, labelling convention 0.1126 across 48, cohort admission
rule 0.0735 across 340. Panels are ordered as in the text. Drawn from
`results/tables/e2_label_effect.csv` and `e3_cohort_effect.csv`.
*File:* `figure_1_decomposition.png` / `.pdf`.

**Figure 2. The labelling conventions do not share a label space.** Four conventions across four
split regimes, 48 paired cells. The number of classes present differs between conventions — two
where EUCAST has withdrawn the Intermediate category, three otherwise — so a class-averaged
metric compares chance levels of 1/2 and 1/3 as well as methods. This is the reason the
cross-convention comparison in Section 3.3 is reported as an error-type decomposition rather
than as balanced accuracy. Drawn from `results/tables/e2_label_effect.csv`.
*File:* `figure_2_metric_trap.png` / `.pdf`.

**Figure 3. Handling of Intermediate isolates.** Four rules across 224 paired cells from
`results/tables/e4_intermediate.csv`. Note that `exclude` does not run on the same genomes as
the two merge rules: it removes the Intermediate isolates, which are those nearest the
breakpoint, and is flattered by their absence (Section 3.5). The comparison on identical
genomes is `merge_to_r` against `merge_to_s`.
*File:* `figure_3_intermediate.png` / `.pdf`.

**Figure 4. The splitting effect, with an untrained control.** Balanced accuracy for three
trained models and the untrained resistance-gene catalogue across four split regimes, paired
across the 93 cohorts in which every regime is defined. The catalogue is drawn with a heavier
line: it does not train, so it cannot carry population structure from a training fold into a
test fold, and its score is bit-identical under random, lineage and study splitting —
confirming that the pooled evaluation set is the same genomes in each of those columns. Every
series is labelled directly; no identity is carried by colour alone. The temporal column rests
on 44.8% of each cohort because forward-chaining never tests the earliest block. Drawn from
`results/paired_regime_analysis.json`.
*File:* `figure_4_leakage.png` / `.pdf`.

**Figure 5. What could be automated, and what a random split would have promised.** Panel A
pairs each cohort-model: the share of isolates a rule-out model could release early under a
random split (x) against the share under study-aware splitting (y), at a 3% error among
released results, thresholds selected on held-out calibration halves. Nineteen cohort-models
sit at the origin — nothing can be released safely under either protocol — and of the 23 where
rule-out is feasible, 20 fall below the identity line and 3 above it. Panel B gives mean
coverage across all four split regimes at three accepted error rates, restricted to the 36
cohort-models evaluated under every regime, so that the comparison is paired rather than
marginal (Section 3.8). The regimes are ordered by how much leakage they remove, so one hue in
graded lightness carries the ordering. The ordering is not monotone: temporal exceeds
study-aware at the 1% budget, as the panel notes. Drawn from
`results/selective_prediction.json`.
*File:* `figure_selective.png` / `.pdf`.

**Figure 6. Mechanism features against the accessory genome.** *Escherichia coli* /
ciprofloxacin, 2,734 genomes, 36.0% resistant. **(A)** Balanced accuracy under random and
study-aware splitting for four feature sets, averaged over four models and five seeds. The
gap, not the height, is the point: wide for gene presence/absence, and just as wide for a
capacity-matched control of accessory genes drawn at random, but absent for the 13 mechanism
features. **(B)** The model-free check — the proportion of isolates the laboratory called
resistant, by the number of QRDR substitutions the genome carries. A flat line here would
mean the residue calls were wrong. Drawn from `results/qrdr_experiment.json`,
`results/capacity_matched_control.json` and `results/qrdr_validation.json` by
`scripts/make_figures.py`.
*File:* `figure_qrdr.png` / `.pdf`.

**Figure 7. The mechanism-feature result does not hold everywhere, and where it fails is
informative.** Each arrow runs from the leakage penalty carried by gene presence/absence
(open circle) to the penalty carried by QRDR substitutions (filled) in the same cohort,
under identical folds, models and seeds; the penalty is balanced accuracy lost when whole
submitting laboratories are held out rather than split across. Arrows point left where the
mechanism features reduce it, which happens in
3 of 4 cohorts, and the reduction is
near-total only in *E. coli* (0.1683
to 0.0005). In
*Neisseria gonorrhoeae* the arrow points right: the penalty is
0.3587 with genes and 0.3802 with the mutations.
*N. gonorrhoeae* is strongly clonal and its resistant lineages have disseminated, so there
the QRDR genotype is close to a clone label and substituting it for the accessory genome
does not remove population structure from the features. Direction is carried by the
arrowhead as well as by colour. The grey tick on each row is the capacity-matched control:
that cohort's own realised QRDR feature count, drawn at random from its accessory genome and
causally meaningless. An arrow that lands on its tick has not shown that meaning matters,
only that few features do. In *E. coli* the mutations land far left of the tick
(0.1492); in *S. aureus* they land on it
(0.1090 against 0.1203); in *N. gonorrhoeae* the tick, the open
circle and the filled circle coincide (0.3551, 0.3587, 0.3802),
which is what clonality looks like. The *P. aeruginosa* control is degenerate and is
labelled as such. The two cohorts excluded for class imbalance
(*K. pneumoniae* at 98.6% and *S. enterica* at 3.8% resistant) are not shown. Drawn from
`results/qrdr_experiment.json` by `scripts/make_figures.py`.
*File:* `figure_qrdr_cohorts.png` / `.pdf`.

All five figures are regenerated by `scripts/make_figures.py`, which writes
`results/figures/figure_provenance.json` recording the source table and paired-cell count behind
every panel.

## References

Every entry below was resolved from its title to a DOI by machine, against Europe PMC or CrossRef; the retrieval route for each is recorded in `data/reference/bibliography.json` and `results/benchmark/references_resolved.json`. No identifier is inferred from a title, and no entry appears here that is not cited in the text above: the reference list is generated from the citations rather than maintained alongside them.

1. Bortolaia V, Kaas RS, Ruppe E, Roberts MC, Schwarz S, Cattoir V, et al. ResFinder 4.0 for predictions of phenotypes from genotypes. *The Journal of antimicrobial chemotherapy*. 2020;75:3491-3500. doi:10.1093/jac/dkaa345
2. Alcock BP, Raphenya AR, Lau TTY, Tsang KK, Bouchard M, Edalatmand A, et al. CARD 2020: antibiotic resistome surveillance with the comprehensive antibiotic resistance database. *Nucleic acids research*. 2020;48:D517-D525. doi:10.1093/nar/gkz935
3. Feldgarden M, Brover V, Gonzalez-Escalona N, Frye JG, Haendiges J, Haft DH, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. *Scientific reports*. 2021;11:12728. doi:10.1038/s41598-021-91456-0
4. Lam MMC, Wick RR, Watts SC, Cerdeira LT, Wyres KL, Holt KE. A genomic surveillance framework and genotyping tool for Klebsiella pneumoniae and its related species complex. *Nature communications*. 2021;12:4188. doi:10.1038/s41467-021-24448-3
5. Zankari E, Allesøe R, Joensen KG, Cavaco LM, Lund O, Aarestrup FM. PointFinder: a novel web tool for WGS-based detection of antimicrobial resistance associated with chromosomal point mutations in bacterial pathogens. *The Journal of antimicrobial chemotherapy*. 2017;72:2764-2768. doi:10.1093/jac/dkx217
6. Davis JJ, Boisvert S, Brettin T, Kenyon RW, Mao C, Olson R, et al. Antimicrobial Resistance Prediction in PATRIC and RAST. *Scientific reports*. 2016;6:27930. doi:10.1038/srep27930
7. Moradigaravand D, Palm M, Farewell A, Mustonen V, Warringer J, Parts L. Prediction of antibiotic resistance in *Escherichia coli* from large-scale pan-genome data. *PLOS Computational Biology*. 2018;14(12):e1006258. doi:10.1371/journal.pcbi.1006258
8. Mahé P, Tournoud M. Predicting bacterial resistance from whole-genome sequences using k-mers and stability selection. *BMC bioinformatics*. 2018;19:383. doi:10.1186/s12859-018-2403-z
9. Jaillard M, Palmieri M, van Belkum A, Mahé P. Interpreting *k*-mer-based signatures for antibiotic resistance prediction. *GigaScience*. 2020;9(10). doi:10.1093/gigascience/giaa110
10. Kavvas ES, Catoiu E, Mih N, Yurkovich JT, Seif Y, Dillon N, et al. Machine learning and structural analysis of Mycobacterium tuberculosis pan-genome identifies genetic signatures of antibiotic resistance. *Nature communications*. 2018;9:4306. doi:10.1038/s41467-018-06634-y
11. Drouin A, Letarte G, Raymond F, Marchand M, Corbeil J, Laviolette F. Interpretable genotype-to-phenotype classifiers with performance guarantees. *Scientific reports*. 2019;9:4071. doi:10.1038/s41598-019-40561-2
12. Nguyen M, Brettin T, Long SW, Musser JM, Olsen RJ, Olson R, et al. Developing an in silico minimum inhibitory concentration panel test for Klebsiella pneumoniae. *Scientific reports*. 2018;8:421. doi:10.1038/s41598-017-18972-w
13. Nguyen M, Long SW, McDermott PF, Olsen RJ, Olson R, Stevens RL, et al. Using Machine Learning To Predict Antimicrobial MICs and Associated Genomic Features for Nontyphoidal <i>Salmonella</i>. *Journal of clinical microbiology*. 2019;57:e01260-18. doi:10.1128/jcm.01260-18
14. Bradley P, Gordon NC, Walker TM, Dunn L, Heys S, Huang B, et al. Rapid antibiotic-resistance predictions from genome sequence data for Staphylococcus aureus and Mycobacterium tuberculosis. *Nature communications*. 2015;6:10063. doi:10.1038/ncomms10063
15. Hunt M, Bradley P, Lapierre SG, Heys S, Thomsit M, Hall MB, et al. Antibiotic resistance prediction for *Mycobacterium tuberculosis* from genome sequence data with Mykrobe. *Wellcome open research*. 2019;4:191. doi:10.12688/wellcomeopenres.15603.1
16. Pesesky MW, Hussain T, Wallace M, Patel S, Andleeb S, Burnham CD, et al. Evaluation of Machine Learning and Rules-Based Approaches for Predicting Antimicrobial Resistance Profiles in Gram-negative Bacilli from Whole Genome Sequence Data. *Frontiers in microbiology*. 2016;7:1887. doi:10.3389/fmicb.2016.01887
17. Stoesser N, Batty EM, Eyre DW, Morgan M, Wyllie DH, Del Ojo Elias C, et al. Predicting antimicrobial susceptibilities for Escherichia coli and Klebsiella pneumoniae isolates using whole genomic sequence data. *The Journal of antimicrobial chemotherapy*. 2013;68:2234-2244. doi:10.1093/jac/dkt180
18. Wan F, Tong W, Wu W, Liu J, Huang H, Zhang P, et al. Utilizing whole genome sequencing data for machine learning driven prediction of antibiotic resistance. *Frontiers in Microbiology*. 2026;17. doi:10.3389/fmicb.2026.1842717
19. Whalen S, Schreiber J, Noble WS, Pollard KS. Navigating the pitfalls of applying machine learning in genomics. *Nature reviews. Genetics*. 2022;23:169-181. doi:10.1038/s41576-021-00434-9
20. Kaufman S, Rosset S, Perlich C, Stitelman O. Leakage in data mining: formulation, detection, and avoidance. *ACM Transactions on Knowledge Discovery from Data*. 2012;6(4):1–21. doi:10.1145/2020408.2020496
21. Lees JA, Galardini M, Bentley SD, Weiser JN, Corander J. pyseer: a comprehensive tool for microbial pangenome-wide association studies. *Bioinformatics (Oxford, England)*. 2018;34:4310-4312. doi:10.1093/bioinformatics/bty539
22. Earle SG, Wu CH, Charlesworth J, Stoesser N, Gordon NC, Walker TM, et al. Identifying lineage effects when controlling for population structure improves power in bacterial association studies. *Nature microbiology*. 2016;1:16041. doi:10.1038/nmicrobiol.2016.41
23. Collins C, Didelot X. Population structure and relatedness for genome-wide association studies. In: *Methods in Molecular Biology*. 2022;2493:189–197. doi:10.1007/978-1-0716-2237-7_12
24. Croucher NJ, Page AJ, Connor TR, Delaney AJ, Keane JA, Bentley SD, et al. Rapid phylogenetic analysis of large samples of recombinant bacterial whole genome sequences using Gubbins. *Nucleic acids research*. 2015;43:e15. doi:10.1093/nar/gku1196
25. Jolley KA, Bray JE, Maiden MCJ. Open-access bacterial population genomics: BIGSdb software, the PubMLST.org website and their applications. *Wellcome open research*. 2018;3:124. doi:10.12688/wellcomeopenres.14826.1
26. Hu K, Meyer F, Deng Z, Asgari E, Kuo T, Münch PC, et al. Assessing computational predictions of antimicrobial resistance phenotypes from microbial genomes. *Briefings in Bioinformatics*. 2024;25(3). doi:10.1093/bib/bbae206
27. Hicks AL, Wheeler N, Sánchez-Busó L, Rakeman JL, Harris SR, Grad YH. Evaluation of parameters affecting performance and reliability of machine learning-based antibiotic susceptibility testing from whole genome sequencing data. *PLOS Computational Biology*. 2019;15(9):e1007349. doi:10.1371/journal.pcbi.1007349
28. Doyle RM, O'Sullivan DM, Aller SD, Bruchmann S, Clark T, Coello Pelegrin A, et al. Discordant bioinformatic predictions of antimicrobial resistance from whole-genome sequencing data of bacterial isolates: an inter-laboratory study. *Microbial genomics*. 2020;6. doi:10.1099/mgen.0.000335
29. Verschuuren T, Bosch T, Mascaro V, Willems R, Kluytmans J. External validation of WGS-based antimicrobial susceptibility prediction tools, KOVER-AMR and ResFinder 4.1. *Clinical Microbiology and Infection*. 2022;28(11):1465–1470. doi:10.1016/j.cmi.2022.05.024
30. Lüftinger L, Májek P, Beisken S, Rattei T, Posch AE. Learning from limited data: towards best practice techniques for antimicrobial resistance prediction from whole genome sequencing data. *Frontiers in Cellular and Infection Microbiology*. 2021;11:610348. doi:10.3389/fcimb.2021.610348
31. Cusack TP, Ashley EA, Ling CL, Rattanavong S, Roberts T, Turner P, et al. Impact of CLSI and EUCAST breakpoint discrepancies on reporting of antimicrobial susceptibility and AMR surveillance. *Clinical microbiology and infection : the official publication of the European Society of Clinical Microbiology and Infectious Diseases*. 2019;25:910-911. doi:10.1016/j.cmi.2019.03.007
32. Olson RD, Assaf R, Brettin T, Conrad N, Cucinell C, Davis JJ, et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC): a resource combining PATRIC, IRD and ViPR. *Nucleic acids research*. 2023;51:D678-D689. doi:10.1093/nar/gkac1003
33. VanOeffelen M, Nguyen M, Aytan-Aktug D, Brettin T, Dietrich EM, Kenyon RW, et al. A genomic data resource for predicting antimicrobial resistance from laboratory-derived antimicrobial susceptibility phenotypes. *Briefings in bioinformatics*. 2021;22:bbab313. doi:10.1093/bib/bbab313
34. Wilcoxon F. Individual comparisons by ranking methods. *Biometrics Bulletin*. 1945;1(6):80–83. doi:10.2307/3001968
35. Christodoulou E, Ma J, Collins GS, Steyerberg EW, Verbakel JY, Van Calster B. A systematic review shows no performance benefit of machine learning over logistic regression for clinical prediction models. *Journal of clinical epidemiology*. 2019;110:12-22. doi:10.1016/j.jclinepi.2019.02.004
36. Chow CK. On optimum recognition error and reject tradeoff. *IEEE Transactions on Information Theory*. 1970;16(1):41–46. doi:10.1109/tit.1970.1054406
37. Varma S, Simon R. Bias in error estimation when using cross-validation for model selection. *BMC bioinformatics*. 2006;7:91. doi:10.1186/1471-2105-7-91
38. Krstajic D, Buturovic LJ, Leahy DE, Thomas S. Cross-validation pitfalls when selecting and assessing regression and classification models. *Journal of cheminformatics*. 2014;6:10. doi:10.1186/1758-2946-6-10
39. Su M, Satola SW, Read TD. Genome-based prediction of bacterial antibiotic resistance. *Journal of Clinical Microbiology*. 2019;57(3). doi:10.1128/jcm.01405-18
40. Ren Y, Chakraborty T, Doijad S, Falgenhauer L, Falgenhauer J, Goesmann A, et al. Prediction of antimicrobial resistance based on whole-genome sequencing and machine learning. *Bioinformatics*. 2022;38(2):325–334. doi:10.1093/bioinformatics/btab681
41. Collins GS, Reitsma JB, Altman DG, Moons KG. Transparent reporting of a multivariable prediction model for individual prognosis or diagnosis (TRIPOD): the TRIPOD statement. *British journal of cancer*. 2015;112:251-259. doi:10.1038/bjc.2014.639
42. Gonçalves RS, Musen MA. The variable quality of metadata about biological samples used in biomedical experiments. *Scientific data*. 2019;6:190021. doi:10.1038/sdata.2019.21
43. Wilkinson MD, Dumontier M, Aalbersberg IJ, Appleton G, Axton M, Baak A, et al. The FAIR Guiding Principles for scientific data management and stewardship. *Scientific Data*. 2016;3:160018. doi:10.1038/sdata.2016.18
