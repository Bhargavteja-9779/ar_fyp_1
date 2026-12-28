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

<!-- WRITTEN LAST. An abstract is a summary of results; it cannot be drafted
     before the results exist without inviting the writer to aim the experiments
     at a sentence already on the page. -->

*To be written once Section 3 is complete.*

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
re-derives a label. The obvious way to enforce this is to require `measurement_unit = "mg/L"`.
That filter is not sufficient, and the reason is a property of the archive rather than of our
pipeline. Of the 207,394 laboratory-evidence records declaring the unit mg/L, 28,960 (13.96%)
name a method that cannot produce an MIC: 28,728 name disc diffusion and 232 name the string
`measurement_unit_mm`, which states the true unit outright while the unit field contradicts
it. The method field and the unit field disagree, and the unit field is the one that is
wrong.

Three independent signatures establish this, and all are reported from the full disputed
block rather than from inspection of selected records. First, the distribution of values is
that of a zone diameter and not of a concentration: 81.69% are integers, whereas MICs are
read on a doubling dilution series whose steps are mostly not integers. Second, the modal
value is exactly 6 at 7.68% of the block, and 6 mm is the diameter of the antibiotic disc
itself, which is the reading recorded for an isolate that produces no zone of inhibition;
there is no reading of 6 mg/L that would be modal across unrelated antibiotics. Third, taking
ciprofloxacin as a worked example, records in the disputed block have a median value of 31
(interquartile range 6 to 34, maximum 45) while records from genuine MIC methods have a
median of 2 (interquartile range 0.03 to 4). These are not two noisy measurements of the same
quantity.

The consequence is not noise but sign inversion. CLSI M100 ED36:2026 places ciprofloxacin at
S ≤ 0.25 and R ≥ 1 mg/L. Read as an MIC, a value of 31 is categorised Resistant with wide
margin; read correctly, a 31 mm zone of inhibition is a susceptible isolate. Every record in
this block that is admitted on the strength of its unit field therefore enters training with
the opposite of its true label, and nothing in the archive flags it.

The archive's own schema documentation supports this reading rather than contradicting it,
which is worth stating because it means the disputed records are a population problem and not a
schema misunderstanding on our part. The public API documentation for the susceptibility
collection defines `measurement` as "Raw text representing MIC, disk diameter, PCR Ct, etc."
and `measurement_unit` as "µg/ml, mm, Ct, depending on measurement" — that is, zone diameters
in millimetres are an expected inhabitant of these fields. It further defines
`laboratory_typing_method` as "Disk diffusion, Broth microdilution, VITEK 2, etc.; supports
method-specific breakpoints", which makes the method field the one the schema intends to
determine which breakpoint table applies. The schema therefore anticipates exactly the
distinction we enforce; what it does not anticipate is records in which the two fields
disagree. We found no statement in the documentation we could retrieve acknowledging that
`measurement_unit` may contradict `laboratory_typing_method`, and we note the limits of that
search honestly: two further documentation pages returned HTTP 403 and could not be read, so
this is an absence of evidence in the retrievable documentation rather than a confirmed
absence of any such statement.

One further mismatch between documentation and data is recorded for completeness, because it
affects how much the documentation can be relied on. The API documentation lists the permitted
values of `evidence` as "Phenotype, Genotype, Literature, Comment". The values actually present
in the collection are `Laboratory Method` and `Computational Method`, which is what the
evidence filter of this study is written against. We follow the data.

We therefore admit a record only if its method is **not** on an explicit denylist of methods
that cannot have produced an MIC, and this check is applied *before* the unit check, because
the unit field is the untrustworthy one. Gradient diffusion (Etest) is deliberately absent
from the denylist: it is a diffusion method, but it reads a genuine MIC in mg/L, and
excluding it would discard valid data. The audit supporting this subsection is generated by
`scripts/method_unit_audit.py` and recorded in `results/method_unit_audit.json`.

We report this at length for two reasons. It materially changed our own study — the affected
records were concentrated in the largest cohorts, so an earlier version of this analysis was
contaminated at its most heavily weighted points and was discarded in full (Section 2.9) —
and it is invisible to the unit-based filter that a reader would most naturally write. A
pipeline that trusts the unit field of this archive silently inverts tens of thousands of
labels, and reports an accuracy figure without complaint.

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

<!-- EMPTY BY DESIGN. The grid is still running. Numbers enter here only from
     results/tables/, and each will be traceable to results/all_cells.jsonl. -->

*Pending completion of the experiment grid.*

### 3.1 What the archive contains
### 3.2 Concordance between deposited and re-derived labels
### 3.3 The label effect under the fixed-genome design
### 3.4 The cohort-admission effect
### 3.5 The Intermediate-rule effect
### 3.6 The splitting effect
### 3.7 Why balanced accuracy inverts the ranking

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
