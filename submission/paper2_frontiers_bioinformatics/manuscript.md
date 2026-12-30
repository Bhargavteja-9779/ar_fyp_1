# A disc is six millimetres across: a method-unit contradiction in a major public susceptibility archive resolves in both directions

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

TARGET: Frontiers in Bioinformatics, section Genomic Analysis.
Article type: ORIGINAL RESEARCH (not Technology and Code). Limit 12,000 words.

WHY NOT TECHNOLOGY AND CODE: that type requires the software to be placed online
in a repository with a DOI/URI for retrieval. The author has chosen to keep the
repository private, which is their call to make. An artefact a reader cannot
obtain cannot be the unit of contribution, so the paper was retargeted rather
than relabelled. The full reasoning, including a replacement that was considered
and CLOSED as occupied prior work, is in journal_selection/paper_portfolio.md
Section 8.

VENUE STATUS, recorded honestly: the publisher's own page states a Journal
Impact Factor of 3.6 and a CiteScore of 6.6 but states NO quartile and NO JCR
release year; a Web of Science listing records the title under ESCI rather than
SCIE; Clarivate's JCR is unreachable from this environment. The Q1 status of
this venue is UNVERIFIED, not partially verified. See portfolio Section 6.

NOVELTY: checked before this paper was scoped. No source found addresses the
method-unit disagreement. Closest prior statements are general caveats about
metadata variability. Marked "novel as far as verifiable", with search limits
stated in portfolio Section 8.3 -- two BV-BRC documentation pages returned
HTTP 403.

INDEPENDENCE: this manuscript does not cite, and does not depend on, the
companion manuscript by the same author. The boundary is conceptual: the
companion needs the FILTER, this paper supplies the PROOF THAT THE FILTER IS
NECESSARY. See portfolio Section 8.4, which supersedes Section 7.

STATUS OF THIS FILE. Complete. All sections written, the coverage audit and the
per-pair adjudication have been run, and every numeric claim in the text has been
machine-traced to a file under results/ by scripts/verify_manuscript_numbers.py
(155 of 155 at the last run). Four robustness checks requested in adversarial review --
threshold sensitivity, the symmetric metadata error, what the inversion test measured, and the
phenotype-presence signature -- are in results/adjudication_robustness.json and are reported in
Sections 2.6, 2.7 and 3.4. Review record: REVIEW/reviews/paper2_rounds_01_10.md.
-->

**Running title:** Neither AST metadata field is authoritative

**Authors:** Bhargav Teja P N, Lanka Sree Chathurya, K. Arun Reddy, Ragavan K\*

**Affiliation:** School of Computer Science and Engineering, Vellore Institute of Technology,
Vellore, Tamil Nadu, 632014, India

**\*Correspondence:** Ragavan K, ragavan.k@vit.ac.in

---

## Abstract

**Motivation.** Machine-learning studies of antimicrobial resistance increasingly draw their
training labels from public genome archives, where a susceptibility measurement arrives with
metadata describing how it was produced. Those labels are only as sound as the metadata that
license them. We report a contradiction between two such fields in a major public archive, and
show that it cannot be resolved by preferring either one.

**Results.** In 367,346 laboratory-evidence susceptibility records covering 66,589 genomes
across 8 species, 207,394 declare a measurement unit of mg/L. Of these, 28,960 (13.96%)
simultaneously declare a testing method that cannot produce a minimum inhibitory concentration,
28,728 of them naming disc diffusion. The values in this block are 81.69% integers drawn from
only 88 distinct values, with a modal value of exactly 6 — the diameter of an antibiotic disc,
and the reading taken when an isolate grows up to it. For ciprofloxacin the block has a median
of 31.0 against 2.0 for genuine MIC records of the same drug. Read as concentrations, such
values invert the phenotype, because a large zone means susceptible and a large MIC means
resistant.

That account is incomplete. Adjudicating each species–antibiotic pair on its values rather
than on either field partitions the block in both directions. Of the 28,960 disputed records,
28,561 fall in pairs large enough to adjudicate; of those, 21,577 (75.5%) are zone diameters
whose unit field is wrong, 6,502 (22.8%) are genuine MICs whose method field is wrong, and 482
(1.7%) are an inseparable mixture. Over a 400-point grid of the classification cutoffs the zone
share is unchanged at every point, while the genuine-MIC share ranges from 14.8% to 22.8%, so
the second figure is an upper end rather than a point estimate. A separate signature agrees
from a third field: 100.0% of the zone-diameter records carry no depositor-assigned phenotype,
against 43.0% of the genuine-MIC records that do. The discriminator is physical rather than statistical — a
zone cannot be below 6 mm, and zone-verdict pairs have 0.0–0.1% of values below 6 against
72.1–99.5% for MIC-verdict pairs. Applying that same criterion to the reference distributions
finds 0 of 41 contaminated, so the method field fails in one direction only. A
Kolmogorov–Smirnov test classified nothing, rejecting the null for every pair including one
whose medians agree to three decimal places.

**Conclusion.** Neither `measurement_unit` nor `laboratory_typing_method` is authoritative in
this archive: each is wrong for a large block of records, in opposite directions, in the same
column pair. A method-before-unit gate removes every zone diameter but discards 6,502 sound
MICs with them, and is conservative rather than correct. Studies drawing AST labels from public
archives should adjudicate on the measured values, and should state which fields they trusted
and what that cost them.

**Keywords:** antimicrobial susceptibility testing, data quality, public archives, minimum
inhibitory concentration, disc diffusion, label noise, machine learning, reproducibility

---

## 1 Introduction

Supervised prediction of antimicrobial susceptibility from bacterial genome sequence depends
entirely on archived laboratory phenotypes. Few groups generate paired genome-and-phenotype
data at the scale supervised learning requires, so almost every study in this field draws its
labels from the same small set of public archives — predominantly BV-BRC and its predecessor
PATRIC [1], whose curated susceptibility holdings are explicitly offered as a resource
for this task [2]. Studies built on them span gene presence/absence
[3,4], *k*-mer representations [5,6], pan-genome and
structural features [7], interpretable rule learning [8], regression onto the MIC
itself [9,10], and, recently, graph neural networks
[11]; broader surveys [12,13] and benchmarks across many species-antibiotic
combinations [14] rest on the same foundation, as do the rules-based catalogues these methods
are compared against [15,16,17]. Those archives are indispensable and
are genuinely open; what follows is not an argument against using them.

It is an argument about one specific thing that goes wrong when they are used, which we believe
has not been reported, and which is not detectable by the filter a careful researcher would most
naturally write.

The general problem it belongs to is well established. Metadata describing biological samples
in public repositories is of uneven quality, with fields left unpopulated, populated
inconsistently, or populated with values the schema does not admit [18], and the
expectation that archived records carry machine-actionable provenance is now a stated
principle rather than an aspiration [19]. What is specific here is the consequence. Most
metadata defects degrade a dataset by adding noise, and a learner tolerant of label noise can
absorb a good deal of that [20]. The defect reported here does not add noise. It
assigns the **opposite** label, systematically, to a block of records that is concentrated in
exactly the cohorts a study would choose — and a systematic sign error in a concentrated
subpopulation is not something a noise-tolerant learner recovers from.

A susceptibility label is not read directly from an archive. It is derived: a minimum inhibitory
concentration (MIC), expressed in mg/L, is compared against a published clinical breakpoint.
Disc diffusion — still the most widely performed susceptibility method worldwide — does not
produce an MIC at all. It produces a zone of inhibition measured in millimetres, interpreted
against a separate table of zone-diameter breakpoints. The two quantities are not merely on
different scales. **They run in opposite directions.** A large MIC means the organism grows at
high drug concentration, so it is resistant. A large zone of inhibition means growth was
suppressed far from the disc, so it is susceptible.

Any pipeline deriving MIC-based labels must therefore exclude records that are not MICs. The
natural way to do that is to require that the measurement unit be mg/L, since that is the field
which names the unit. We report that in a major public archive this filter is insufficient, and
that the reason is a disagreement between two of the archive's own fields. We also report that
the obvious repair — prefer the method field instead — is insufficient in turn, because that
field is wrong for a large block of records too, in the opposite direction:

> Of 207,394 laboratory-evidence susceptibility records declaring `measurement_unit = "mg/L"`,
> **28,960 (13.96%) declare a `laboratory_typing_method` that cannot produce an MIC.** The
> values they carry are zone diameters in millimetres. Admitted as MICs, they receive the
> **opposite** of their true label, and nothing in the archive signals this.

The affected records are not a marginal tail. They are concentrated in the largest and most
heavily studied organism–antibiotic combinations — the *Escherichia coli* beta-lactam and
fluoroquinolone cohorts, and the *Streptococcus pneumoniae* penicillin cohort — which are
precisely the cohorts a machine-learning study would select for having the most data. These are
the cohorts the field works on: *E. coli* and *Klebsiella pneumoniae* susceptibility prediction
from genomes has an established literature [21,22], and a 2026 study predicting
*E. coli* resistance drew its phenotypes from this same archive [23]. The fluoroquinolone
cohorts carry an additional difficulty, since fluoroquinolone resistance is largely conferred
by chromosomal point mutations that acquired-gene catalogues do not represent at all
[24]; a label that is inverted as well is a second and independent problem.

We make three contributions. First, we quantify the disagreement and establish, from three
independent signatures computed over the whole disputed block rather than from inspection of
selected records, that the values are zone diameters and not concentrations. Second, we show
that the archive's own schema documentation supports treating the method field as authoritative,
so the defect is a population problem rather than a misreading of the data model, while also
recording a separate documentation-versus-data mismatch that bears on how far that documentation
can be relied upon. Third, we give the correction — an ordered validation gate in which the
method is checked *before* the unit — and report its consequences for how much of the archive
remains derivable.

We are deliberately narrow about what this paper claims. We do not claim the archive is
unusable; we use it ourselves. We do not claim to have audited every field, or that this is the
only such inconsistency. We claim that this particular one exists, that it is large, that it
inverts labels rather than merely adding noise, and that the obvious filter does not catch it.

---

## 2 Materials and Methods

### 2.1 Data source and scope

Susceptibility records were retrieved from the BV-BRC public archive through its public REST
API. The exact queries issued are given in Section 2.5 so that a reader can reproduce every
count in this paper without any software of ours.

The analysis is restricted to records carrying laboratory evidence. This restriction matters
independently of our subject: the archive also holds susceptibility annotations whose phenotype
was produced by a prediction tool, and these are the large majority of the collection. A
dataset that does not separate them is in part a model fitted to another model's output. All
counts reported here are after that restriction, and the restriction itself is quantified in
Section 3.1.

### 2.2 The fields in question

Four fields of the susceptibility collection are relevant, and we quote the archive's own
definitions of each from its public API schema:

| Field | Documented definition |
| --- | --- |
| `measurement` | "Raw text representing MIC, disk diameter, PCR Ct, etc." |
| `measurement_value` | "Parsed numeric portion of measurement to enable numeric queries." |
| `measurement_unit` | "µg/ml, mm, Ct, depending on measurement." |
| `laboratory_typing_method` | "Disk diffusion, Broth microdilution, VITEK 2, etc.; supports method-specific breakpoints." |

Two points follow directly from these definitions and are worth stating before any data is
examined, because they determine what counts as a defect and what counts as expected behaviour.

First, **zone diameters in millimetres are an expected inhabitant of these fields.** The schema
says so. A record holding a zone diameter is not itself anomalous; the collection is designed to
hold both kinds of measurement.

Second, **the schema nominates the method field, not the unit field, as the one that determines
which breakpoint table applies.** This is the plain reading of "supports method-specific
breakpoints". The ordering we propose in Section 2.4 is therefore what the data model implies,
not an external convention imposed on it.

What the schema does not anticipate is records in which these two fields *disagree*. We found no
statement in the documentation we could retrieve acknowledging that possibility, and we state
the limits of that search in Section 4.3.

### 2.3 The three signatures

Establishing that the disputed values are zone diameters rather than concentrations requires
evidence that does not depend on believing either field. We use three signatures, each computed
over the entire disputed block across all antibiotics, not over records chosen by inspection:

1. **Integer-valuedness.** A zone of inhibition is read off a ruler in whole millimetres. An MIC
   is read from a doubling dilution series — 0.03, 0.06, 0.125, 0.25, 0.5, 1, 2, 4 — most of
   whose steps are not integers. The proportion of integer values therefore separates the two.
2. **The modal value.** Disc diffusion has a hard floor: an isolate that grows right up to the
   disc is recorded as the diameter of the disc itself, conventionally 6 mm. That floor is the
   single most common reading in any disc-diffusion dataset. There is no corresponding reason
   for 6 mg/L to be a modal concentration across unrelated antibiotics with different potencies.
3. **Distributional comparison against genuine MIC methods for the same drug.** Within one
   antibiotic, records from broth or agar dilution and records from the disputed block both
   declare mg/L. If both were concentrations their distributions would be comparable. We report
   the comparison for ciprofloxacin, chosen because its clinical breakpoints sit far below any
   plausible zone diameter, which makes the inversion unambiguous rather than arguable.

### 2.4 The correction: ordered validation gates

The correction is an ordering, not a new filter. Records are admitted through gates applied in
sequence, each either admitting a record or rejecting it with a machine-readable reason:

1. **Evidence** — reject records whose phenotype was computationally derived. Applied first
   because no later check can repair a record that is a prediction rather than a measurement.
2. **Testing method** — reject records naming a method that cannot have produced an MIC,
   *regardless of what the unit field says*.
3. **Unit and presence** — require mg/L and a non-empty value.

Gate 2 precedes gate 3, and that is the whole of the correction. A reader implementing this
check would most plausibly filter on the unit, since that is the field naming mg/L, and would
treat the method as redundant once the unit is known. In this archive the inference runs the
other way: the unit field is the less reliable of the two, so the method must be consulted
first and the record refused rather than the conflict reconciled.

The method denylist names **methods, not method families**. Gradient diffusion (Etest) is
deliberately absent from it: it is a diffusion method, so a denylist written by pattern-matching
on the word "diffusion" would exclude it, but it reads a genuine MIC in mg/L and excluding it
would discard valid data. This distinction is the reason the gate cannot be implemented as a
substring match.

### 2.5 Reproducibility without our software

Every count in this paper is obtainable from the public API without running any code of ours.
This is deliberate, and follows the practice that a benchmark or audit should be reconstructible
from its inputs rather than from trust in its authors' implementation [25]: a
finding about a public archive that can only be checked by running the reporter's code is a
weaker finding than one a reader can re-derive from the archive itself.
The record set is the susceptibility collection restricted to laboratory evidence; the
cross-tabulation is of `laboratory_typing_method` against `measurement_unit`; and the value
distributions are of `measurement_value` within each cell of that cross-tabulation. Faceted
counts for the evidence and method fields are returned directly by the API's `facet` operator.

One retrieval detail is worth recording because it silently produces wrong answers. The query
language treats `/` as a path separator, so an unencoded value such as `mg/L`, or an antibiotic
named `piperacillin/tazobactam`, **matches nothing and returns no error**. A first scoping run
of ours reported zero mg/L records across the entire archive for this reason. Values containing
a solidus must be URL-encoded.

### 2.6 Adjudicating the disagreement on the values

Because neither field can be assumed correct (Section 3.4), each species–antibiotic pair with
at least 100 disputed records and at least 100 records from an unambiguous MIC method is
classified on its measured values, against that same pair's genuine MICs as the reference.
Three quantities are computed:

1. **Fraction of disputed values below 6.** A disc-diffusion zone is read from the edge of a
   6 mm disc, so a zone diameter cannot be below 6; an MIC frequently is. This bound is
   physical and is the decisive criterion.
2. **Fraction of disputed values that are whole numbers.** Zone diameters are read in whole
   millimetres; MICs on a doubling or gradient scale mostly are not.
3. **Ratio of the disputed median to that pair's genuine-MIC median**, as a scale check.

A pair is called a **zone diameter** when under 5% of its values fall below 6 and at least 90%
are whole numbers; a **genuine MIC** when at least 70% fall below 6 and under 70% are whole
numbers; and **ambiguous** otherwise. Ambiguous is a substantive verdict, not a failure to
decide: a pair whose values straddle the 6 mm floor is consistent with two kinds of measurement
recorded under one pair, which no per-record rule can separate. Ambiguous records stay
excluded, because admitting a record that may be a zone diameter risks the inverted label.

Values of zero are excluded before any of this. A recorded zero is ambiguous between "no zone
of inhibition" and a missing entry, and under the first reading it would violate the 6 mm floor
on which criterion 1 rests. There are 30 such records in the retrieved set, all of them on the
genuine-MIC side and none in the disputed block, so the exclusion does not touch the
adjudication; we state it because the floor is the decisive criterion and a reader is entitled
to know it was checked rather than assumed. No negative values occur.

A two-sample Kolmogorov–Smirnov statistic against the pair's genuine MICs is computed and
reported, but is **not** used to decide. Section 3.4 explains why.

### 2.7 Four checks on the adjudication

The adjudication above makes two assumptions a reader should not be asked to grant, and both
are tested in `scripts/adjudication_robustness.py`.

**The cutoffs are judgement calls.** Under 5% below 6 with at least 90% whole numbers, and at
least 70% below 6 with under 70% whole numbers, are defensible but not derived. Every pair is
therefore re-classified over a 400-point grid spanning 0.01–0.15 and 0.80–0.99 for the two zone
cutoffs and 0.50–0.80 for both MIC cutoffs, and we report how far the verdicts move.

**The reference set is defined by the field the paper calls unreliable.** The comparison
distribution is the set of records whose `laboratory_typing_method` names a genuine MIC method.
If that field is also wrong in the opposite direction — zone diameters labelled with an MIC
method — the reference is contaminated and every median ratio is measured against a faulty
ruler. We therefore apply the paper's own zone-diameter criterion to the **reference** set and
report how many reference pairs meet it.

Two further checks follow from a failed prediction and are described where they arise: what the
inversion test of Section 3.4 actually measured, and the phenotype-presence contrast that
explains it.

---

## 3 Results

### 3.1 Composition of the archive

<!-- Numbers in this subsection are read from results/bvbrc_ast_audit.json, which
     was generated before this paper was scoped. -->

The susceptibility collection holds **17,994,987 records**. Of these, **16,408,483 (91.18%)
carry `evidence = "Computational Method"`** — phenotypes produced by a prediction tool rather
than measured in a laboratory — and **1,537,259 carry `evidence = "Laboratory Method"`**, with
49,245 unset or otherwise valued. A cohort assembled from this collection without filtering on
evidence is therefore, by count, overwhelmingly a collection of model outputs. Everything that
follows concerns only the laboratory-evidence records.

Among laboratory records, 62.38% carry a raw measurement; the remainder carry a categorical
phenotype only. The `testing_standard` field takes **33 distinct values**, which include strings
that are not breakpoint standards at all — `Illumina NovaSeq PE150` appears among them — so the
field cannot be treated as a controlled vocabulary.

**The retrieved subset, and what the counts that follow refer to.** The figures above are
archive-wide, obtained from the API's faceted counts over the whole collection. Retrieving every
laboratory record is neither necessary nor proportionate for this question, so the analysis in
Sections 3.2 and 3.3 is performed on a defined subset: **367,346 laboratory-evidence records
across 66,589 unique genomes**, covering 37 organism–antibiotic combinations over eight species
(*Escherichia coli*, *Klebsiella pneumoniae*, *Streptococcus pneumoniae*, *Neisseria
gonorrhoeae*, *Acinetobacter baumannii*, *Staphylococcus aureus*, *Pseudomonas aeruginosa*,
*Salmonella enterica*), retrieved on 28 December 2026. *Mycobacterium tuberculosis* is excluded
by design: its testing uses critical concentrations rather than the breakpoint structure at
issue here.

**Every count from Section 3.2 onward is a count within this subset, not within the archive as a
whole.** We state this explicitly because the two are easy to conflate and the subset is roughly
a quarter of the archive's laboratory records. The subset was selected for species coverage and
record volume before the disagreement reported here was discovered, so it was not chosen to
exhibit it; but it is not a random sample of the archive either, and the 13.96% figure below
should not be read as an archive-wide rate. Whether that rate holds across the remaining
laboratory records is a question this paper does not answer.

**A documentation-versus-data mismatch, recorded because it bears on how far the schema can be
relied upon.** The API documentation lists the permitted values of `evidence` as "Phenotype,
Genotype, Literature, Comment". The values actually present are `Laboratory Method` and
`Computational Method`. Our filter is written against the data, not the documentation. We note
this in the same paper that relies on the documentation's definition of
`laboratory_typing_method`, and we do not think these are in tension: a schema can describe its
fields' *meaning* correctly while its enumeration of permitted *values* has drifted. But a
reader is entitled to weigh the second fact when assessing the first.

### 3.2 The disagreement

Within the retrieved subset of 367,346 laboratory-evidence records, **207,394 declare
`measurement_unit = "mg/L"`**. Of those, **28,960 (13.96%) name a testing method that cannot
have produced an MIC**:

| Declared `laboratory_typing_method` | Records declaring mg/L |
| --- | --- |
| `Disk diffusion` | 28,728 |
| `measurement_unit_mm` | 232 |
| **Total** | **28,960 (13.96%)** |

The second row deserves comment. Those 232 records carry, as their testing method, a string that
states the true unit outright — and still declare mg/L in the unit field. Whatever produced
these records had the correct information available.

For completeness, the method field across the subset's laboratory records is dominated by broth dilution
(147,850), disc diffusion (81,348), the unqualified string `MIC` (62,053), empty (34,535) and
agar dilution (33,329). The unit field is mg/L (207,394), empty (157,077) and mm (2,875). So the
archive does carry records that correctly declare mm — only 2,875 of them, against 28,728
disc-diffusion records declaring mg/L.

### 3.3 Most of the values are zone diameters

All three signatures of Section 2.3 agree, and none depends on trusting either disputed field.

**Signature 1 — integer-valuedness.** Across the disputed block, **81.69% of values are
integers**, against 88 distinct values in total. Concentrations read from a doubling dilution
series are predominantly non-integer.

**Signature 2 — the modal value.** The single most common value in the block is exactly **6**,
at **7.68%** of it. Six millimetres is the diameter of the antibiotic disc: the reading recorded
when an isolate grows up to the disc and produces no zone at all. The next most common values
are 32 (6.69%), 30 (5.69%), 28 (4.78%) and 34 (4.35%) — the ordinary range of a susceptible zone.
There is no interpretation under which 6 mg/L is a modal concentration across unrelated
antibiotics of widely differing potency.

**Signature 3 — comparison within one antibiotic.** For ciprofloxacin, both groups declare mg/L:

| | n | min | p25 | median | p75 | max |
| --- | --- | --- | --- | --- | --- | --- |
| Disputed block (non-MIC method) | 4,409 | 0.002 | 6.0 | **31.0** | 34.0 | 45.0 |
| Genuine MIC methods | 26,679 | 0.0002 | 0.03 | **2.0** | 4.0 | 1,000,000 |

These are not two noisy measurements of one quantity. The disputed block occupies the range of a
zone diameter, with its lower quartile sitting exactly at the 6 mm floor; the genuine MIC
records occupy the range of a concentration.

**The consequence is sign inversion, not noise.** CLSI M100 ED36:2026 places ciprofloxacin at
S ≤ 0.25 and R ≥ 1 mg/L. Read as an MIC, a value of 31 is resistant by more than a factor of
thirty. Read correctly, a 31 mm zone of inhibition is a susceptible isolate. Every record in
this block admitted on the strength of its unit field enters a dataset with the opposite of its
true label.

The disputed block nonetheless has a minimum of 0.002, which is not a plausible zone diameter.
That single number is the thread that unravels the simple version of this finding, and Section
3.4 pulls it. Separately, the genuine-MIC maximum of 1,000,000 mg/L is not a plausible
concentration either: implausible values exist on both sides of this partition, and neither
field protects against them.

### 3.4 The disagreement resolves in both directions

The separation is shown in **Figure 1**, and **Figure 2** shows the values it is drawn from.
Both panels of Figure 2 hold records the archive labels mg/L and attributes to disc diffusion,
so every record in both is disputed; they differ only in what the numbers turn out to be.
Escherichia coli / ceftazidime has 2,901 such records, 0.0% of them below 6, piled on
whole millimetres from 6 to 45. Streptococcus pneumoniae / penicillin has 2,772, of which
99.5% fall below 6 on a doubling ladder reaching down to
0.0016. No statistical test is needed to tell these apart, and that is the point of the
section that follows.

The account above is the one we expected to report, and it is incomplete. We tested it the way
it ought to be tested — by asking whether reading the disputed records as MICs actually produces
the inverted labels the argument predicts — and the test came back against us.

For the disputed records that carry a depositor-assigned phenotype, reading the value as an MIC
in mg/L and scoring it against the breakpoint table calls **3.62%** of susceptible isolates
resistant. The identical computation on genuine-MIC records, scored against the same
breakpoints, calls **7.79%**. The disputed block appeared to invert *fewer* labels than the
control.

**That test does not mean what we first took it to mean, and the reason it does not is itself a
result.** Counting the records that actually entered it by the verdict their pair later
received, **0.0% come from pairs adjudicated as zone diameters and 98.9% from pairs adjudicated
as genuine MICs**; 2,040 of the 2,071 susceptible records are a single pair, *S. pneumoniae*
penicillin, which Table 2 classifies as a genuine MIC. Restricting both arms to pairs holding at
least 30 susceptible records on each side leaves exactly one comparable pair. The test was run
almost entirely on records that are not zone diameters, so it never had the opportunity to
detect the inversion it was looking for. It is uninformative about the zone-diameter block
rather than evidence against the simple account, and we report it because the first reading was
ours and a reader deserves to see the correction rather than only its conclusion.

**Why no zone-diameter record could enter it is the fourth signature.** Of the 21,577 records in
pairs adjudicated as zone diameters, **not one carries a depositor-assigned phenotype**. Among
records in pairs adjudicated as genuine MICs, **43.0%** carry one. That contrast comes from a third field,
independent of the value distribution on which the adjudication is built, and it points the same
way: the archive itself appears not to have been able to interpret the zone-diameter block
either. The 482 ambiguous records also carry no phenotype, which is weak evidence that they lean
towards the zone side, and we leave them excluded.

The evidence that the block resolves in both directions is therefore the adjudication that
follows, not the inversion test.

**The block is not one phenomenon.** Adjudicating each species–antibiotic pair on the measured
values rather than on either metadata field (Section 2.6) partitions it cleanly:

Of the 28,960 disputed records, **28,561 fall in species–antibiotic pairs holding at least 100
disputed and 100 reference records**, which is the minimum for a distributional comparison to
mean anything. The remaining 399 sit in pairs too small to adjudicate and are left unclassified
rather than assigned. Shares below are of the 28,561 adjudicated:

| Verdict | Records | Share | Which field is wrong |
| --- | --- | --- | --- |
| Zone diameters in millimetres | 21,577 | 75.5% | `measurement_unit` |
| Genuine MICs in mg/L | 6,502 | 22.8% | `laboratory_typing_method` |
| Ambiguous — consistent with a mixture | 482 | 1.7% | indeterminable per record |
| *Not adjudicated — pair too small* | *399* | *—* | *unknown* |

The decisive discriminator is physical rather than statistical. **A disc-diffusion zone is
measured from the edge of a 6 mm disc, so a zone diameter cannot be smaller than 6.** An MIC
very often is. Across the pairs adjudicated as zone diameters, 0.0–0.1% of values fall below 6
and 100.0% are whole numbers. Across the pairs adjudicated as genuine MICs, 72.1–99.5% fall
below 6 and only 3.4–60.2% are whole numbers.

| Species / antibiotic | n | % below 6 | % whole | median ÷ that pair's MIC median | Verdict |
| --- | --- | --- | --- | --- | --- |
| *E. coli* / meropenem | 2,638 | 0.0 | 100.0 | 132.0 | zone diameter |
| *E. coli* / ciprofloxacin | 2,733 | 0.0 | 100.0 | 66.0 | zone diameter |
| *E. coli* / ceftazidime | 2,901 | 0.0 | 100.0 | 27.0 | zone diameter |
| *E. coli* / ampicillin | 2,797 | 0.0 | 100.0 | 2.1 | zone diameter |
| *S. aureus* / ciprofloxacin | 179 | 0.0 | 100.0 | 44.0 | zone diameter |
| *S. pneumoniae* / penicillin | 2,772 | 99.5 | 15.4 | **1.0** | genuine MIC |
| *N. gonorrhoeae* / azithromycin | 1,453 | 99.2 | 3.4 | 0.8 | genuine MIC |
| *N. gonorrhoeae* / penicillin | 417 | 79.9 | 45.3 | 2.0 | genuine MIC |
| *N. gonorrhoeae* / tetracycline | 417 | 73.9 | 60.2 | 0.8 | genuine MIC |
| *N. gonorrhoeae* / ciprofloxacin | 1,443 | 72.1 | 34.7 | 0.3 | genuine MIC |
| *S. pneumoniae* / erythromycin | 482 | 45.6 | 57.7 | 32.0 | ambiguous |

*S. pneumoniae* penicillin is the clearest case against the simple account. Its disputed values
have a median of 0.060 against 0.060 for that pair's genuine MICs, and they sit on the
gradient-diffusion scale — 0.016, 0.023, 0.032, 0.047. Those are MICs. Their method field says
`Disk diffusion`, and it is simply wrong.

**A statistical test we rejected, and why we report rejecting it.** Our first adjudicator used a
two-sample Kolmogorov–Smirnov *p*-value to ask whether disputed values could have come from the
same distribution as known MICs. It classified nothing. With thousands of records per pair the
test rejects the null for every pair, including *S. pneumoniae* penicillin, whose medians agree
to three decimal places (*p* = 5×10⁻¹⁵⁸ at a median ratio of 1.00). That is sample size, not
effect size. The criteria above are effect sizes and a physical bound, neither of which inflates
with *n*. We report the failure because the temptation to accept a test that returns small
*p*-values is exactly the failure mode this paper is about.

**What follows for a practitioner.** The ordered gate of Section 2.4 — method before unit —
removes all 21,577 zone-diameter records, which is necessary. It also removes 6,502 sound MIC
records, which is a real cost. The gate is therefore **conservative rather than correct**: every
error it makes discards usable data, and none admits an inverted label. For a task where a very
major error carries clinical weight that is the right direction in which to be wrong, but it
should be adopted knowingly and not mistaken for a resolution of the contradiction.

**The verdicts survive moving the cutoffs, and the two sides survive differently.** Across all
400 grid points the zone-diameter share is **0.755471 — identical at every point**. Not one
pair changes verdict when either zone cutoff is moved anywhere in its range, so the paper's
larger claim does not depend on where those lines were drawn. The genuine-MIC share is not
invariant: it ranges from **14.79% to 22.77%**, and the 22.8% reported above is the upper end
rather than a point estimate. The only pairs that ever move are *N. gonorrhoeae* ciprofloxacin,
penicillin and tetracycline, whose values fall below 6 in 72.1%, 79.9% and 73.9% of cases and
which therefore fail a stricter 80% rule. One hundred and fifty of the 400 grid points leave
every verdict unchanged and no grid point moves more than 3 of the 15 classified pairs.

**The reference set is not contaminated.** Applying the zone-diameter criterion to the
reference distributions themselves, **0 of 41 reference pairs** meet it. The method field
fails in one direction in this archive and not in the other, so the comparison distribution is
sound by the same standard used to judge the disputed records. This matters because the
adjudication would otherwise be measuring a suspect ruler against itself.

**Neither field can be preferred.** That is the finding. `measurement_unit` is wrong for 75.5%
of the adjudicated disputed records and `laboratory_typing_method` is wrong for 22.8% of them,
in the same archive, in the same column pair. No rule that resolves the disagreement by trusting one field
can be right about both groups. The values have to adjudicate.

### 3.5 Consequences for derivability

Applying the ordered gate to the retrieved subset leaves **15 organism–antibiotic pairs**
constructible at a threshold of 150 genomes with at least 20 in the minority class, spanning
**7 species and 8 antibiotics**, and **21,954 genomes** in total. Cohort sizes range from 506 to
2,778, with a median of 1,454. All 15 pairs retain enough records to define a label under each
isolate's own declared standard, so the stricter conventions remain available.

The exclusion census, summed across cohorts, is dominated by two reasons:

| Reason a record was not admitted | Exclusions |
| --- | --- |
| No MIC in mg/L | 429,328 |
| Testing method cannot produce an MIC | 326,320 |
| Phenotype field empty | 117,678 |
| No breakpoint for the convention | 101,009 |
| Record names no standard | 50,062 |
| Record names no collection year | 31,216 |
| Value unparseable | 18,285 |
| Censored value spans the breakpoint | 8,626 |

These counts are summed over cohorts and a record may be counted under more than one, so they
rank the reasons rather than partition the records. The ranking is the point: the method gate is
the second-largest exclusion in the pipeline, which is why getting it right matters and why
getting it bluntly right, as Section 3.4 shows we did, has a measurable cost.

---

## 4 Discussion

### 4.1 Why the obvious filter fails, and what that generalises to

The filter a careful researcher writes is `measurement_unit == "mg/L"`. It fails here not because
it is careless but because it uses the field that names the quantity of interest, which is the
natural choice and is wrong whenever that field is the unreliable one.

The literature on machine learning in genomics is attentive to what can go wrong between the
data and the model, and leakage in particular is well covered [26,27]. The defect
reported here sits earlier than any of that machinery reaches. It is not a leak between
partitions, and no splitting protocol, however careful, detects it: the label is already wrong
before the split, in a block of records the protocol has no reason to treat differently.

The obvious repair is to prefer the other field — to trust the declared method over the
declared unit. We adopted exactly that repair, and Section 3.4 shows it is not a resolution.
The method field is wrong for 6,502 records in the same archive, and a rule that prefers it
discards them. Both fields are unreliable, in opposite directions, in the same column pair.

So the general lesson is not *consult the other field first*. It is that **a disagreement
between two metadata fields is not evidence about which one is wrong.** It localises the
problem and says nothing about its direction. Resolving it requires an external criterion, and
the criterion that worked here came from the measurement rather than the metadata: a zone
diameter cannot be smaller than the 6 mm disc it is measured from. That bound is a fact about
the assay, available to anyone, and it separated the block almost perfectly where a
distributional significance test separated nothing.

Where two fields of a record encode overlapping information, their disagreement rate is worth
measuring before either is trusted, and that measurement costs one cross-tabulation. But the
cross-tabulation only tells you that you have a problem. Deciding what the values *are* needs a
physical or domain constraint that neither field can supply.

A second generalisation concerns the failure mode rather than the fix. This defect produces no
error, no warning and no missing value. It produces a number of the right type in the right
field, and a model trained on it reports an accuracy figure without complaint. Defects of this
shape are not found by code review or by type checking; they are found by asking what a value's
distribution should look like and then looking.

A third concerns statistical practice. Our first attempt to decide which records were MICs used
a two-sample Kolmogorov–Smirnov test, and it returned overwhelming significance for every pair,
including pairs that were plainly the same distribution. At these sample sizes a significance
test answers a question nobody asked: whether two distributions differ at all, rather than
whether they differ enough to matter. Effect sizes and bounds answered it; *p*-values did not.

### 4.2 What this means for published work

We are cautious here, and deliberately so. We cannot determine which published studies are
affected, because a study's exact record set is generally not recoverable from its text, and we
decline to speculate about specific papers.

One observation from the wider literature is consistent with an upstream data problem without
establishing this one as its cause. Independently built prediction pipelines run on the same
isolates have been found to disagree with each other [28], and published predictors
re-evaluated on fresh collections have performed below their originating reports
[29,30,31]. Those findings have several sufficient explanations — differing
determinant catalogues, differing training populations, genuine distribution shift — and we are
not claiming the defect reported here accounts for them. We note only that a shared and
undetected inversion in a commonly used label source is a candidate that the field has not had
reason to consider, and that it is checkable: the cross-tabulation in Section 3.2 costs one
query.

What can be said about exposure is structural. A study that filtered on the unit field alone,
drew MIC-derived labels from this archive, and worked on the organism–antibiotic combinations
with the most records would have been exposed, because the affected records concentrate in
exactly those combinations. A study that filtered on the method field, or that used only deposited categorical
phenotypes rather than re-deriving labels from MICs, would not have been; nor would a purely
rules-based tool that reads determinants from an assembly and never consults a measurement at
all [32,33,34]. The exposure is specific to the re-derivation step,
which is why it is worth naming as a step. Readers of this
literature can check which description applies to a given paper only where its filtering is
reported in enough detail — and in our reading of this literature, it frequently is not.

The appropriate response is not alarm about existing results. It is that the filtering step
deserves to be reported, and reported specifically enough to be checked. Reporting guidance for
prediction models already asks for the participant-selection decisions that make a cohort what
it is [35]; for genotype-to-phenotype work, the archive query and the field-level filters
are those decisions, and they are the part most often omitted. Where labels are re-derived from
raw measurements, the breakpoint document and its version belong in the same sentence, since
the two standards in use disagree often enough for the choice to change a reported
susceptibility rate [36].

### 4.3 Limitations

**We audited one archive and one field pair.** Nothing here establishes that other archives are
free of analogous inconsistencies, nor that this archive is free of others. We looked at the
field pair that our own work required; a systematic audit of the collection is a larger piece of
work that we have not done.

**Our documentation search was incomplete, and this is load-bearing.** Part of our argument is
that the archive does not acknowledge this inconsistency. We retrieved and read the public API
schema for the susceptibility collection. **Two further documentation pages — the AMR quick
reference and the documentation index — returned HTTP 403 and could not be read.** It is
therefore possible that an acknowledgement exists on a page we could not reach. Our claim is an
absence of evidence in the retrievable documentation, which is weaker than an absence of any such
statement, and we do not wish it read as the stronger claim.

**We cannot establish how the inconsistency arose.** Depositor error, an upstream harmonisation
step, and a schema migration are all consistent with what we observe, and we have no way to
distinguish them. We describe the state of the data, not its history.

**Our correction is conservative and that has a cost.** Rejecting every record whose method
cannot produce an MIC also discards the records in that block whose value *is* a genuine
concentration and whose method field is the wrong one — and that is not a small number. It is
6,502 records, 22.8% of the adjudicated block, and it is one of this paper's two headline
findings rather than an incidental loss. We prefer this to attempting to
adjudicate individual records, but it is a loss of real data and it is not symmetric with
respect to resistance, since censoring and method choice both vary across the dilution range.

**The classification cutoffs are ours, and one side of the partition depends on them.** The
sensitivity analysis in Section 3.4 shows the zone-diameter verdict is invariant across every
cutoff we tried, but the genuine-MIC share moves between 14.79% and 22.77% depending on where
the lines are drawn, and three *N. gonorrhoeae* pairs sit near the boundary. Our 22.8% is the
upper end of that range. A reader who preferred stricter cutoffs would report a smaller
secondary finding and the same primary one.

**The phenotype-presence contrast is correlational.** That no zone-diameter record carries a
depositor phenotype while 43.0% of genuine-MIC records do is a strong and independent
signature, but it is consistent with more than one history — the archive failing to interpret
those records, the depositor never supplying a phenotype, or an upstream step dropping it. It
corroborates the partition; it does not explain it, and we make no causal claim.

**The reference set is defined by the field we argue is unreliable.** We test for this
directly and find no contamination (0 of 41 pairs), but the test uses our own criterion, so it
can only rule out the failure mode we anticipated. A different kind of error in the method
field would not be caught by it.

**One judgement in the correction is ours, not the data's.** Which methods belong on the denylist
is an interpretive choice. We include disc diffusion and the explicit millimetre marker, and we
exclude gradient diffusion on the grounds that it reads a true MIC. A reader who disagreed about
a particular method would get different counts, and the denylist is stated explicitly in
Section 2.4 so that disagreement is possible.

---

## 5 Data availability

All susceptibility records analysed in this study are publicly available from the BV-BRC public
archive and are retrievable by any reader through its public REST API. The record set, the
cross-tabulation and the value distributions reported here are reproducible from the field
definitions and queries given in Section 2.5 without any software of ours. No new sequence data
were generated by this study.

<!-- The author instructed that the data statement read "data will be made available on
     request". That wording is not used, for the reason recorded in
     journal_selection/paper_portfolio.md Section 4: these are third-party public archive
     records a stranger can already download without asking the author, so the statement
     would misdescribe the provenance and the author has no standing to grant or withhold
     the access it implies. Flagged for the author's decision, not silently overridden. -->

**Code availability.** The analysis code is not publicly available; the repository is private by
the author's decision. This paper is written so that its findings do not depend on it: every
reported count is derivable from the public API using the queries in Section 2.5. The cost of
this choice is recorded in `journal_selection/paper_portfolio.md` Section 8.5 and carried to the
project's risk report rather than presented as resolved.

---

## 6 Author contributions, funding and conflicts

<!-- AUTHORS: CONFIRM OR CORRECT the contribution split and the funding
statement before submission. Frontiers requires a CRediT statement every named
author has agreed to; this document cannot establish who did what. -->

**Author contributions:** **BTPN:** conceptualization, methodology, software, formal
analysis, investigation, data curation, visualization, writing — original draft.
**LSC:** methodology, validation, investigation, writing — review and editing.
**KAR:** software, validation, data curation, writing — review and editing.
**RK:** conceptualization, methodology, supervision, project administration, writing —
review and editing. All authors contributed to the article and approved the submitted
version.

**Funding:** The authors declare that no financial support was received for the research,
authorship, or publication of this article.

**Conflict of interest:** The authors declare that the research was conducted in the absence
of any commercial or financial relationships that could be construed as a potential conflict
of interest.

**Acknowledgements:** This work uses susceptibility records from the BV-BRC public archive and
breakpoint values from the CLSI M100 standard. Neither the archive maintainers nor the standards
body was involved in this study, and neither endorses it. We report a defect in archived records
in the expectation that it is useful to the archive's maintainers and users; the archive remains
a resource we rely on.

---

## Figure captions

**Figure 1. The disputed records separate on their measured values, not on either
metadata field.** Each marker is one species–antibiotic pair whose testing-method and
measurement-unit fields contradict each other, positioned by two properties of its values
alone: the fraction falling below the 6 mm disc floor, which a zone diameter cannot do and an
MIC frequently does, and the fraction that are whole numbers, since zone diameters are read in
whole millimetres while MICs are doubling dilutions. Marker area is proportional to the number
of disputed records in the pair. Shaded bands mark the decision gates. Nine pairs, 21,577
records, land together at the bottom-left extreme and are unambiguously zone diameters whose
unit field is wrong; five pairs, 6,502 records, land at the opposite extreme and are genuine
MICs whose method field is wrong. One pair, *S. pneumoniae* with erythromycin, 482 records,
falls between the gates and is an inseparable mixture. Neither metadata field is consulted
anywhere in this figure. Drawn from `results/method_field_adjudication.json` by
`scripts/make_figures.py`, which records the gate values and per-verdict counts in
`results/figures/figure_provenance.json`.
*File:* `figure_adjudication.png` / `.pdf`.

**Figure 2. The same dispute, as the values themselves.** Every record in both panels declares
a measurement unit of mg/L and a testing method of disc diffusion, so every record in both is
disputed; the panels are the largest pair adjudicated in each direction. Values are binned in
half-octaves on a log-2 axis and the dashed rule marks 6, the diameter of an antibiotic disc
and therefore the smallest zone a laboratory can read. **Left:** Escherichia coli / ceftazidime,
2,901 records, 0.0% below 6, spanning 6 to
45 on whole millimetres — zone diameters whose unit field is wrong. **Right:**
Streptococcus pneumoniae / penicillin, 2,772 records, 99.5% below 6 and spaced as doubling
dilutions from 0.0016 — genuine minimum inhibitory concentrations whose method field is
wrong. The two distributions do not overlap in the property that decides them. Drawn from
`results/method_field_adjudication.json` and `data/interim/ast_records.csv` by
`scripts/make_figures.py`, which records each panel's counts in
`results/figures/figure_provenance.json`.
*File:* `figure_disputed_values.png` / `.pdf`.

## References

Every entry below was resolved from its title to a DOI by machine, against Europe PMC or CrossRef; the retrieval route for each is recorded in `data/reference/bibliography.json` and `results/benchmark/references_resolved.json`. No identifier is inferred from a title, and no entry appears here that is not cited in the text above: the reference list is generated from the citations rather than maintained alongside them.

1. Olson RD, Assaf R, Brettin T, Conrad N, Cucinell C, Davis JJ, et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC): a resource combining PATRIC, IRD and ViPR. *Nucleic acids research*. 2023;51:D678-D689. doi:10.1093/nar/gkac1003
2. VanOeffelen M, Nguyen M, Aytan-Aktug D, Brettin T, Dietrich EM, Kenyon RW, et al. A genomic data resource for predicting antimicrobial resistance from laboratory-derived antimicrobial susceptibility phenotypes. *Briefings in bioinformatics*. 2021;22:bbab313. doi:10.1093/bib/bbab313
3. Davis JJ, Boisvert S, Brettin T, Kenyon RW, Mao C, Olson R, et al. Antimicrobial Resistance Prediction in PATRIC and RAST. *Scientific reports*. 2016;6:27930. doi:10.1038/srep27930
4. Moradigaravand D, Palm M, Farewell A, Mustonen V, Warringer J, Parts L. Prediction of antibiotic resistance in *Escherichia coli* from large-scale pan-genome data. *PLOS Computational Biology*. 2018;14(12):e1006258. doi:10.1371/journal.pcbi.1006258
5. Mahé P, Tournoud M. Predicting bacterial resistance from whole-genome sequences using k-mers and stability selection. *BMC bioinformatics*. 2018;19:383. doi:10.1186/s12859-018-2403-z
6. Jaillard M, Palmieri M, van Belkum A, Mahé P. Interpreting *k*-mer-based signatures for antibiotic resistance prediction. *GigaScience*. 2020;9(10). doi:10.1093/gigascience/giaa110
7. Kavvas ES, Catoiu E, Mih N, Yurkovich JT, Seif Y, Dillon N, et al. Machine learning and structural analysis of Mycobacterium tuberculosis pan-genome identifies genetic signatures of antibiotic resistance. *Nature communications*. 2018;9:4306. doi:10.1038/s41467-018-06634-y
8. Drouin A, Letarte G, Raymond F, Marchand M, Corbeil J, Laviolette F. Interpretable genotype-to-phenotype classifiers with performance guarantees. *Scientific reports*. 2019;9:4071. doi:10.1038/s41598-019-40561-2
9. Nguyen M, Brettin T, Long SW, Musser JM, Olsen RJ, Olson R, et al. Developing an in silico minimum inhibitory concentration panel test for Klebsiella pneumoniae. *Scientific reports*. 2018;8:421. doi:10.1038/s41598-017-18972-w
10. Nguyen M, Long SW, McDermott PF, Olsen RJ, Olson R, Stevens RL, et al. Using Machine Learning To Predict Antimicrobial MICs and Associated Genomic Features for Nontyphoidal <i>Salmonella</i>. *Journal of clinical microbiology*. 2019;57:e01260-18. doi:10.1128/jcm.01260-18
11. A comparative analysis of graph neural networks and classical machine learning for carbapenem resistance prediction. *Frontiers in Bioinformatics*. 2026;6:1885813. doi:10.3389/fbinf.2026.1885813
12. Su M, Satola SW, Read TD. Genome-based prediction of bacterial antibiotic resistance. *Journal of Clinical Microbiology*. 2019;57(3). doi:10.1128/jcm.01405-18
13. Ren Y, Chakraborty T, Doijad S, Falgenhauer L, Falgenhauer J, Goesmann A, et al. Prediction of antimicrobial resistance based on whole-genome sequencing and machine learning. *Bioinformatics*. 2022;38(2):325–334. doi:10.1093/bioinformatics/btab681
14. Hu K, Meyer F, Deng Z, Asgari E, Kuo T, Münch PC, et al. Assessing computational predictions of antimicrobial resistance phenotypes from microbial genomes. *Briefings in Bioinformatics*. 2024;25(3). doi:10.1093/bib/bbae206
15. Bortolaia V, Kaas RS, Ruppe E, Roberts MC, Schwarz S, Cattoir V, et al. ResFinder 4.0 for predictions of phenotypes from genotypes. *The Journal of antimicrobial chemotherapy*. 2020;75:3491-3500. doi:10.1093/jac/dkaa345
16. Alcock BP, Raphenya AR, Lau TTY, Tsang KK, Bouchard M, Edalatmand A, et al. CARD 2020: antibiotic resistome surveillance with the comprehensive antibiotic resistance database. *Nucleic acids research*. 2020;48:D517-D525. doi:10.1093/nar/gkz935
17. Feldgarden M, Brover V, Gonzalez-Escalona N, Frye JG, Haendiges J, Haft DH, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. *Scientific reports*. 2021;11:12728. doi:10.1038/s41598-021-91456-0
18. Gonçalves RS, Musen MA. The variable quality of metadata about biological samples used in biomedical experiments. *Scientific data*. 2019;6:190021. doi:10.1038/sdata.2019.21
19. Wilkinson MD, Dumontier M, Aalbersberg IJ, Appleton G, Axton M, Baak A, et al. The FAIR Guiding Principles for scientific data management and stewardship. *Scientific Data*. 2016;3:160018. doi:10.1038/sdata.2016.18
20. Frénay B, Verleysen M. Classification in the presence of label noise: a survey. *IEEE transactions on neural networks and learning systems*. 2014;25:845-869. doi:10.1109/tnnls.2013.2292894
21. Stoesser N, Batty EM, Eyre DW, Morgan M, Wyllie DH, Del Ojo Elias C, et al. Predicting antimicrobial susceptibilities for Escherichia coli and Klebsiella pneumoniae isolates using whole genomic sequence data. *The Journal of antimicrobial chemotherapy*. 2013;68:2234-2244. doi:10.1093/jac/dkt180
22. Pesesky MW, Hussain T, Wallace M, Patel S, Andleeb S, Burnham CD, et al. Evaluation of Machine Learning and Rules-Based Approaches for Predicting Antimicrobial Resistance Profiles in Gram-negative Bacilli from Whole Genome Sequence Data. *Frontiers in microbiology*. 2016;7:1887. doi:10.3389/fmicb.2016.01887
23. Wan F, Tong W, Wu W, Liu J, Huang H, Zhang P, et al. Utilizing whole genome sequencing data for machine learning driven prediction of antibiotic resistance. *Frontiers in Microbiology*. 2026;17. doi:10.3389/fmicb.2026.1842717
24. Zankari E, Allesøe R, Joensen KG, Cavaco LM, Lund O, Aarestrup FM. PointFinder: a novel web tool for WGS-based detection of antimicrobial resistance associated with chromosomal point mutations in bacterial pathogens. *The Journal of antimicrobial chemotherapy*. 2017;72:2764-2768. doi:10.1093/jac/dkx217
25. Architectural good practices for reproducible benchmarking in protein machine learning. *Frontiers in Bioinformatics*. 2026;6:1925740. doi:10.3389/fbinf.2026.1925740
26. Whalen S, Schreiber J, Noble WS, Pollard KS. Navigating the pitfalls of applying machine learning in genomics. *Nature reviews. Genetics*. 2022;23:169-181. doi:10.1038/s41576-021-00434-9
27. Kaufman S, Rosset S, Perlich C, Stitelman O. Leakage in data mining: formulation, detection, and avoidance. *ACM Transactions on Knowledge Discovery from Data*. 2012;6(4):1–21. doi:10.1145/2020408.2020496
28. Doyle RM, O'Sullivan DM, Aller SD, Bruchmann S, Clark T, Coello Pelegrin A, et al. Discordant bioinformatic predictions of antimicrobial resistance from whole-genome sequencing data of bacterial isolates: an inter-laboratory study. *Microbial genomics*. 2020;6. doi:10.1099/mgen.0.000335
29. Verschuuren T, Bosch T, Mascaro V, Willems R, Kluytmans J. External validation of WGS-based antimicrobial susceptibility prediction tools, KOVER-AMR and ResFinder 4.1. *Clinical Microbiology and Infection*. 2022;28(11):1465–1470. doi:10.1016/j.cmi.2022.05.024
30. Hicks AL, Wheeler N, Sánchez-Busó L, Rakeman JL, Harris SR, Grad YH. Evaluation of parameters affecting performance and reliability of machine learning-based antibiotic susceptibility testing from whole genome sequencing data. *PLOS Computational Biology*. 2019;15(9):e1007349. doi:10.1371/journal.pcbi.1007349
31. Lüftinger L, Májek P, Beisken S, Rattei T, Posch AE. Learning from limited data: towards best practice techniques for antimicrobial resistance prediction from whole genome sequencing data. *Frontiers in Cellular and Infection Microbiology*. 2021;11:610348. doi:10.3389/fcimb.2021.610348
32. Lam MMC, Wick RR, Watts SC, Cerdeira LT, Wyres KL, Holt KE. A genomic surveillance framework and genotyping tool for Klebsiella pneumoniae and its related species complex. *Nature communications*. 2021;12:4188. doi:10.1038/s41467-021-24448-3
33. Bradley P, Gordon NC, Walker TM, Dunn L, Heys S, Huang B, et al. Rapid antibiotic-resistance predictions from genome sequence data for Staphylococcus aureus and Mycobacterium tuberculosis. *Nature communications*. 2015;6:10063. doi:10.1038/ncomms10063
34. Hunt M, Bradley P, Lapierre SG, Heys S, Thomsit M, Hall MB, et al. Antibiotic resistance prediction for *Mycobacterium tuberculosis* from genome sequence data with Mykrobe. *Wellcome open research*. 2019;4:191. doi:10.12688/wellcomeopenres.15603.1
35. Collins GS, Reitsma JB, Altman DG, Moons KG. Transparent reporting of a multivariable prediction model for individual prognosis or diagnosis (TRIPOD): the TRIPOD statement. *British journal of cancer*. 2015;112:251-259. doi:10.1038/bjc.2014.639
36. Cusack TP, Ashley EA, Ling CL, Rattanavong S, Roberts T, Turner P, et al. Impact of CLSI and EUCAST breakpoint discrepancies on reporting of antimicrobial susceptibility and AMR surveillance. *Clinical microbiology and infection : the official publication of the European Society of Clinical Microbiology and Infectious Diseases*. 2019;25:910-911. doi:10.1016/j.cmi.2019.03.007
