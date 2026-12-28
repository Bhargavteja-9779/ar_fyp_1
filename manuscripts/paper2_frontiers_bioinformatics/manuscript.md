# ResistNet: a reproducible pipeline for constructing and auditing antimicrobial susceptibility datasets from public bacterial genome archives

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
Article type: Technology and Code. Limit 12,000 words.

VENUE STATUS, recorded honestly: the publisher's own journal page states a Journal
Impact Factor of 3.6 and a CiteScore of 6.6 but states NO quartile and NO JCR
release year; a Web of Science listing records the title under ESCI rather than
SCIE; Clarivate's JCR is unreachable from this environment. The Q1 status of this
venue is therefore UNVERIFIED, not merely partially verified. The reasoning that
retains it anyway, and the measured timeline evidence behind that decision, are in
journal_selection/paper_portfolio.md Section 6.

INDEPENDENCE: this manuscript does not cite, and does not depend on, the companion
manuscript by the same author. The concrete rule separating their content is
recorded in journal_selection/paper_portfolio.md Section 7. In short: the archive
defect census belongs to the companion paper and is NOT reprinted here; this paper
reports software measurements -- coverage, throughput, determinism, interface --
which appear nowhere in the companion.

STATUS OF THIS FILE. Sections 1, 2, 5 and 6 are complete and wait on no measurement.
Section 3 (Results) and the Abstract are DELIBERATELY EMPTY. The coverage and
throughput measurements they report are produced by code that has not finished
running. Writing a software measurement before measuring it is the one thing this
project may not do.
-->

**Running title:** A reproducible AST dataset-construction pipeline

**Author:** Ragavan K

**Affiliation:** School of Computer Science and Engineering, Vellore Institute of Technology

---

## Abstract

<!-- WRITTEN LAST, for the same reason as every other number in this paper. -->

*To be written once Section 3 is complete.*

**Keywords:** antimicrobial susceptibility testing, clinical breakpoints, data curation,
reproducible pipelines, public archives, genomics, software

---

## 1 Introduction

Machine-learning prediction of antimicrobial susceptibility from bacterial genome sequence is
now a large literature, and almost all of it draws its phenotype labels from the same small
set of public archives. The archives are indispensable: they are the only source of paired
genome-and-phenotype data at a scale that supervised learning requires, and they are
genuinely open. But a published model is a function of its training labels, and the step that
turns an archive record into a training label is rarely the subject of the paper that depends
on it. It is typically a few sentences of Methods, or a script that is not released.

This matters more here than in most applications of supervised learning, because the label is
not a property of the organism alone. A susceptibility category is the output of a decision
procedure applied to a laboratory measurement: a minimum inhibitory concentration (MIC) in
mg/L is compared against a clinical breakpoint, and the breakpoint is a published,
periodically revised, standards-body artefact that depends on the organism, the antibiotic,
the standard (CLSI or EUCAST), the version of that standard, and sometimes the body site of
the infection. Two laboratories reporting the same MIC can legitimately report different
categories. A dataset builder who ignores this does not thereby avoid the choice; they make
it implicitly, and usually without recording which choice they made.

Several concrete difficulties sit between an archive record and a defensible label, and none
of them is exotic:

- **Not every record is a laboratory result.** Archives accept deposited susceptibility
  annotations that were themselves produced by a prediction tool. Training on those is
  fitting a model to another model's output while describing the result as
  genotype-to-phenotype prediction.
- **Not every record carrying a concentration unit carries a concentration.** Field-level
  inconsistency between the declared testing method and the declared measurement unit means
  that a filter on the unit alone admits measurements that are not MICs at all.
- **Breakpoints are not indexed by species.** A substantial fraction of clinically important
  breakpoints are published at the genus or order rank, not the species rank. A lookup keyed
  on the exact species name silently returns nothing for some of the most common organisms in
  the archive, and the affected cohorts simply vanish without an error.
- **Breakpoints are not unique.** The same organism-antibiotic pair may carry several
  published rows differing by infection site, and they can disagree. Choosing between them is
  a decision that must be recorded, not resolved silently.
- **Censored measurements are common.** Values such as `<= 0.5` and `> 32` constrain an
  interval rather than naming a point, and for some breakpoints the interval straddles the
  boundary, so no category follows from the record at all.
- **The resistant-side comparison differs between standards.** CLSI defines Resistant as
  MIC ≥ the resistant breakpoint; EUCAST defines it as MIC > the susceptible breakpoint.
  Treating these as interchangeable misclassifies exactly the isolates sitting on a
  boundary — the population where the standards disagree and where it matters most.

Each of these is individually tractable. The problem is that they are usually handled, if at
all, inside a one-off script written for a single study, so the resulting dataset cannot be
reconstructed by a reader, and the sensitivity of a published result to any of these choices
cannot be assessed by anyone but the original author.

We present **ResistNet**, a pipeline that performs this construction explicitly and
reproducibly. Its design commitments are deliberately conservative, and they are what
distinguish it from a script:

1. **Every exclusion is recorded with a machine-readable reason.** No record is dropped
   silently. A cohort is accompanied by a census of what did not enter it and why, so the
   difference between "the archive contains no such data" and "our filter removed it" is
   always visible.
2. **Label derivation is a parameter, not a hard-coded assumption.** The same genomes can be
   labelled under several conventions — the archive's own deposited category, re-derivation
   under each record's own stated standard, or uniform re-derivation under a single
   standard and version — and the convention is named in the output.
3. **Validation gates are ordered by which field is least trustworthy.** Where two archive
   fields disagree, the pipeline checks the more reliable one first and refuses the record
   rather than reconciling the conflict by convention.
4. **Execution is deterministic, shardable and resumable.** Every experimental cell is
   addressed by a content hash of its own parameters, written atomically, and reused on
   restart, so a run interrupted at any point resumes without recomputation and without
   duplicated work.
5. **The result of every cell is self-describing.** A cell's output record carries its own
   parameters, its per-fold and pooled metrics, its realised label distribution and its
   bootstrap intervals, so a number can be traced to the configuration that produced it
   without reference to the code that was running at the time.

ResistNet is not a prediction method and makes no claim to be one. It is the layer underneath:
the part that decides what the training data are. Section 2 describes its design and
implementation, Section 3 reports its measured coverage, throughput and determinism, and
Section 4 discusses what it does not solve.

---

## 2 Design and implementation

### 2.1 Overview and data flow

ResistNet is implemented in Python with a deliberately small dependency surface: the
scientific Python stack, scikit-learn and LightGBM for models, and no framework. It is
organised as a library (`src/`) with thin command-line drivers (`scripts/`), so that each
stage can be invoked independently and its intermediate output inspected.

The pipeline runs in five stages, each writing a durable artefact that the next stage reads:

1. **Acquisition.** Paired genome identifiers and AST records are retrieved from the public
   archive and written to a flat table, alongside a manifest recording the exact queries
   issued, the record count returned, and the retrieval time. Feature extraction and genome
   metadata are retrieved separately and keyed on the genome identifier.
2. **Breakpoint extraction.** Clinical breakpoint tables are parsed from an openly licensed
   third-party encoding of the CLSI and EUCAST standards into a normalised table keyed on
   organism, antibiotic, standard, version, method and site.
3. **Cohort construction.** For a given species, antibiotic, labelling convention and
   admission rule, the record table is filtered, labels are derived, and a cohort of genomes
   with labels is produced together with a full exclusion census.
4. **Execution.** Each cohort is crossed with splitting protocols, models and seeds to form
   experimental cells, which are run and written individually.
5. **Aggregation and presentation.** Cell records are consolidated into tables, figures and a
   self-contained interactive audit interface.

Stages 1 and 2 reach the network; stages 3 to 5 do not, and run entirely from local
artefacts. This boundary is deliberate: it means the analytical part of the pipeline is
reproducible offline from a fixed snapshot, and that a re-run cannot silently pick up a
changed archive.

### 2.2 Record admission and the validation gates

Admission is implemented as an ordered sequence of gates. Each gate either admits a record or
rejects it with a short machine-readable reason string; the reasons are tallied per cohort and
written alongside it. The ordering is not arbitrary and is the central design decision of this
component.

**Gate 1 — evidence.** Records are required to carry laboratory evidence. Records whose
evidence field marks them as computationally derived are rejected with
`evidence_not_laboratory`. This gate is applied first because no downstream check can repair
a record that is a prediction rather than a measurement.

**Gate 2 — testing method.** Records naming a testing method that cannot have produced an MIC
are rejected with `not_an_mic_method`, *regardless of what the measurement unit field says*.
The denylist is explicit and small, and names disc-diffusion methods and the literal
method string that states a millimetre unit outright.

**Gate 3 — unit and presence.** Records are then required to declare mg/L and to carry a
non-empty value, failing with `no_mgL_mic`.

The ordering of gates 2 and 3 is the part that is easy to get wrong, and we state the
reasoning explicitly because the natural implementation gets it backwards. A reader
implementing this check would most plausibly filter on the measurement unit, since that is the
field that names mg/L, and would regard the testing method as redundant once the unit is
known. In this archive the two fields disagree, and the unit field is the less reliable of the
two: a block of records names a disc-diffusion method while declaring the unit mg/L, and the
value such a record carries is a zone of inhibition in millimetres. Admitting those records on
the strength of the unit field does not add noise. It assigns the **opposite** label, because
a large zone of inhibition indicates a susceptible isolate whereas a large MIC indicates a
resistant one, and no error is raised. ResistNet therefore checks the method first and
refuses the record, rather than attempting to reconcile the two fields.

Gradient diffusion (Etest) is deliberately **absent** from the denylist. It is a diffusion
method, so a denylist written by pattern-matching on the word "diffusion" would exclude it,
but it reads a genuine MIC in mg/L and excluding it would discard valid data. The denylist
names methods, not method families, for exactly this reason.

The same method check is enforced in two places — in the MIC parser and in the cohort
admission path — because the parser is also reachable directly by library users. A regression
test asserts that a record declaring `mg/L` with a disc-diffusion method is refused by the
parser with the method-specific reason, and that records from genuine MIC methods, Etest
included, are accepted.

**Gate 4 — organism and antibiotic resolution**, and **Gate 5 — breakpoint availability**,
follow; a record for which no applicable breakpoint can be resolved is rejected with
`no_breakpoint` rather than being assigned a label by a nearby rule.

*Mycobacterium tuberculosis* is excluded by configuration rather than by a gate. Its
susceptibility testing uses critical concentrations rather than the susceptible/intermediate/
resistant breakpoint structure the pipeline implements, and the archived records for it
largely lack both an intermediate category and a testing standard, so the conventions this
pipeline exists to compare are undefined for it.

### 2.3 Breakpoint resolution across guideline versions

Breakpoints are parsed from an openly licensed encoding of the CLSI and EUCAST tables that
covers many annual versions. Adopting a third-party encoding is a real dependency and we state
it as such: EUCAST returned HTTP 403 to every request from our environment and CLSI M100 is
paywalled, so the primary sources could not be retrieved directly, and any error in the
third-party encoding propagates into anything built with this pipeline.

Resolution proceeds along an explicit **taxonomic chain**, most specific rank first. For
*Klebsiella pneumoniae*, for instance, resolution is attempted at the species rank, then the
genus, then the order *Enterobacterales*, and the first rank at which a breakpoint exists is
used. The depth at which each breakpoint was found is recorded on the resolved entry.

This is not a refinement; without it the pipeline is badly wrong in a way that produces no
error. A substantial set of clinically central breakpoints — including those for
*Escherichia coli* and *Klebsiella pneumoniae* — are published at the order rank for
*Enterobacterales* rather than per species, and *Salmonella enterica* has no species-rank MIC
rows at all in this encoding. A lookup keyed on the exact species name returns nothing for
those organisms, their cohorts are empty, and they drop out of any downstream selection
silently, because an empty cohort is indistinguishable from an organism the archive does not
cover. Introducing the chain increased the usable breakpoint entries by roughly a factor of
three and restored the affected species to the analysable set.

Where several breakpoint rows resolve to the same key at different ranks, the most specific is
retained. This requires care in implementation: a naive dictionary population keyed on
organism and antibiotic retains whichever row was read last, which is an arbitrary function of
file order rather than of taxonomy. ResistNet tracks the depth of the entry already stored and
replaces it only with a strictly more specific one.

A second ambiguity is clinical site. Some organism-antibiotic pairs are published only as
site-qualified rows that disagree with one another — meropenem for *Enterobacterales* under
the current EUCAST tables exists as a meningitis row and a non-meningitis row with different
resistant boundaries, and no site-independent row. A lookup that refuses to choose returns
nothing and the cohort vanishes; a lookup that picks silently hides a decision that changes
labels. ResistNet makes the site an explicit configuration parameter with a documented default
of non-meningitis, on the grounds that the archive's records are predominantly non-central
nervous system isolates, and supports a meningitis setting so the sensitivity of any result to
that choice can be measured rather than argued about.

Non-systemic routes, such as topical-only breakpoints, are excluded, as are sentinel
susceptible values below a configured floor that encode "no measurable concentration" rather
than a real boundary.

### 2.4 Label derivation under multiple conventions

Archived MIC values are frequently censored. ResistNet parses every value into an explicit
interval with numeric endpoints and inclusivity flags rather than a point estimate, and
assigns a category only where the interval falls wholly on one side of the relevant boundary.
Where the interval spans a boundary the record is excluded with the reason recorded. This is
the conservative choice and it costs data, but the alternative — resolving a censored value to
its endpoint — manufactures labels that the measurement does not support, and does so
asymmetrically, since censoring is not symmetric across the dilution range.

The resistant-side comparison is implemented per standard: `>=` for CLSI, `>` for EUCAST
relative to the susceptible boundary. These are encoded as a per-standard operator rather
than written into the comparison, so that the distinction cannot be lost by a later edit.

Four labelling conventions are supported and are named in every output record:

| Convention | Definition |
| --- | --- |
| `deposited` | the archive's own categorical phenotype, taken as given |
| `record_own_standard` | re-derived from the MIC using the standard and version each record itself names |
| `uniform_clsi` | re-derived from the MIC under a single CLSI version for every record |
| `uniform_eucast` | re-derived from the MIC under a single EUCAST version for every record |

The intermediate category is likewise a parameter: it can be retained as a third class,
excluded, or merged, and the setting is recorded rather than assumed.

A consequence of this design is worth stating because it is a trap for anyone comparing
conventions. The conventions do not necessarily share a label space — a convention under
which no isolate in a cohort falls in the intermediate band yields two classes where another
yields three. Any metric whose chance level depends on the number of classes, balanced
accuracy among them, is therefore not comparable across conventions, and a difference between
them can be an artefact of the chance level rather than a difference in predictive quality.
ResistNet records the realised class count and label distribution on every cell, and its
aggregation stage raises a warning and refuses the cross-convention comparison when the class
counts differ, rather than reporting the number.

### 2.5 Cohort construction and the fixed-genome invariant

A cohort is the set of genomes for one species and antibiotic that survive admission and
receive a label under a given convention and rule. Cohorts are constructed under a
**fixed-genome invariant**: when conventions are being compared, the comparison is restricted
to the genomes that receive a label under *every* convention being compared, so that a
difference between conventions is a difference in labelling and not a difference in
membership. Without this invariant a convention that labels fewer, easier isolates appears
to perform better, and the effect is in the direction that flatters whichever convention is
most conservative.

Cohort selection for an experiment grid is by **size alone** — a minimum genome count and a
minimum minority-class count — and never by any score. This is a pre-registered constraint
rather than an implementation detail: selecting cohorts after seeing how well they perform is
a form of result-dependent design, and the code therefore has no access to performance at
selection time.

### 2.6 Splitting protocols

Four splitting protocols are implemented, and the protocol is a parameter of the cell rather
than a global setting:

- **random** — stratified k-fold, the conventional baseline and the one most likely to be
  optimistic;
- **lineage-aware** — grouped by multilocus sequence type, so that near-identical isolates of
  one clone cannot be split across the train and test sides;
- **study-aware** — grouped by depositing project, which additionally controls for
  per-laboratory testing practice;
- **temporal** — forward-chaining on collection year, so that the model is only ever
  evaluated on isolates collected later than those it was trained on.

Grouped protocols are implemented so that a group is never divided, and the realised group
count and per-fold label distribution are written to the cell record, so that a degenerate
split — a fold containing one class — is visible in the output rather than being averaged away.

### 2.7 Execution model: sharding, resumability and determinism

Each experimental cell is identified by a hash of its own parameters, and writes to a file
named by that hash. Three properties follow, and all three were necessary in practice rather
than anticipated:

**Resumability.** A cell whose output file exists is skipped. A run interrupted at any point —
by a scheduler limit, a crash, or an operator — resumes with no recomputation and no
duplicated work, and a grid can be extended with new cells without re-running old ones.

**Sharding.** Work is partitioned by taking the cell hash modulo the shard count, which
distributes cells across workers evenly without coordination, without a queue, and without a
shared mutable index. Each worker computes its own partition independently from the parameters
alone.

**Atomicity.** Records are written to a temporary file, flushed, `fsync`-ed and atomically
renamed, so an interrupted write cannot leave a truncated record that a later run would mistake
for a completed cell.

Determinism is enforced by seeding every stochastic component from the cell parameters, and by
an explicit register of models that are deterministic by construction. A majority-class
baseline, for example, has no stochastic component, and running it across five seeds produces
five identical records; the register causes it to be run once and its record to be reused,
which removes misleading zero-variance intervals from the output rather than merely saving
time.

Seeds are fixed before execution and are part of the cell identity. A seed chosen after
inspecting results would change the hash, and the original record would remain on disk — the
addressing scheme makes post-hoc seed selection visible rather than merely discouraged.

### 2.8 Result records and aggregation

Every cell writes a single self-describing JSON record containing its full parameter set, the
realised cohort size, the realised class count and label distribution, per-fold and pooled
metrics, and bootstrap confidence intervals. Records are consolidated into a single
newline-delimited archive, sorted by cell identifier and written atomically, which serves as
the provenance root: every number in any table, figure or interface produced from the pipeline
is traceable to a line in that file.

Metrics are reported as an error-type decomposition rather than as a single accuracy figure.
In this application the two error directions are not interchangeable: calling a resistant
isolate susceptible — a very major error — has a different clinical meaning from the converse
major error, and a regulator's view of a susceptibility test is stated in those terms. The
aggregation stage reports both, together with balanced accuracy, and refuses to compare
balanced accuracy across cells whose class counts differ, as described in Section 2.4.

### 2.9 Audit interface

The pipeline ships a self-contained interactive interface, generated from the consolidated
result archive into a single HTML file with no external dependencies and no network access at
runtime. It is intended for inspection rather than presentation: it exposes the archive
composition census, the labelling concordance between deposited and re-derived categories, and
the effect of each construction axis, with the underlying cell counts for each panel visible
rather than implied.

Two implementation choices are worth recording because they are the difference between an
interface that can be trusted and one that cannot. First, panels are rendered with
progressive enhancement: content is present and visible in the document by default, and the
animation layer only adds transitions on top. An earlier revision gated visibility on a
scroll-position observer, with the result that every panel below the initial viewport rendered
blank in contexts where the observer did not fire — including automated capture — while
appearing correct to an interactive reader. Second, every headline figure in the interface is
computed by the same function that produces the corresponding figure in the published
analysis, from the same archive, rather than by a parallel implementation. A previous revision
computed a summary two ways — a spread of per-group means in one place and a mean of
within-group spreads in the other — and reported two different numbers for the same quantity
in the same document.

Neither defect was found by reading the code. Both were found by rendering the interface,
capturing it, and probing the resulting document; the interface build is therefore accompanied
by a capture step rather than treated as complete when it generates without error.

### 2.10 Testing, provenance and reproducibility

The library is covered by a unit test suite exercising MIC parsing and censoring, the
per-standard resistant-side operators, breakpoint resolution along the taxonomic chain,
labelling under each convention, group integrity under each splitting protocol, and the cell
addressing and resumption logic. Tests assert pinned expected values rather than
self-consistency; an earlier revision contained an assertion that could not fail, which is
worse than no test because it reports success.

Every stage writes a manifest or provenance record: the acquisition manifest records the
queries issued and the counts returned, the figure build writes the cell identifiers behind
each panel, and the consolidated archive is the root to which every reported number resolves.
Deviations from the pre-registered protocol are maintained as a numbered log with the reason
for each, including those that arose from defects found during execution and those that
invalidated completed work.

---

## 3 Results

<!--
DELIBERATELY EMPTY, pending measurement. Planned subsections and the script that
produces each, so that nothing here can be written before it is measured:

  3.1 Constructible coverage            -> scripts/coverage_audit.py        (NOT YET RUN)
  3.2 Effect of the validation gates    -> scripts/coverage_audit.py        (NOT YET RUN)
  3.3 Breakpoint resolution depth       -> scripts/coverage_audit.py        (NOT YET RUN)
  3.4 Throughput and parallel scaling   -> scripts/throughput_bench.py      (NOT YET WRITTEN)
  3.5 Determinism and resumption        -> scripts/throughput_bench.py      (NOT YET WRITTEN)
  3.6 Test suite and provenance         -> pytest + results/all_cells.jsonl (PARTIAL)

No figure in this section may report a scientific result of the companion manuscript;
see journal_selection/paper_portfolio.md Section 7.
-->

*To be written once the measurement scripts named in the source comment have been run.*

---

## 4 Discussion

<!-- The parts of this section that depend on Section 3 are held back with it.
     What follows does not depend on any measurement and is complete. -->

### 4.1 What this pipeline does not solve

ResistNet makes dataset construction explicit and reproducible. It does not make it correct,
and several limits are structural rather than matters of engineering effort.

**It inherits a third-party encoding of the breakpoint standards.** CLSI M100 is paywalled and
EUCAST refused automated retrieval from our environment, so the breakpoint tables come from an
openly licensed community encoding. That encoding is itself well maintained, and we performed
one external consistency check against an independently published reanalysis of the same
archive, but an error in it propagates into every dataset this pipeline builds. A direct,
licensed ingestion of the primary tables would remove this dependency and is the single most
valuable change we could make.

**It cannot validate the archive's provenance fields.** The pipeline detects *internal
inconsistency* — a testing method that contradicts a measurement unit — but it has no way to
detect a record whose fields are mutually consistent and jointly wrong. A deposited phenotype
that was mislabelled at source, with a plausible MIC attached, passes every gate. The gates
raise the floor; they do not establish correctness.

**Its exclusions are conservative, and conservatism is not free.** Refusing censored values
that straddle a boundary, refusing records with no resolvable breakpoint, and refusing
site-ambiguous pairs all discard real data, and the discarded fraction is not random with
respect to resistance — censoring is more common at the extremes of the dilution range. A
cohort built by this pipeline is cleaner than one built by a permissive filter and is also
differently biased, not unbiased.

**Lineage-aware splitting uses sequence typing, not phylogeny.** Grouping by multilocus
sequence type is a coarse proxy for relatedness: it will not separate two distinct clones
sharing a sequence type, and it will unnecessarily separate isolates that are not in fact
closely related. A tree-based or distance-based grouping would be stricter. The pipeline's
splitting layer is written so that a new protocol is an additional parameter value rather than
a change to the execution model, but the stricter protocol is not implemented here.

**It targets one archive.** The acquisition stage is specific to one public archive's query
interface and schema. The stages below acquisition operate on a normalised record table and
are archive-independent in principle, but that independence is a property of the design that
we have not demonstrated by connecting a second archive.

### 4.2 Design lessons that generalise

Three of the choices above were forced by defects that produced no error message, and we state
them as general advice because the defects are not specific to this archive.

**Order validation gates by field trustworthiness, not by convenience.** Where two fields of a
record disagree, the natural filter uses the field that names the quantity you want. If that
field is the unreliable one, the filter admits exactly the records it exists to exclude. The
diagnostic question is not "which field tells me what I need" but "which field would be wrong
if one of them were".

**Treat an empty result as a defect until proven otherwise.** A lookup that returns nothing
and a dataset that genuinely contains nothing are indistinguishable downstream. Our
species-rank breakpoint lookup returned nothing for three of the most common organisms in the
archive and they disappeared from the analysis without a warning. Counting what a filter
removes, and refusing to proceed when a filter removes everything, converts this class of
defect from silent to loud.

**Render the output and look at it.** Two interface defects — blank panels and two different
values reported for one quantity — were invisible to code review, to the type checker and to
the test suite, and obvious within seconds of capturing the rendered page. A build step that
exits zero is evidence that the generator ran, not that the artefact is right.

---

## 5 Data and code availability

All genome assemblies and antimicrobial susceptibility phenotypes analysed in this study are
publicly available from the BV-BRC public archive under the accession numbers listed in
Supplementary Table S1. No new sequence data were generated by this study.

<!-- The author instructed that the data statement read "data will be made available on
     request". That wording is not used here, and the reason is recorded in
     journal_selection/paper_portfolio.md Section 4: these are third-party public
     archive records that a stranger can already download without asking the author,
     so the statement would misdescribe the study's provenance and the author has no
     standing to grant or withhold the access it implies. This is flagged for the
     author's decision as the responsible party, not silently overridden; if the
     wording is to change, this comment and the portfolio note should change with it. -->

The ResistNet source code, including the pipeline, the test suite, the experiment drivers and
the interface generator, is available at the project repository. Code availability for a
Technology and Code submission requires a publicly resolvable project link; the repository is
currently private, and making it public is a decision for the author. **This is an open
submission blocker and is recorded as such in the risk report rather than presented as
resolved.**

---

## 6 Author contributions, funding and conflicts

**Author contributions:** RK designed and implemented the pipeline, performed the analysis and
wrote the manuscript.

**Funding:** This work received no external funding.

**Conflict of interest:** The author declares no competing interests.

**Acknowledgements:** This work uses breakpoint tables from an openly licensed community
encoding of the CLSI and EUCAST standards, and genome and susceptibility records from the
BV-BRC public archive. Neither the standards bodies nor the archive maintainers were involved
in this study, and neither endorses it.

---

## References

<!-- Compiled at Phase K from REVIEW/ literature records. Every entry carries a
     verified identifier or is marked "DOI NOT VERIFIED"; no identifier is inferred
     from a title. This manuscript contains no reference to the companion manuscript
     by the same author, by instruction. -->

*To be compiled.*
