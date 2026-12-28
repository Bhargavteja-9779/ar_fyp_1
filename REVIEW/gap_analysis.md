# Gap Analysis and Prior-Art Defence (Protocol B3 + B5)

| Field | Value |
| --- | --- |
| Semester | WINSEM2026-27 |
| Class number | VL2026270505365 |
| Course code | BCSE498J |
| Project title | ResistNet: Decoding Antibiotic Resistance Directly from Bacterial DNA |
| Student | 20118 - RAGAVAN K |

**Phase:** B — Literature, gap and novelty
**Model:** `claude-opus-5`, high effort
**Date:** 2026-12-28 (UTC)
**Companion documents:** `REVIEW/novelty_stress_test.md` (what was killed),
`results/literature_matrix.csv` (the matrix), `results/bvbrc_ast_audit.json` (the evidence
behind every count below)

---

## 1. The four questions, answered

### WHAT EXISTS?

A large, mature literature that predicts antimicrobial susceptibility phenotype from bacterial
genome data. Verified by reading, not by snippet:

- **Catalogue tools** — ResFinder, AMRFinderPlus, CARD/RGI, Mykrobe — map genomes against
  curated determinant catalogues. Still the clinical incumbent.
- **Classical ML** — Kover (set covering machines), PhenotypeSeeker, Seq2Geno2Pheno,
  gradient-boosted trees on k-mer / gene-presence / pan-genome features. The 2018 PLOS
  Computational Biology study reached **0.91 mean accuracy** across 11 compounds on 1,936
  *E. coli*.
- **Deep learning** — CNNs and neural networks on sequence encodings; DeepARG and ARGNet for
  gene identification; a 2025 preprint pairing a 1D CNN with XGBoost on pan-genomic features.
- **A systematic benchmark** — *Briefings in Bioinformatics* 2024 evaluated four ML methods
  plus ResFinder 4.0 across **78 species–antibiotic datasets** under **random,
  phylogeny-aware and homology-aware folds**.
- **Calibrated abstention** — published for AMR at the **patient** level (mBio 2026,
  conditional inductive conformal prediction) and for MALDI-TOF spectra.
- **Lineage vs locus effects** — bugwas (Earle et al., *Nature Microbiology* 2016) separates
  lineage-level from locus-specific association signal across 17 antimicrobials in 3,144
  isolates.

### WHAT DOES IT FAIL TO ADDRESS?

Phase B killed six candidate gaps because they are already occupied (see
`REVIEW/novelty_stress_test.md` §2). What survived is **upstream of all of them**: the
literature has interrogated *models* extensively and the *labels those models are trained on*
barely at all.

Essentially every study in the matrix draws its phenotypes from the BV-BRC / PATRIC
`genome_amr` table. An audit of that table on 2026-12-28, via its public API and reproducible
from `scripts/bvbrc_ast_audit.py`, found:

| Measured property | Value | Why it matters |
| --- | ---: | --- |
| Total `genome_amr` records | **17,994,987** | — |
| Records with `evidence = "Computational Method"` | **16,408,483 (91.18 %)** | **These are predictions already made by a model** — the records carry `computational_method` (e.g. "AdaBoost Classifier") and even `computational_method_performance`. A cohort drawn from this table without filtering on `evidence` is mostly model output, and a model trained on it is partly learning to reproduce another model. |
| Records with `evidence = "Laboratory Method"` | 1,537,259 (8.5 %) | The genuinely usable subset |
| Laboratory records carrying a raw measurement | **62.38 %** | **37.6 % cannot be re-interpreted** under any chosen standard; their label must be taken as deposited |
| Distinct `testing_standard` values (laboratory records) | **33** | Free text, not a controlled vocabulary |

The `testing_standard` field is not merely heterogeneous, it is partly corrupt:

| Value | Records | Problem |
| --- | ---: | --- |
| `CLSI` | 575,344 | — |
| `clsi` | 60,397 | Case variant of the above, counted separately |
| `EUCAST` | 207,629 | — |
| `eucast` | 20,168 | Case variant |
| `CLSI, EUCAST` / `EUCAST, CLSI` / `EUCAST,CLSI` / `EUCAST and CLSI` | 5,942 / 473 / 467 / 180 | **Four spellings of one thing** |
| `clsi_meningitis` / `clsi_non-meningitis` | 5,879 / 6,770 | Context-dependent breakpoints for the same drug |
| `used breakpoint concentrations set in this publication` | 1,944 | **No standard at all** |
| **`Illumina NovaSeq PE150`** | **1,680** | **A sequencing platform in the breakpoint-standard field** |

The same free-text problem runs through the other provenance fields. `testing_standard_year`
spans **2009 to 2024**, with 184,102 records at 2021, 125,830 at 2018 and 29,508 at 2009 —
breakpoints that differ for the same drug. `laboratory_typing_method` mixes methods that do
not produce interchangeable categorical calls (Broth dilution 589,071; MIC 455,611 — itself a
measurement type rather than a method, so the two categories overlap; Disk diffusion 184,354;
Agar dilution 125,486) and contains **four spellings of one instrument** (`Vitek2 AST-GP67
cards`, `VITEK2`, `Vitek 2 Compact`, `Vitek_2-P607_card`).

Most seriously, **the label field itself is inconsistent**. `resistant_phenotype` takes these
values among laboratory records:

| Value | Records | Problem |
| --- | ---: | --- |
| `Susceptible` | 560,939 | — |
| `Resistant` | 282,010 | — |
| *(empty string)* | **85,482** | **A laboratory AST record with no phenotype at all** |
| `Intermediate` | 25,138 | — |
| `Nonsusceptible` | 3,355 | Not an S/I/R category; collapses I and R |
| `Reduced Susceptibility` | 116 | Fourth vocabulary for the same concept |
| `Susceptible-dose dependent` | 7 | A real CLSI category, present 7 times |
| `Ri` | 9 | Apparent data-entry error |
| `IR` | 1 | Apparent data-entry error |

Any study reporting "S/I/R" from this table has silently made undocumented decisions about how
to map nine label values onto three classes, and about what to do with 85,482 empty ones.

Breakpoint tables are revised annually (EUCAST is now at version 16, CLSI at M100 ED36:2026),
so a record's S/I/R call depends on which version was in force when it was tested. A published
review states directly that these discrepancies "generate label noise that substantially
affects supervised learning" and recommends that AST method, breakpoint standard and testing
date be mandatory metadata — a recommendation the field's own training resource does not meet.

**No study I could find quantifies how much of the reported performance of genome-based AMR
prediction is attributable to this label heterogeneity rather than to genuine genotype–
phenotype signal.** That is the gap.

### WHY DOES THAT MATTER CLINICALLY OR METHODOLOGICALLY?

1. **It bears on whether published accuracies mean what they appear to.** If a model is scored
   against an oracle assembled from four different standards, three AST methods and twelve
   years of breakpoint revisions, then some of its apparent error is disagreement between
   standards rather than model failure — and some of its apparent *success* may be the model
   learning which laboratory submitted which isolate.
2. **It is the one hazard that a better model cannot fix.** Architecture, splitting protocol
   and calibration are all downstream of the labels. The 2024 benchmark's careful
   phylogeny-aware and homology-aware folds do not protect against a heterogeneous oracle.
3. **It is decision-relevant.** A clinical laboratory in Europe reports against EUCAST. A model
   trained on a CLSI-dominated cohort and deployed against EUCAST reporting may be
   systematically miscalibrated in the direction that matters most — very major errors, where
   a resistant isolate is called susceptible.
4. **It is a reproducibility problem with a number attached.** The field cites the same
   resource repeatedly without reporting which slice of it was used.

### WHAT WILL RESISTNET ADD?

**Proposed contribution (to be locked in Phase D, not before):**

> A label-provenance-controlled reassessment of genome-based antimicrobial susceptibility
> prediction: quantifying how breakpoint-standard, AST-method and standard-year heterogeneity
> in the field's primary public training resource affects measured model performance, and
> establishing how much of that performance survives when labels are re-derived uniformly from
> raw MIC measurements under a single named standard and version.

Three components, each with an experiment:

1. **A provenance audit of the resource itself**, at the scale reported above — including the
   quantified circularity hazard (91.18 % computational-evidence records) that a cohort built
   without an `evidence` filter inherits.
2. **A controlled label-reconstruction experiment.** Train identical models, on identical
   splits, on (a) labels as deposited and (b) labels re-derived from raw MIC under one named
   standard and version — and report the difference in balanced accuracy, macro-F1, and
   clinically standard very-major-error and major-error rates.
3. **A cross-standard transfer experiment.** Train on CLSI-derived labels, evaluate on
   EUCAST-derived labels for the same isolates, and quantify the induced error — the
   deployment scenario a European laboratory actually faces.

### HOW WILL THE ADDITION BE EXPERIMENTALLY VERIFIED?

Every claim maps to an experiment and at least one table or figure; the full mapping is
Phase D's `experiments/RQ_MAP.md`. Baselines (catalogue, logistic regression on markers,
gradient boosting, rule-based, deep) are run on **identical splits under both labelling
regimes**, so that the label effect is separated from the model effect. Splits remain
clustered, temporal and leave-one-study-out, each reported alongside a naive random split, as
Phase C requires.

---

## 2. Prior-art novelty map (Protocol B5)

```
Briefings in Bioinformatics 2024 (bbae206)
  -> Benchmarks 4 ML methods + ResFinder across 78 species-antibiotic datasets
     under random / phylogeny-aware / homology-aware folds
  -> Does NOT question the labels. Takes PATRIC phenotypes as given. Never
     quantifies performance as a continuous function of genomic distance
     ("distance" appears zero times in its text).

PLOS Computational Biology 2018 (pcbi.1006258)
  -> 0.91 mean accuracy on 1,936 E. coli; 0.79 from population structure ALONE
  -> Establishes that lineage confounds accuracy. Does NOT examine label
     provenance; uses deposited phenotypes.

PLOS Computational Biology 2019 (pcbi.1007349)
  -> Performance varies by drug, dataset, resistance metric and species
  -> Closest prior work on evaluation reliability. Examines the effect of the
     resistance METRIC, but not of breakpoint-standard heterogeneity within a
     public resource, and not by re-deriving labels from raw MIC.
     [MUST BE READ IN FULL BEFORE THE CLAIM IS FIXED -- see open items]

bugwas / Earle et al., Nature Microbiology 2016
  -> Separates lineage effects from locus effects in bacterial GWAS,
     17 antimicrobials, 3,144 isolates
  -> ASSOCIATION TESTING, not predictive performance, and not label provenance.
     Must be cited; is not pre-emptive.

mBio 2026 (mbio.03431-25)
  -> Conformal abstention for AMR, per antibiotic and per label
  -> PATIENT-level inputs, not genome sequence. Establishes that calibrated
     abstention for AMR is not novel in itself.

GitHub sumaiyaamin/maskedabstain-amr (public, retrieval logs 2026-12-26/27)
  -> Publicly states: genomic distance vs confidence for abstention, coverage-VME
     trade-off, lineage-held-out evaluation. No results reported.
  -> THIRD-PARTY PUBLIC DISCLOSURE of the direction originally favoured here.
     DELIBERATELY AVOIDED. ResistNet uses no abstention mechanism and makes no
     distance-versus-confidence claim. (Student confirmed on 2026-12-28 that the
     repository's origin is unknown to them, so it is treated as third-party.)

GitHub Bishwanath20/Anti-microbial-resistance ("RAIDR")
  -> Conformal abstention on 6-mer random forests, clade split, expert relabelling
  -> Different design; no results; and its own README states its gene-presence
     features are "synthesised" rather than annotated. Recorded as a negative
     example, not used as a source or baseline.

Preprint: Klebsiella meropenem, BV-BRC records reclassified under CLSI M100-Ed36
  -> Re-derives labels from raw MIC "irrespective of the categorical label
     submitted with the record"
  -> NEAREST NEIGHBOUR TO THE PROPOSED CONTRIBUTION. Uses uniform reclassification
     as a METHODS CHOICE for one drug-bug pair. Does not measure the EFFECT of
     making that choice, and does not audit the resource.
     [MUST BE OBTAINED AND READ BEFORE PHASE D LOCKS -- highest-priority open item]

ResistNet (proposed)
  -> NEW: the label provenance of the field's primary training resource is
     measured, and its downstream effect on measured model performance is
     quantified under controlled labelling regimes.
  -> PROVED BY: the provenance audit (component 1), the paired
     as-deposited vs re-derived training experiment on identical splits
     (component 2), and the CLSI->EUCAST transfer experiment (component 3),
     reported with very-major-error and major-error rates.
```

---

## 3. Honest assessment of this direction's weaknesses

Recorded now, before any result exists, so they are not discovered later by a reviewer.

| Weakness | Severity | Current position |
| --- | --- | --- |
| **The *Klebsiella* meropenem preprint may already have done the core idea** for one drug–bug pair. | **HIGH** | Must be obtained and read before Phase D locks. If it measures the effect rather than merely applying the reclassification, this direction weakens substantially and may need re-scoping to the audit plus cross-standard transfer only. |
| The 2019 PLOS CB reliability paper may cover more of this than its abstract reveals. | **HIGH** | Full text is in hand (`PMC6743791`) and must be read in full, not skimmed. |
| **This is a negative / corrective result.** It says the field's numbers are partly artefactual. Editors sometimes receive such papers poorly. | MEDIUM | Mitigated by pairing the critique with a constructive deliverable: a provenance-controlled cohort specification and the measured size of the effect. A critique with a number is publishable; a complaint is not. |
| 37.6 % of laboratory records lack a raw measurement, so the re-derived-label cohort is smaller than the as-deposited one. | MEDIUM | The comparison must be run on the **intersection** — the subset where both labelling regimes are available — otherwise the label effect is confounded with a change of cohort. This is a design requirement, not a caveat. |
| Could be read as a data-curation paper rather than research. | MEDIUM | The measured downstream effect on VME/ME is the research content. If that effect turns out to be negligible, **that is the finding and it will be reported as such.** |
| Compute: 4 CPUs, 15 GB RAM, no GPU, ~61 GB disk. *E. coli* alone has 266,659 laboratory records. | MEDIUM | Cohort must be scoped in Phase C. Full assembly download for tens of thousands of genomes is not feasible on this disk budget; feature strategy must be chosen accordingly. |
| BV-BRC is a live database; counts will move. | LOW | Every count carries a UTC timestamp and the exact API query. |

---

## 4. Open items that must close before Phase D can lock the contribution

1. **Obtain and read the *Klebsiella* meropenem preprint** that reclassifies BV-BRC records
   under CLSI M100-Ed36. Highest priority.
2. **Read PLOS CB 2019 (`PMC6743791`) in full.**
3. ~~Read the 2026 *Frontiers in Microbiology* *E. coli* paper and check whether its 1,952-isolate
   cohort overlaps the 2018 PLOS CB 1,936-isolate cohort.~~ **CLOSED — see §5.** Paper read;
   the overlap question itself is UNRESOLVED and recorded as such.
4. Obtain the CMI 2022 external-validation paper and the 2021 *Briefings* data-resource paper
   (neither is open access in PMC).
5. ~~Confirm from the BV-BRC documentation how `testing_standard` and `measurement` are
   populated, and whether the computational-evidence records were themselves trained on the
   laboratory records.~~ **PARTIALLY CLOSED — see §5.** Field definitions obtained and they
   support our gate ordering; two documentation pages returned HTTP 403. The circularity
   question remains OPEN and inferred.

---

## 5. Resolution of open items 3 and 5 (2026-12-28)

### Item 3 — the 2026 *Frontiers in Microbiology* *E. coli* paper: READ

`10.3389/fmicb.2026.1842717`, "Utilizing whole genome sequencing data for machine learning
driven prediction of antibiotic resistance in *Escherichia coli*", Front. Microbiol. 28 April
2026, **Original Research, section Antimicrobials, Resistance and Chemotherapy** — that is,
the same journal *and the same section* this project targets for Paper 1. Full text read at
the publisher; the verbatim capture covered the Abstract and Methods and was truncated at
roughly 39,900 of 87,800 characters, so statements drawn from beyond that point are marked
below and are not quoted.

**What it does.** Phenotypes and assembly accessions taken **from BV-BRC**; reads from NCBI.
Ten antibiotics. Three feature types — SNPs (Snippy v4.6.0 against GCF_000005845.2, Gubbins
v3.4.3 recombination masking, MAF ≥ 1%, callable in ≥ 95% of samples), pan-genome gene
presence/absence (Bakta v1.11.4 + Panaroo v1.5.2), and canonical 11-mers (Jellyfish v2.3.1).
Top 1,000 features by |P_R − P_S|, selected **within the training set** "to avoid data
leakage". H2O deep learning, GBM, GLM and random forest, plus a stacked ensemble.
**Reported AUC 0.6691–0.9879**; gene-based 0.8936–0.9787, integrated 0.8888–0.9879.

**Why this paper matters to us more than any other.** It is a current, accepted paper in our
own target journal and section, reporting AUC up to 0.9879 — and **every one of the four
construction axes this project varies is unreported in it**:

| Axis | What the paper states |
| --- | --- |
| Labelling convention | Phenotypes "acquired from the BV-BRC database", taken as deposited. No re-derivation, no convention named. |
| Breakpoint standard (CLSI / EUCAST) | **NOT STATED** anywhere in the retrievable text. |
| Breakpoint version | **NOT STATED.** |
| Intermediate category | **NOT STATED.** The Discussion (summary only) describes the task as binary R/S and says it "did not incorporate MIC data". |
| Splitting | Random 60:40 via caret `createDataPartition`, plus 10-fold CV. No lineage-, phylogeny- or study-aware split. |

This is not a criticism of the authors' competence — the paper is careful about feature-selection
leakage specifically, which many are not. It is the point of our study: a 2026 paper in a Q1
journal can report an AUC of 0.9879 on BV-BRC-derived *E. coli* labels **without stating which
breakpoint standard or version produced those labels, or how Intermediate was handled**, and
be accepted. That is the gap, demonstrated rather than asserted, and it is the paper Paper 1's
Introduction should point at.

It also happens to use a **GLM** among its four learners, which is the baseline this project
has not attempted. That strengthens the case for reporting our GLM omission explicitly rather
than quietly, since a reader of this journal has recently seen one used on this exact task.

**Cohort-overlap question: UNRESOLVED, and recorded as such.** The Methods state "a benchmark
dataset comprising 1952 *E. coli* genomes"; Figure 1's alt text states 3,979 samples; the paper
does not reconcile the two. The 1,952 figure is close to the 1,936 strains of PLOS
Computational Biology 2018 (`10.1371/journal.pcbi.1006258`), which is suggestive of a shared
or derived cohort, but **neither paper's accession list was retrievable**, so the overlap
cannot be established and we do not claim it. What can be said without speculation is that
both draw *E. coli* from the same archive, which is the general cohort-overlap hazard this
field is known for.

### Item 5 — BV-BRC field population: PARTIALLY RESOLVED

The public API schema for the susceptibility collection was retrieved and read
(`https://www.bv-brc.org/api/doc/genome_amr`). Two further documentation pages — the AMR quick
reference and the docs index — returned **HTTP 403** and could not be read, so this resolution
is partial and the limitation is carried into both manuscripts.

**What the schema says, and it supports our gate ordering:**

- `measurement`: "Raw text representing MIC, **disk diameter**, PCR Ct, etc."
- `measurement_unit`: "µg/ml, **mm**, Ct, depending on measurement."
- `laboratory_typing_method`: "Disk diffusion, Broth microdilution, VITEK 2, etc.; **supports
  method-specific breakpoints**."
- `testing_standard`: "CLSI, EUCAST, CDC, WHO—defines breakpoint table."
- `testing_standard_year`: "Four-digit year of the breakpoint table used."
- `measurement_sign`: "<, >, = used with measurement_value for censored MICs."

So zone diameters in millimetres are an *expected* inhabitant of these fields, and the schema
itself nominates `laboratory_typing_method` as the field that determines which breakpoint
table applies. The gate ordering we adopted (method before unit) is what the schema implies.
What the schema does not anticipate is records where the two fields **disagree**, and we found
no acknowledgement of that in the documentation we could retrieve.

**A documentation/data mismatch, recorded because it bears on how far the documentation can be
trusted.** The schema lists the permitted values of `evidence` as "Phenotype, Genotype,
Literature, Comment". The values actually present are `Laboratory Method` (1,537,259) and
`Computational Method` (16,408,483). Our evidence filter is written against the data, not the
documentation.

**The circularity question remains OPEN.** The schema defines a separate field,
`computational_method` — "Pipeline label such as AMRFinderPlus, ResFinder, RGI; enables
provenance tracking when phenotype is predicted, not measured" — which confirms that
computational-evidence records are tool predictions. It does **not** state whether those tools
were trained on the laboratory records in the same archive. The circularity therefore remains
**inferred, not established**, and must be described that way. Our own filter removes those
records regardless, so nothing in this study depends on resolving it.
