# Pre-Registration — ResistNet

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

**Phase:** D — Contribution and experiment design
**Model:** `claude-opus-5`, high effort
**Timestamp (UTC):** 2026-12-28
**Status:** LOCKED. Any change after this point is logged in `REVIEW/protocol_deviations.md`
with its reason.

> **No experimental result exists at the time of writing.** Nothing in this document was
> chosen after seeing an outcome. Seeds, metrics, splits and statistical tests are fixed below.

---

## 1. The contribution, stated precisely

Genome-based prediction of antimicrobial susceptibility is trained and evaluated on public
archive records whose phenotype labels are produced under different breakpoint standards,
different standard years, and different AST methods, and whose "intermediate" category is
handled in mutually incompatible ways across the literature. Building a cohort from such a
resource requires a series of choices, and each choice changes **both** which genomes enter the
cohort **and** what label each genome carries.

**ResistNet measures how much of the reported performance of genome-based susceptibility
prediction is attributable to those choices rather than to genotype–phenotype signal, and
separates the two effects by construction.**

The separation is the methodological core. A naive comparison of "labels as deposited" against
"labels re-derived from raw MIC" confounds two different things, because the two conventions
admit different sets of genomes: records lacking a usable quantitative MIC exist under the
first convention and vanish under the second. ResistNet therefore evaluates on a **fixed genome
set** — the intersection on which every labelling convention is defined — so that the labelling
rule is the only thing that varies. The cohort-membership effect is then measured separately,
by holding the labelling rule fixed and varying cohort admission.

This yields a two-way decomposition:

| Effect | How it is isolated |
| --- | --- |
| **Label-derivation effect** | Fixed genome set; labelling convention varied |
| **Cohort-membership effect** | Fixed labelling convention; cohort admission rule varied |
| **Interaction** | Full factorial over both, where sample size permits |

**What is deliberately not claimed.** That breakpoint standard choice affects measured
performance is established (PLOS Computational Biology 2019, `10.1371/journal.pcbi.1007349`).
That three-class S/I/R evaluation under several standards is feasible is established (IJAA
2026). That label and cohort decisions change *association* estimates for resistance
determinants is established (Frontiers in Microbiology 2026, `10.3389/fmicb.2026.2024361`).
ResistNet cites all three as prior work. Its contribution is the decomposition in the
**predictive** setting, with clinically standard error rates, which those studies do not
address.

**Banned phrasing in all outputs:** "improves performance", "novel framework", "robust and
efficient" without specifics, "state-of-the-art" without a verified benchmark table.

---

## 2. Central hypothesis

> **H0 (null, to be tested):** The choice of label-derivation convention has no effect on
> measured predictive performance once the genome set is held fixed.
>
> **H1:** Label-derivation convention materially changes measured predictive performance on a
> fixed genome set, and the magnitude of that change is comparable to or larger than the
> differences typically reported between competing model architectures in this field.

H1 is falsifiable and may fail. **If the decomposition shows the label effect is negligible,
that is the finding and it will be reported as the headline result**, with the ablation and
the confidence intervals that establish it. The project does not depend on H1 being true.

---

## 3. Research questions and their one-to-one experiment mapping

Full mapping, including table and figure assignments: `experiments/RQ_MAP.md`.

| RQ | Question | Experiment | Primary output |
| --- | --- | --- | --- |
| **RQ1** | What is the label provenance of the public resource this field trains on, and what fraction of its phenotype records are not laboratory-derived? | E1 — resource audit | Table 1, Figure 1 |
| **RQ2** | On a fixed genome set, how much does measured performance change across label-derivation conventions? | E2 — paired label decomposition | Table 2, Figure 2 |
| **RQ3** | Holding the labelling rule fixed, how much does cohort-admission rule change measured performance? | E3 — cohort decomposition | Table 3, Figure 2 |
| **RQ4** | How do the three incompatible "intermediate" conventions compare on identical data and splits, and what happens to near-breakpoint isolates specifically? | E4 — intermediate-convention comparison and near-breakpoint stratification | Table 4, Figure 3 |
| **RQ5** | Does the magnitude of these effects exceed the difference between model families on the same data? | E5 — model-family comparison under each convention | Table 5, Figure 4 |
| **RQ6** | Do the effects hold under leakage-controlled splits, and how much does each split regime change them? | E6 — split-regime sweep | Table 6, Figure 5 |

---

## 4. Pre-specified experiment set

### E1 — Resource audit
Read-only characterisation of the phenotype resource: evidence-type composition, breakpoint
standard, standard year, AST method, measurement availability, and phenotype vocabulary.
Already partially executed and committed (`results/bvbrc_ast_audit.json`,
`scripts/bvbrc_ast_audit.py`). To be extended with per-drug–bug-pair breakdown.

### E2 — Paired label decomposition (**the core experiment**)
Fixed genome set = the intersection on which all conventions are defined. Labelling
conventions compared:
- **L1** categorical label as deposited
- **L2** re-derived from raw MIC under CLSI M100 ED36
- **L3** re-derived from raw MIC under EUCAST v16
- **L4** re-derived using the standard each record itself names, where named

Identical features, identical splits, identical hyperparameter budget throughout.

### E3 — Cohort decomposition
Labelling rule fixed at L2. Cohort-admission rules varied: all laboratory records; records
with usable quantitative MIC; records naming a standard; single-standard records; QC-passing
assemblies only.

### E4 — Intermediate-convention comparison
On the fixed genome set: **I excluded**, **I merged to R**, **I merged to S**, and
**three-class S/I/R**. Plus a stratified analysis of performance by distance from the
breakpoint in doubling dilutions, using raw MIC where available.

### E5 — Model-family comparison
Run under each convention so that the label effect and the model effect are on the same scale.

### E6 — Split-regime sweep
Every result above reported under **four** split regimes: naive random, clustered
(population-structure-aware), temporal, and leave-one-study-out.

### E7 — Robustness
Reduced training-set size, class-imbalance manipulation, assembly-quality degradation,
exclusion of dominant studies.

### E8 — Computational cost
Parameters, training time, inference latency and throughput, peak memory, CPU-only
feasibility. Measured on the actual hardware and reported with it.

### E9 — Error analysis
By drug, by species, by lineage, by assembly quality, by breakpoint proximity, and by whether
the record's own standard matches the one used to derive its label.

### E10 — Attribution validation
Whether learned feature importance recovers known determinants, scored quantitatively against
a reference catalogue. Reported as a validation number, not as a contribution.

---

## 5. Baselines — all run, none weakened

Identical preprocessing, identical splits, identical tuning budget. Deviations from any
original implementation are documented.

1. Majority-class / prevalence baseline
2. **Catalogue-based baseline** (the clinical incumbent) — executed, not cited
3. Logistic regression / elastic net on curated marker presence–absence
4. Gradient boosting on gene-presence or k-mer features
5. Interpretable rule-based baseline (set-covering-machine style)
6. Standard deep baseline (CNN or MLP on the same features)
7. Pretrained genomic language model embeddings plus a head — **compute permitting; if it is
   not run, that is stated as a limitation, not quietly omitted**
8. ResistNet (the decomposition framework itself)

---

## 6. Metrics — fixed now

**Primary:** balanced accuracy; macro-F1; **very major error rate** (resistant called
susceptible) and **major error rate** (susceptible called resistant) — the clinically standard
AST error metrics.
**Secondary:** ROC-AUC, PR-AUC, MCC, per-drug breakdown, calibration (ECE, Brier, reliability
diagrams).
**Never reported alone:** raw accuracy on imbalanced drug–bug pairs.

All metrics reported with 95 % confidence intervals.

---

## 7. Statistics — chosen from the design, before any result

| Comparison | Test | Unit of analysis |
| --- | --- | --- |
| Convention A vs B, same genomes, same split | **Paired Wilcoxon signed-rank** across drug–bug pairs | drug–bug pair |
| Paired predictions, same isolates | **McNemar** | isolate |
| Two AUCs on the same data | **DeLong** | isolate |
| Any single metric | **Bootstrap CI**, 2,000 resamples, seed fixed | isolate |
| Across drugs | **Benjamini–Hochberg** correction | family of drug–bug pairs |

For every test reported: test name, rationale, assumptions, unit of analysis, n, statistic,
p-value, effect size, confidence interval. **No significance claim without the output.**

**Seeds:** 5 independent runs for every stochastic method, seeds fixed in advance as
`[20118, 20119, 20120, 20121, 20122]` (derived from the student register number, so they are
not chosen post hoc). Mean ± SD and 95 % CI reported. **The best run is never reported alone.**

---

## 8. Leakage controls — mandatory, enforced by tests

1. Clustered splitting by genomic similarity; **unit test asserting zero cluster overlap
   across splits**.
2. Near-duplicate detection and removal.
3. Study/BioProject-aware splitting; leave-one-study-out as a regime.
4. Temporal splitting by collection year.
5. All preprocessing — feature selection, normalisation, vocabulary construction — fitted
   **inside** the training fold only.
6. **Phenotype records that are not laboratory-derived are excluded**, so that no model is
   trained against another model's predictions.
7. **Species verification from sequence**, not from the archive's taxon label. Prior work
   reports that a small percentage of genomes carrying a given taxon label are a different
   species; this project verifies rather than assumes.

---

## 9. What would falsify or sink this project

Recorded in advance:

- The label effect is negligible on the fixed genome set → H1 falsified; reported as the
  finding.
- The fixed intersection is too small for adequate power → reported with the achieved power;
  the design moves to the largest drug–bug pairs only, and the limitation is stated.
- Raw measurement coverage proves too sparse per drug–bug pair to re-derive labels → the study
  reduces to E1, E3, E4 and E6, and the reduction is declared.
- Compute proves insufficient for the deep and language-model baselines → those baselines are
  reported as not attempted, with the reason.

---

## 10. Known constraints at lock time

- **Hardware:** 4 CPU cores, ~15 GB RAM, **no GPU**, ~61 GB usable disk. Scoping decisions
  follow from this and are recorded in the dataset card.
- **Journal requirement:** the target journal requires that computational studies of public
  data include appropriate validation. External validation on a cohort not used for training
  is therefore a requirement of this design, not an optional extra.
- **Data statement:** all data are public archive records; the manuscript will cite accessions,
  per the student's confirmed instruction.
