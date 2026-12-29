# Phase I — adversarial review, rounds 1–5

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

Each round reads the manuscripts from one reviewer's standpoint and looks for a different
class of failure. A finding is only recorded if it would change the paper. Severity:
**BLOCKER** (cannot submit), **MAJOR** (would draw a major-revision), **MINOR**.

---

## Round 1 — Statistician

**1.1 BLOCKER. The headline *p*-values are uncorrected for multiplicity.**
`aggregate_results.py` applies Benjamini–Hochberg within each family of comparisons, and says
so. But Section 3.6's *p*-values come from `paired_regime_analysis.json`, and
Sections 3.3–3.5 now come from `paired_construction_effects.json` — **neither applies any
correction.** The paper reports *p* < 2×10⁻¹⁶ from a family of tests without saying how many
tests the family holds. The effect sizes are large enough that correction will not change a
conclusion, which is exactly why there is no excuse for omitting it.
*Disposition: add BH to both scripts, report q-values, state the family size.*

**1.2 MAJOR. The 93 paired cohorts are not independent, and the test assumes they are.**
A paired Wilcoxon over 93 cohorts treats them as 93 independent observations. They are not:
*E. coli* contributes 690 of 2,170 table rows, and several antibiotics within one species draw
on overlapping genome sets. The true number of independent units is nearer the **8 species**
than the 93 cohorts. The nominal *p*-value is therefore anticonservative.
*Disposition: disclose, and add a species-level sensitivity analysis — collapse to one value
per species and re-test. If the conclusion survives n = 8, say so; if it does not, the claim
must be weakened.*

**1.3 MINOR. "A factor of 2.5 to 3.5" is a ratio of two means, with no interval.**
0.1722/0.0700 = 2.46 and 0.1710/0.0493 = 3.47, so the range is right, but a ratio of
small differences is unstable and no uncertainty is attached.
*Disposition: report the paired difference with a CI as the primary quantity; keep the ratio
as a gloss, not a result.*

---

## Round 2 — Clinical microbiologist

**2.1 MAJOR. The paper never says plainly that none of these models is usable clinically.**
Very major error runs 0.24–0.46. A VME of 0.24 means a quarter of resistant isolates are
reported susceptible. Regulatory expectations for an AST device are in the low single digits.
A clinical reader reaching Section 3.6 could mistake "0.79 balanced accuracy" for a promising
result. The paper's own framing — that this is a measurement study, not a predictor — does not
discharge the obligation to state the absolute level.
*Disposition: state it, in the Discussion and the Abstract's conclusion.*

**2.2 MAJOR. The VME comparison across Intermediate rules has a moving denominator.**
VME is (resistant isolates called susceptible) / (resistant isolates). `merge_to_r` reclassifies
every Intermediate isolate as Resistant, so it **enlarges the denominator** with isolates that
are, by definition, near the breakpoint and easier to call non-susceptible. Section 3.7
concludes `merge_to_r` is "best on VME" without noting that the metric is not computed over
the same set of isolates under each rule. The ranking inversion is real, but its stated
explanation is incomplete and partly wrong.
*Disposition: state the denominator change; recompute VME restricted to isolates that are
Resistant under ALL three rules, and report whether the inversion survives.*

**2.3 MINOR. Non-meningitis as the default site is reasonable but unvalidated.**
Declared in §2.3 and in Limitations, with meningitis "retained as a sensitivity arm" — but no
sensitivity result is reported anywhere.
*Disposition: either report it or stop calling it a sensitivity arm.*

---

## Round 3 — Machine-learning methods reviewer

**3.1 MAJOR. Four of eight pre-registered baselines were never attempted**, including the
pretrained genomic language model. The paper does not say so.
*Disposition: state it in Limitations with the reason (compute), not only in the repository.*

**3.2 MAJOR. No hyperparameter selection is described.** Three model families are compared on
fixed settings. A reviewer will ask whether the ranking among them is an artefact of
untuned defaults. The paper's claims do not depend on the ranking among trained models — but
it reports those rankings, so it inherits the question.
*Disposition: state that settings were fixed a priori and not tuned, and that no claim is made
about which model family is better.*

**3.3 MINOR. Gene presence/absence only.** Already in Limitations, correctly framed as making
absolute errors pessimistic while leaving relative effects unbiased. No change.

---

## Round 4 — Data-provenance reviewer

**4.1 BLOCKER. Paper 1 §2.1 asserts something the project's own evidence disproves.**
It states that where the testing method and the measurement unit disagree, "**the unit field is
the one that is wrong**", and builds the admission rule on that. D-012 established that this is
true for 75.5% of the adjudicated disputed records and **false for 22.8%**, where the values
are genuine MICs on the gradient-diffusion scale and the *method* field is wrong. Paper 1
therefore contradicts Paper 2, and contradicts `results/method_field_adjudication.json`.
*Disposition: rewrite §2.1. The rule stands — it is conservative — but it must be described as
conservative rather than correct, with the 6,502 discarded genuine MICs named as its cost.*

**4.2 MAJOR. The cost of that rule is absent from Limitations.** A reader cannot weigh an
exclusion they are not told about.
*Disposition: add.*

**4.3 MINOR. "37% of the genomes" (§3.4) is computed from median cohort sizes**
(2,106 → 1,336), not from a genome count. The quantity is a median shrinkage, not a discard
fraction over the dataset.
*Disposition: reword to what was measured.*

---

## Round 5 — Handling editor

**5.1 BLOCKER. Section 4 Discussion is a placeholder** reading "*Pending Section 3.*"
Section 3 exists. This cannot be submitted.

**5.2 BLOCKER. The reference list is "*To be completed with the manuscript.*"**
The Introduction makes specific attributions — a 2026 *E. coli* study in this journal, prior
leakage work, CLSI/EUCAST discrepancy quantification — none of which are citable as written.

**5.3 MAJOR. Data availability is internally inconsistent.** §5 says accession lists "are
included with the submission" and that derived data is available on request. `data/accessions`
exists in the repository, but the repository is private, so "included with the submission"
must mean the files travel with the manuscript. That needs to be true at submission time.
*Disposition: verify the accession files are complete and name them explicitly.*
