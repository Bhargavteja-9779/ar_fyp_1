# Novelty Stress Test — hostile editor at Frontiers in Microbiology

| Field | Value |
| --- | --- |
| Semester | WINSEM2026-27 |
| Class number | VL2026270505365 |
| Course code | BCSE498J |
| Project title | ResistNet: Decoding Antibiotic Resistance Directly from Bacterial DNA |
| Student | 20118 - RAGAVAN K |

**Phase:** B — Literature, gap and novelty
**Model:** `claude-opus-5`, high effort
**Status:** **IN PROGRESS — NO CONTRIBUTION HAS SURVIVED YET.**
**Date:** 2026-12-28 (UTC)

---

## Why this document is blunt

The protocol requires that directions be discarded and recorded when the evidence is damning.
Phase B found that the field is substantially more saturated than the project title assumes,
and that **several of the obvious contributions are already published — one of them in the
primary target journal itself**. This document records what was killed and why, so that no
discarded direction is quietly revived later.

No contribution is proposed in this document. Proposing one is Phase D's job, and it may not
happen until a direction survives.

---

## 1. What exists (verified by reading, not by search snippet)

| Paper | What it establishes | Consequence |
| --- | --- | --- |
| **Briefings in Bioinformatics 2024**, `10.1093/bib/bbae206` — *Assessing computational predictions of AMR phenotypes from microbial genomes* (full text read) | Benchmarks 4 ML methods (Kover, PhenotypeSeeker, Seq2Geno2Pheno, Aytan-Aktug) + an ML baseline + rule-based ResFinder 4.0 across **78 species–antibiotic datasets** from PATRIC, under **three splitting methods: random folds, phylogeny-aware folds and homology-aware folds**, with F1-macro primary and clinically oriented negative-class metrics. | **Kills the leakage-aware-benchmark contribution outright.** |
| **PLOS Computational Biology 2018**, `10.1371/journal.pcbi.1006258` — *Prediction of antibiotic resistance in E. coli from large-scale pan-genome data* (full text read) | 1,936 *E. coli*, 11 compounds, gradient boosted trees, **average accuracy 0.91** (range 0.81–0.97). And critically: **average accuracy 0.79 from population-structure information alone.** | **The field's own published proof that high accuracy can come from lineage, not mechanism.** |
| **PLOS Computational Biology 2019**, `10.1371/journal.pcbi.1007349` — *Evaluation of parameters affecting performance and reliability of ML-based AST* (abstract + author summary read) | Meta-analysis over 7 *N. gonorrhoeae* datasets plus *K. pneumoniae* and *A. baumannii*; shows performance varies by drug, dataset, resistance metric and species. | Occupies much of the "evaluation reliability" argument. |
| **Frontiers in Cellular and Infection Microbiology 2021**, `10.3389/fcimb.2021.610348` — *Learning From Limited Data* (abstract read) | States that limited data "can result in overestimation of model performance" and addresses best-practice training/evaluation. | Occupies part of the overestimation argument — **and sits in a fallback target journal.** |
| **GigaScience 2020**, `10.1093/gigascience/giaa110` — *Interpreting k-mer-based signatures* (abstract read) | Interpretable k-mer signatures for *K. pneumoniae* recoverable as genuine resistance determinants, with claimed state-of-the-art performance. | Occupies k-mer interpretability. |
| **Bioinformatics 2022**, `10.1093/bioinformatics/btab681` (abstract read) | LR/SVM/RF/CNN across three encodings, trained on a large dataset and **evaluated on an independent public dataset**. | "We externally validate" is **not** novel on its own. |
| **Frontiers in Microbiology 2026**, `10.3389/fmicb.2026.1842717` | *E. coli*, **1,952 isolates**, gene + SNP + k-mer features, 10 antibiotics. | **Nearest neighbour, in the primary target journal, published in 2026.** |
| **Int. J. Antimicrobial Agents 2026** (PII S0924857926000968; DOI not verified) | *K. pneumoniae*, **5,239 strains across three geographically and temporally diverse cohorts**, 11 antibiotics. | Sets the current bar for cross-cohort evidence. |
| **mBio 2026**, `10.1128/mbio.03431-25` — *Confidence-based prediction of antibiotic resistance at the patient level* | **Conditional inductive conformal prediction with abstention** for AMR, per antibiotic and per label. | **Abstention for AMR is already published** — at the patient level, not from genome sequence. |
| **arXiv 2509.23552** — *Fusing Sequence Motifs and Pan-Genomic Features … Explainable Lightweight 1D CNN-XGBoost Ensemble* | A hybrid CNN+gradient-boosting ensemble on pan-genomic features, with explainability. | **"CNN + XGBoost on pan-genome features with SHAP" is not novel.** |

Reproducible search behind this: `scripts/literature_harvest.py` → 4,384 de-duplicated Europe
PMC records from 12 structured queries; **151** pass a resistance ∧ learning ∧ genomics
title filter.

---

## 2. Directions considered and KILLED

### 2.1 ❌ "ResistNet: a deep model predicting AST phenotype from genomes" — the project's own default
**Verdict: DEAD ON ARRIVAL.**
At least 151 papers do this. The target journal published one in 2026 with 1,952 isolates and
exactly the gene/SNP/k-mer feature union. A reviewer would not need to look further than the
journal's own archive. *Not revivable.*

### 2.2 ❌ A leakage-aware / population-structure-aware evaluation benchmark
**Verdict: DEAD.** This was the direction I was initially most confident in. The 2024
Briefings benchmark does it at 78 species–antibiotic combinations with phylogeny-aware **and**
homology-aware folds, in a higher-impact journal. Anything I can run on 4 CPUs would be a
strict subset. *Not revivable.*

### 2.3 ❌ "Catalogue tools are already enough / learned models beat ResFinder"
**Verdict: DEAD as a contribution, MANDATORY as a baseline.** The 2024 benchmark already
quantified it: ML best in 64 % of combinations, ResFinder best in 19 %, tied in 17 %, and
ResFinder unable to assess 13/78 combinations for want of a catalogue. The comparison must
still be *run*, but it cannot be *claimed*.

### 2.4 ❌ "A simpler model matches the deep one"
**Verdict: DEAD as novelty, MANDATORY as an experiment.** The 2018 PLOS CB paper already
showed gradient boosted trees beating alternatives, and 0.79 accuracy from population
structure alone. Protocol B4 requires me to run logistic regression on marker
presence/absence regardless, and I will. It is a control, not a finding.

### 2.5 ❌ Explainability: "attributions recover known resistance genes"
**Verdict: DEAD as a headline.** GigaScience 2020 did k-mer signature interpretation, VAMPr
(PLOS CB 2020) did explainable variant features, and arXiv 2509.23552 pairs a CNN-XGBoost
ensemble with explainability. Retained only as a *validation* experiment with a number, never
as a contribution.

### 2.6 ⚠️ Conformal / selective prediction with abstention for genome-based AMR
**Verdict: SEVERELY COMPROMISED — see §3. Not killed on published prior art alone, but no
longer safe to adopt without the student's input.**

Published prior art alone would have left a narrow opening: conformal abstention for AMR is
published at the **patient** level (mBio 2026) and for **MALDI-TOF** spectra, but not, as far
as I could verify, for genome-based prediction using *distance to the training phylogeny* as
the abstention signal. The 2024 benchmark never quantifies performance as a continuous
function of genomic distance — the word "distance" does not appear in its text at all; it uses
three discrete splitting regimes instead.

**That opening is real but narrow, and it is now also publicly claimed by a third party.**

---

## 3. 🔴 Prior-disclosure problem found on 2026-12-28 — must be resolved before Phase D

While running the protocol's B5 prior-art defence, I found two public GitHub repositories.
One of them is a problem.

### `github.com/sumaiyaamin/maskedabstain-amr` (HTTP 200, public, 0 stars, 19 commits)

Repository description, verbatim:
> "Selective prediction (abstention) for genome-based antibiotic resistance under lineage-held-out evaluation"

Its README states a research question that is **substantially the one I was converging on**:
whether genomic distance adds value beyond prediction confidence in reducing very major
errors under lineage-aware evaluation, and whether combining both signals improves the
coverage–VME trade-off. It explicitly frames confidence-based abstention as "the strong
baseline" and states, verbatim:
> "This is not claimed to be the first AMR predictor with abstention (decision D-007)."

**What makes this urgent rather than merely interesting:**

| Observation | Why it matters |
| --- | --- |
| The README references a **"2026-12-27 retrieval log"** and a **"2026-12-26 probe run"** — i.e. yesterday and the day before today's date | This is live, concurrent work, not old prior art |
| Its status is **"Stage 1 is complete… no prediction, abstention, or Stage 3 experiment has begun"**, with a provisional candidate of **E. coli–ciprofloxacin** | That is *precisely* the stage this project is at |
| It uses numbered decision records (**"decision D-007"**), explicit non-directional framing, provisional-candidate language, and an `ERROR_BUDGET.md` | Structurally characteristic of an agent-driven research protocol much like this one |
| Candidate A genome-readiness audit: **4,364 binary-eligible BioSamples, 4,093 assembly-listed, 4,093 unique assembly accessions**, plus a 25-accession controlled retrieval batch | Same data source and same cohort-construction approach this project would take |
| No paper, preprint, DOI or licence shown | So it confers no citable priority, but it *is* public disclosure |

**Interpretation, stated as inference and not as fact:** this is most likely either (a) another
session belonging to the same student, (b) a classmate running the same or a similar
assignment, or (c) an unrelated third party who independently converged. I cannot determine
which from the repository alone, and I will not guess.

**Why I stopped instead of proceeding:**
- If (a), we are duplicating effort and the two efforts should be merged, not run twice.
- If (b) or (c), then adopting this contribution means building, in public, the thing someone
  else publicly staked two days earlier. Even with independent code, a reviewer or examiner
  who finds that repository would reasonably question originality, and the project's
  integrity rules make that an unacceptable risk to absorb silently.

**This is the one question I am escalating to the student.** Everything else in Phase B
continued without it.

### `github.com/Bishwanath20/Anti-microbial-resistance` ("RAIDR") — different design, and a warning

Conformal abstention over per-antibiotic random forests on 6-mer fingerprints (4,096
features), *K. pneumoniae*, BV-BRC data, clade-based train/test split, expert-relabelling
loop. It does **not** use genomic distance as the abstention signal and reports **no results**
("Report the numbers from your own run").

It also carries a caveat worth recording for a different reason: its README states that its 30
gene-presence features are **"synthesised"** from k-mer fingerprints and the CARD gene-family
list rather than produced by real RGI annotation. That is exactly the class of fabricated
feature this project's rules forbid. **Noted as a negative example, and as evidence that
public repositories in this space contain non-real features — they must never be used as a
data source or as a baseline without reimplementation.**

---

## 4. Hostile-editor questions, answered honestly as of now

| Question | Honest answer |
| --- | --- |
| Is the contribution incremental? | **At present there is no contribution.** Every obvious one is taken. |
| Is it a known architecture on a known dataset? | That is exactly what the default ResistNet would be, which is why §2.1 is dead. |
| Does a catalogue lookup already solve this at comparable accuracy? | Partly, and it is *better* than ML on divergent genomes (2024 benchmark). It must be run as a baseline. |
| Could logistic regression on known markers match it? | Plausibly. Will be run. The 2018 result (0.79 from population structure alone) suggests the bar for "a trivial model does well" is high. |
| Is the gap real or constructed? | The *divergent-genome* gap is real and stated by the field's own benchmark in its abstract. The *method* that closes it is not yet chosen, and one candidate is compromised by §3. |
| Is this engineering rather than research? | A hybrid routing/abstention system risks reading as engineering. Any surviving direction must produce a scientific finding, not just a working system. |
| Is the evaluation protocol strong enough? | It will have to match the 2024 benchmark's protocol to be comparable, which is a high bar for 4 CPUs and no GPU. |
| Could the improvement vanish under proper testing? | Yes — and under phylogeny-aware splits the published F1-macro drops from ≥0.8 in 81 % of cases to 50 %. Any gain must be demonstrated *in that regime*, not the random one. |
| Is the dataset too small / leaky? | Leakage risk is the field's central hazard. Phase C must address it before any training. |
| Does the contribution hold outside one dataset? | Unknown. The IJAA 2026 bar is three independent cohorts; a single-cohort result will look thin against it. |

---

## 5. What Phase B still has to do before Phase D can start

1. **Resolve §3** — blocked on the student.
2. Read in full: the 2019 PLOS CB reliability paper, the 2021 Briefings data-resource paper
   (not OA in PMC — needs another route), the CMI 2022 external-validation paper (not OA), the
   2026 Frontiers *E. coli* paper, the IJAA 2026 *K. pneumoniae* paper, and mBio 2026.
3. Verify whether the 2026 Frontiers *E. coli* cohort (1,952 isolates) overlaps the 2018 PLOS
   CB cohort (1,936 isolates) — the near-identical sizes need checking, and if they are the
   same cohort that is itself a finding about this literature.
4. Only then write the prior-art novelty map (B5) and propose a direction.

**If no direction survives, the direction will be changed, and that will be reported — not
worked around.**
