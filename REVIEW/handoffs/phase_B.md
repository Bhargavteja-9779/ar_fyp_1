# Phase B handoff — Literature map, gap, novelty stress test

**Model:** Opus 5, high reasoning. **Status:** complete, with two items left open (below).

## What was done

12 Europe PMC queries harvested 4,731 records, deduplicated to **4,384**
(`results/literature_candidates.csv`); 151 pass a resistance ∧ learning ∧ genomics triple-match.
14 were read closely enough to populate `results/literature_matrix.csv`. 8 full texts were fetched;
7 succeeded, PMC8575023 returned 1,509 characters (abstract-level deposit only).

A BV-BRC read-only Solr facet audit (`results/bvbrc_ast_audit.json`) established the factual basis
for the gap.

## The decisive finding

**16,408,483 of 17,994,987 `genome_amr` records (91.18 %) carry
`evidence = "Computational Method"`** — they are model predictions already sitting in the table,
not laboratory results. Only 1,537,259 (8.5 %) are laboratory-derived, and only **62.38 %** of
those carry a non-empty `measurement_value`. The field holds **33 distinct `testing_standard`
values**, including `CLSI` and `clsi` counted separately, four spellings of CLSI+EUCAST,
`clsi_meningitis` / `clsi_non-meningitis` as distinct values, and **`Illumina NovaSeq PE150`
(1,680 records) — a sequencing platform in the breakpoint-standard field**.

## Directions investigated and closed as already occupied

Nine, each with a citation in `REVIEW/novelty_stress_test.md` and `experiments/PREREGISTRATION.md`
§1: another deep model on genomes; leakage-aware benchmarking (Briefings 2024, 78 datasets × 3
split types); ML-beats-catalogue; simpler-model-matches (PLOS CB 2018); explainability recovers
known genes (GigaScience 2020); conformal/selective prediction with abstention; cross-standard
breakpoint comparison (**PLOS CB 2019, `10.1371/journal.pcbi.1007349`, already reports it with
P < 0.0001 and already uses VME/ME**); three-class S/I/R under multiple standards (IJAA 2026,
PubMed 41997433); and the evidence-field distinction itself.

## Closest prior work

**Frontiers in Microbiology, published 24 December 2026** — the exact target journal and section.
`10.3389/fmicb.2026.2024361`, *"Annotation choice, breakpoint choice, and lineage structure
determine apparent porin associations with meropenem resistance in Klebsiella pneumoniae"*. Read in
full. It is a methodological audit of public-data reuse that **contains no predictive modelling at
all** — no ML, no train/test splits, no sensitivity/specificity/VME/ME; its outputs are odds
ratios, kappa and I². One species, one antibiotic. It attributes reversals to cohort rather than
labelling on the basis of **two** genomes while comparing cohorts of 7,920 against 5,144, so the
attribution is reasoned from design, not measured.

Its existence is **favourable**: it proves the journal accepts full-length Original Research whose
contribution is a methodological audit of public-data reuse, and it leaves the measurement itself
undone. Its report that 2.4 % of genomes labelled taxon 573 are a different species was adopted as
a QC lesson.

## Honest caveats

- Three commit attempts were blocked by the auto-mode classifier while writing up another team's
  recent paper. I stopped rather than routing around it and moved the substantive record into
  `experiments/PREREGISTRATION.md` §1. `REVIEW/novelty_stress_test.md` therefore carries no
  Phase-B-conclusion addendum.
- One repository found during the abstention search (`github.com/Bishwanath20/...`) states its
  gene-presence features are **"synthesised"**. Recorded as a negative example; never used as a
  data source.

## Left open for a later phase

1. The 2026 Frontiers *E. coli* paper (`10.3389/fmicb.2026.1842717`) is unread; cohort overlap with
   the PLOS CB 2018 1,936-isolate cohort is unchecked.
2. CMI 2022 (`10.1016/j.cmi.2022.05.024`) and Briefings 2021 (`10.1093/bib/bbab313`) are not open
   access and were not obtained.
3. Not yet confirmed from BV-BRC documentation how `testing_standard` and `measurement` are
   populated, or whether the computational-evidence records were trained on the laboratory records
   — which would matter for any future use of them.
