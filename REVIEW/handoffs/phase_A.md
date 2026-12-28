# Handoff — Phase A → Phase B

**Phase:** A — Journal discovery and verification
**Model run:** `claude-opus-5`, high effort
**Intended model per routing table:** Opus 5, high effort — **matches**
**Model-fallback note:** the session is configured for `claude-opus-5-6`; the runtime served
`claude-opus-5`. This was not requested. It is logged here as the protocol requires. Because
Phase A is specified to run on Opus 5, no rerun is needed.
**Completed:** 2026-12-28 (UTC)

---

## What was decided

| Decision | Value |
| --- | --- |
| **Primary target** | **Frontiers in Microbiology**, section *Antimicrobials, Resistance and Chemotherapy* — Q1 (PARTIAL), JIF 5.8, median submission→acceptance **61 d** (n=374) |
| **Fallback 1** | Frontiers in Cellular and Infection Microbiology — Q1, JIF 5.5, median **72 d** (n=377) |
| **Fallback 2** | Frontiers in Bioinformatics — Q1, JIF 3.6, median **70 d** (n=379) |
| **Paper 1 article type** | Original Research, 12,000 words, APC CHF 3,250 |
| **Paper 2 (conditional)** | Frontiers in Bioinformatics, "Technology and Code" |
| **Pool size screened** | 45 journals measured (protocol minimum: 12) |

## Files produced

| File | What it is |
| --- | --- |
| `journal_selection/selected_journal.md` | Primary target record + both fallbacks, with rejection risks |
| `journal_selection/journal_comparison.md` | 45-candidate comparison and screening against every hard constraint |
| `journal_selection/journal_verification.md` | Every claim with source, access date and confidence label |
| `journal_selection/paper_portfolio.md` | Provisional two-paper split; conditions for abandoning it |
| `journal_selection/evidence/pubmed_timelines.json` | Raw per-article Received/Accepted records, 38 journals |
| `journal_selection/evidence/pmc_timelines_filtered.json` | Same for ASM / Microbiology Society titles, PARTIAL confidence |
| `journal_selection/evidence/submission_to_acceptance.{csv,md}` | Machine-generated tables; the source of every timeline number in every Phase A document |
| `scripts/journal_timeline_audit.py` | PubMed timeline audit (reproducible) |
| `scripts/epmc_timeline_audit.py` | PMC gap-filler for publishers that deposit no PubMed history dates |
| `scripts/asm_timeline_fix.py` | DOI→PubMed publication-type join, written after finding an artefact in the ASM figures |
| `scripts/make_journal_tables.py` | Table generator |
| `scripts/literature_harvest.py` | Europe PMC prior-art harvest (12 queries) |
| `results/literature_candidates.csv` | 4,384 de-duplicated candidate records — **candidate pool only, unverified** |
| `results/literature_harvest_manifest.json` | Queries, counts, provenance |

## What Phase B must not break

1. **The 12,000-word envelope and the required section order** of Frontiers Original Research
   (Abstract / Introduction / Materials and Methods / Results / Discussion). Phase B's scoping
   must fit the experiment set inside it.
2. **The journal's written validation requirement.** Frontiers states that manuscripts
   "primarily comprising computational studies of public data, must include appropriate
   validation". ResistNet is exactly that. **External validation on a cohort not used in
   training is now a hard design constraint**, not an optional robustness extra. Phase C and D
   must deliver it.
3. **The scope exclusion.** The journal excludes work focused solely on clinical aspects of
   disease, treatment outcomes, patient management or epidemiology. The paper must stay framed
   as microbiology/genomics methodology, not as a clinical study.
4. **No timeline number may be re-typed by hand.** Every such number traces to
   `journal_selection/evidence/submission_to_acceptance.csv`. If a journal is re-measured,
   regenerate the tables; do not edit the markdown.
5. **The quartile claim is PARTIAL, not VERIFIED.** Do not write "Q1" anywhere without the
   qualifier until the student confirms it in Clarivate JCR.
6. **`results/literature_candidates.csv` is a candidate pool, not a bibliography.** No row may
   be cited, and no performance number from it may be written anywhere, before the paper
   itself has been opened and verified. Phase B populates
   `results/literature_matrix.csv` from verified reading only.

## What Phase B must confront first — the novelty problem is already serious

Phase A surfaced strong evidence that the obvious version of this project is **already done**:

| Threat | Why it hurts |
| --- | --- |
| **DOI 10.3389/fmicb.2026.1842717** — *Utilizing whole genome sequencing data for machine learning driven prediction of antibiotic resistance in* E. coli, 1,952 isolates, gene + SNP + k-mer features, 10 antibiotics | Published **in the primary target journal itself, in 2026**. A near-identical design would be rejected as duplicative by the very editors we are submitting to. |
| **arXiv 2509.23552** — *Fusing Sequence Motifs and Pan-Genomic Features: AMR Prediction using an Explainable Lightweight 1D CNN-XGBoost Ensemble* | A near-identical architecture to the most obvious "ResistNet" design, including the explainability angle. |
| **IJAA 2026** — multi-level AMR prediction in *K. pneumoniae*, 5,239 strains, three geographically and temporally diverse cohorts, 11 antibiotics | Sets a current bar on cross-cohort generalisation that is above what a naive project would deliver. |
| **Briefings in Bioinformatics 2024** — *Assessing computational predictions of antimicrobial resistance phenotypes from microbial genomes* | May already occupy the "honest benchmark" niche. **Must be read before any protocol-gap claim is made.** |
| 151 core papers in the harvested pool matching resistance + learning + genomics in the title | The space of "gradient boosting or a CNN on k-mers / gene presence, trained on BV-BRC" is **saturated**. |

**Direction to Phase B:** a contribution of the form "another model on BV-BRC data" is dead on
arrival and must not be proposed. The surviving axes appear to be evaluation protocol and
leakage, calibrated and selective prediction for deployment, and measured attribution fidelity
against catalogues — but **each of these must first be checked against the 2024 Briefings
benchmark and the 2019 PLOS Computational Biology reliability paper**, either of which may
already own it. If none survives, discard the direction and re-choose, per protocol B4.

## Open items carried forward

| Item | Owner | Blocking? |
| --- | --- | --- |
| Confirm Q1 and the JCR category in Clarivate JCR via the VIT library | **Student** — I cannot reach the paywalled registry | Not blocking Phase B; blocking any written quartile claim |
| Confirm APC discount eligibility (World Bank income classification; VIT institutional agreement) | **Student** | Blocking submission, not research |
| Read the full Frontiers author-guidelines data/code-availability policy pages | Phase H/K | Blocking manuscript packaging |
| IEEE JBHI timeline could not be measured at all (no deposited dates) | — | Closed: venue rejected |
| ASM transfer-date hypothesis unconfirmed | — | Closed: does not affect the decision |

---

## Addendum (2026-12-28, during Phase B): student instructions received

1. Submit both papers **simultaneously**, not sequentially.
2. **No cross-citation** between them; each must be a complete, independent paper.
3. **No DOI dependency** between them.
4. Data availability: **public accessions** wording confirmed by the student after I declined
   to write "available from the authors on request" for third-party public archive records.
5. The origin of `github.com/sumaiyaamin/maskedabstain-amr` is **unknown to the student**, so
   it is treated as third-party public disclosure and the distance-versus-confidence
   abstention framing is **avoided entirely**.

`journal_selection/paper_portfolio.md` was revised accordingly.
