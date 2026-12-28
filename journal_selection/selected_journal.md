# Selected Journal — primary target and two ranked fallbacks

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

**Phase:** A — Journal discovery and verification
**Model:** `claude-opus-5`, high effort
**Decision date:** 2026-12-28 (UTC)
**Evidence:** `journal_selection/journal_comparison.md`, `journal_selection/journal_verification.md`,
`journal_selection/evidence/submission_to_acceptance.csv`

---

# PRIMARY TARGET

## Frontiers in Microbiology — section "Antimicrobials, Resistance and Chemotherapy"

| Field | Value | Confidence |
| --- | --- | --- |
| **TARGET JOURNAL** | Frontiers in Microbiology, section *Antimicrobials, Resistance and Chemotherapy* | VERIFIED |
| **PUBLISHER** | Frontiers Media S.A. (explicitly permitted by the project rules) | VERIFIED |
| **ISSN** | eISSN 1664-302X; online-only, no print ISSN | VERIFIED |
| **JCR STATUS** | Indexed in Science Citation Index Expanded (SCIE), per the journal's own indexing list. No hold or delisting found in a targeted 2025–2026 search. | PARTIAL — registry not directly readable; see `journal_verification.md` §3.1–3.2 |
| **QUARTILE** | **Q1** (JIF rank quartile), publisher-reported from JCR 2025 (released 2026) | **PARTIAL** — publisher self-report corroborated by multiple third parties; one third party dissents (Q2). **Student must confirm in Clarivate JCR via the VIT library before submission.** |
| **IMPACT FACTOR** | **5.8** (JIF, JCR 2025 released 2026). CiteScore 9.9. | VERIFIED (publisher-reported) |
| **SUBJECT CATEGORY** | Microbiology (reported rank 38/163) | PARTIAL — not stated in the publisher's own table |
| **VERIFIED DECISION TIMELINE** | **UNVERIFIED.** The journal publishes no time-to-first-decision figure on any page fetched. A third-party-reported Frontiers marketing claim of "a decision in just 77 days" is a *first-decision* claim, was not reproduced on the pages I read, and is not relied upon. | UNVERIFIED |
| **VERIFIED ACCEPTANCE TIMELINE** | **Median submission → acceptance = 61 days** (n = 374 research articles; IQR 42–85 d; mean 71.5 d; 31.3 % ≤ 45 d; **63.1 % ≤ 72 d**). Computed by me from publisher-deposited PubMed `<History>` dates; raw per-article records committed. | **VERIFIED (computed)** — limitations in `journal_verification.md` §1 |
| **APC** | **CHF 3,250** (A-type: Original Research, Methods, Review, Systematic Review, Hypothesis and Theory, Technology and Code). Discounts may be available for authors in World-Bank-classified low and lower-middle-income countries, and under institutional partnerships. **Whether this student qualifies is UNVERIFIED and must be checked.** | VERIFIED (fee); UNVERIFIED (eligibility) |
| **SCOPE FIT** | **Strong, and verified empirically rather than from the aims statement.** The section page carries no scope paragraph, so fit was established from what the journal has actually published: ≥7 papers on supervised prediction of antimicrobial resistance phenotype from bacterial genome data, including one in 2026 on *E. coli* with 1,952 isolates and gene/SNP/k-mer features across 10 antibiotics. | VERIFIED |
| **RESEARCH FIT** | The journal accepts **Original Research** (12,000-word limit; Abstract / Introduction / Materials and Methods / Results / Discussion) and **Technology and Code**. The word limit is generous enough to carry the full pre-registered experiment set — baselines, ablations, robustness, generalisation, calibration, efficiency, explainability — without cutting evidence to fit. | VERIFIED |
| **KEY AUTHOR GUIDELINES** | Original Research: max 12,000 words; required section order as above. No stated figure, table or reference limit. Technology and Code additionally requires a project link (e.g. GitHub), operating system, programming language and any non-academic-use restriction. | VERIFIED |
| **KEY REJECTION RISKS** | See the dedicated section below. | — |

### Why this journal, in one paragraph

Frontiers in Microbiology is the **only** venue in a 45-journal measured pool that
simultaneously satisfies every hard constraint: it is Q1 in the latest JCR, it is on an
explicitly permitted publisher, it is not MDPI, it shows no integrity flag, its median
submission-to-acceptance of 61 days clears the 72-day ceiling, and — critically — it
demonstrably publishes this exact problem at this exact granularity. Every better-fitting
methods venue in the field (*Briefings in Bioinformatics* 125 d, *Bioinformatics* 161 d,
*Microbial Genomics* 130 d, *npj Antimicrobials and Resistance* 123 d) is two to three times
over the ceiling. The choice is forced by the evidence, not preferred on taste.

### Why mBio was rejected despite being the fastest Q1 venue measured

mBio showed the fastest median of any permitted Q1 journal (29 d). It was rejected on two
independent grounds, and speed was not one of them:

1. **The figure is not trustworthy.** 28 of 182 mBio research articles were recorded as
   accepted within 7 days of receipt, with a lower quartile of 13 days. I tested the obvious
   explanation — contamination by commissioned content — by joining every record to its
   PubMed publication type, and **the explanation failed**: essentially nothing was dropped
   and the median survived. The remaining hypothesis is that ASM's inter-journal manuscript
   transfer resets the deposited `received` date, so the interval measures time at the
   accepting journal rather than the author's elapsed time. I could not confirm this, so it
   is recorded as UNVERIFIED and the figure is labelled PARTIAL.
2. **Rejection risk is the binding objection.** mBio is ASM's flagship general-microbiology
   journal and expects a conceptual advance in microbiology. An applied supervised-learning
   paper on archived surveillance genomes is a realistic desk-reject there. The project's
   stated target is a first decision of **major revision or better**, and selecting mBio
   would trade that target for a speed figure I cannot even verify.

### Key rejection risks at the primary target

| Risk | Evidence it is real | Mitigation now locked into the design |
| --- | --- | --- |
| **"Appropriate validation" requirement** — the journal states in writing that "manuscripts primarily comprising computational studies of public data, must include appropriate validation". ResistNet *is* precisely a computational study of public data. | Quoted from the journal's own About page. This is the single most likely cause of a desk return. | Phase C and D must deliver **external validation on a cohort not used for training** — a held-out collection, a temporal split, and a leave-one-site-out split — not merely a random test fold. This is now a hard requirement on the experiment design, not an optional extra. |
| **Novelty** — the journal published a near-identical *E. coli* WGS→AMR machine-learning paper in 2026, and the field is saturated with k-mer/gene-presence XGBoost and CNN models. | DOI 10.3389/fmicb.2026.1842717 found in the journal's own archive; 151 core papers in the harvested pool; arXiv 2509.23552 describes a near-identical CNN+XGBoost architecture. | **Phase B must not propose "another model on BV-BRC".** The defensible contribution has to sit on an axis the existing work leaves open. This is the explicit task of `REVIEW/novelty_stress_test.md`, and the direction will be discarded and re-chosen if it does not survive. |
| **A catalogue tool may already solve this** — ResFinder/AMRFinderPlus/RGI are the clinical incumbents and are strong on well-characterised drug–bug pairs. | The CMI 2022 external-validation paper exists precisely because this comparison is the field's standard test. | The catalogue baseline is **mandatory and must be run, not cited**, on identical splits. If ResistNet does not beat or honestly match it, that is reported as the result. |
| **Population-structure leakage** — clonal isolates split across train and test inflate every metric in this literature. | This is the field's best-known fatal flaw and the reason several published accuracies do not replicate. | Clustered (ANI/MLST), temporal and leave-one-site-out splits are mandatory, each reported **alongside** a naive random split so the size of the inflation is visible. Unit-tested for zero cluster overlap. |
| **Quartile claim could be wrong** | One third-party source reports Q2; the authoritative registry was unreadable from this environment. | Student to confirm in Clarivate JCR before submission. If not Q1, fallback 1 applies. |
| **APC affordability** | CHF 3,250 is substantial for a student project. | Apply for the low/lower-middle-income discount and check for a VIT institutional agreement **before** submission, not after acceptance. |
| **Timeline is a coin-flip, not a promise** | 63.1 % of accepted papers cleared 72 d; 31.3 % cleared 45 d. | The ≤45-day target is **not realistic** for a peer-reviewed Q1 article here and should not be planned around. A single major-revision round will very likely exceed 72 days. Stated plainly rather than optimistically. |

---

# FALLBACK 1

## Frontiers in Cellular and Infection Microbiology

| Field | Value | Confidence |
| --- | --- | --- |
| Publisher | Frontiers Media S.A. | VERIFIED |
| Quartile / IF | **Q1**, JIF **5.5**, CiteScore 9.6 (JCR 2025 via publisher table) | PARTIAL (publisher-reported) |
| Median submission → acceptance | **72 days** (n = 377; IQR 47–99; 22.5 % ≤ 45 d; 50.9 % ≤ 72 d) | VERIFIED (computed) |
| Decision timeline | UNVERIFIED | UNVERIFIED |
| APC | Not fetched for this title; Frontiers A-type fees are set per journal and must be checked before use | UNVERIFIED |
| Scope fit | Strong for clinical-pathogen framing; has published WGS-based AMR prediction (e.g. *Campylobacter jejuni* 2020; "Learning From Limited Data" 2021) | VERIFIED |
| Why ranked here | Equal publisher and quartile to the primary, essentially the same speed profile at the median but a worse tail, and a slightly narrower fit for a methods-forward paper. A clean, low-friction redirect if the primary rejects: same house style, same article types, minimal reformatting. | — |

# FALLBACK 2

## Frontiers in Bioinformatics

| Field | Value | Confidence |
| --- | --- | --- |
| Publisher | Frontiers Media S.A. | VERIFIED |
| Quartile / IF | **Q1** (JIF rank quartile), JIF **3.6**, CiteScore 6.6 | PARTIAL (publisher-reported) |
| Median submission → acceptance | **70 days** (n = 379; IQR 47–98; 22.4 % ≤ 45 d; 53.3 % ≤ 72 d) | VERIFIED (computed) |
| Decision timeline | UNVERIFIED | UNVERIFIED |
| Scope fit | Strong as a **methods and software** venue. Its "Technology and Code" article type explicitly requires a project link, operating system, programming language and licence terms — which matches a tool-plus-dashboard contribution exactly. | VERIFIED |
| Why ranked here | Lower impact factor than the two above, so it is not the first choice for the core scientific claim. It is, however, the **best home for Paper 2** (see `paper_portfolio.md`) and a sound fallback for Paper 1 if both microbiology venues reject on scope rather than on substance. | — |

**Ranking rationale.** Fallbacks were chosen so that a rejection costs reformatting time, not
months: all three are the same publisher, the same submission system, the same article-type
vocabulary and the same 12,000-word envelope. Redirecting Paper 1 from the primary to either
fallback is days of work, not weeks.

---

## Honest summary of the speed constraint

The student's ceiling is 72 days submission-to-acceptance, targeting 45.

- **45 days is not achievable** at any Q1, non-MDPI venue in this field as a *median*. The
  best permitted figure measured is 61 days, and only 31.3 % of accepted papers there cleared
  45 days. No plan should assume it.
- **72 days is achievable but not likely** — a little better than even odds at the primary
  target, *conditional on acceptance*, and conditional on no more than a light revision.
- **The fastest venue measured overall was MDPI** (38-day median, 96 % ≤ 72 d) and is excluded
  by project rule. That exclusion is being honoured; it is also the largest single speed cost
  the rules impose, and it is recorded here so the trade-off is explicit.
- **No scientific quality was traded for speed.** Where speed and fit conflicted, fit won: the
  faster mBio was rejected on rejection risk, and the better-fitting *Briefings in
  Bioinformatics* was rejected only because 125 days is nearly double the ceiling the student
  set.
