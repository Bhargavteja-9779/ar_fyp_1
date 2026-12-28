# Journal Verification Record — every claim with its source and confidence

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
**Model used:** `claude-opus-5` (session configured for `claude-opus-5-6`; the runtime served
Opus 5. This is an unrequested fallback and is logged here as required. Phase A is specified
to run on Opus 5 at high effort, so the served model matches the intended routing.)
**Access date for all web sources:** 2026-12-28 (UTC)

---

## 0. Confidence labels used in this document

| Label | Meaning |
| --- | --- |
| **VERIFIED** | Obtained from the publisher's own page, or computed by me from primary article metadata, with the script and raw output committed to this repository. |
| **PARTIAL** | Obtained from a credible source but not from the authoritative registry, or computed from a sample that is known not to be fully representative. The specific weakness is stated inline. |
| **UNVERIFIED** | Could not be established from any source reachable from this environment. The attempt made is recorded. |

---

## 1. The single most important verification problem in this phase

The student's hard constraint is **submission-to-acceptance ≤ 72 days, target ≤ 45 days**.

Almost no publisher in this field publishes a median submission-to-acceptance figure.
Publishers overwhelmingly publish *time to first decision*, which is a different and much
shorter interval, and aggregator sites routinely reprint a first-decision figure under a
heading that implies acceptance. Conflating the two would have produced a journal choice
that cannot meet the constraint.

**Therefore the governing metric was computed directly from primary article metadata**, using
the protocol's tier-3 evidence route (per-article Received/Accepted dates), at a sample size
far above the protocol's minimum of 15 articles per journal.

### Method (committed and reproducible)

| Script | What it does | Output |
| --- | --- | --- |
| `scripts/journal_timeline_audit.py` | Queries NCBI PubMed for every article published by each candidate journal in a fixed window; parses the publisher-deposited `<History>` block; computes `accepted − received` in days. Excludes editorials, comments, errata, letters, retractions and other non-research publication types using the NLM-curated `PublicationType` vocabulary. | `journal_selection/evidence/pubmed_timelines.json` |
| `scripts/epmc_timeline_audit.py` | For journals that deposit **no** `<History>` dates into PubMed (ASM, IEEE, Microbiology Society), recovers the same two dates from the JATS `<history>` block of the PubMed Central full text. | `journal_selection/evidence/pmc_timelines.json` (intermediate, superseded) |
| `scripts/asm_timeline_fix.py` | Joins those PMC records to the PubMed record by DOI and re-applies the publication-type filter, because ASM's PMC deposits carry no JATS `article-type` attribute and the filter in the previous script was a silent no-op for them. | `journal_selection/evidence/pmc_timelines_filtered.json` |
| `scripts/make_journal_tables.py` | Emits the comparison tables. **No timeline number in any Phase A document is typed by hand.** | `journal_selection/evidence/submission_to_acceptance.{csv,md}` |

Reproduce with:

```bash
python3 scripts/journal_timeline_audit.py journal_selection/evidence/pubmed_timelines.json
```

```bash
python3 scripts/epmc_timeline_audit.py journal_selection/evidence/pmc_timelines.json
```

```bash
python3 scripts/asm_timeline_fix.py --pmc journal_selection/evidence/pmc_timelines.json --out journal_selection/evidence/pmc_timelines_filtered.json
```

```bash
python3 scripts/make_journal_tables.py --pubmed journal_selection/evidence/pubmed_timelines.json --epmc journal_selection/evidence/pmc_timelines_filtered.json --out journal_selection/evidence/
```

### Metric definitions — never conflated in this project

| Interval | Definition used here | Where it comes from |
| --- | --- | --- |
| **submission → acceptance** | `accepted − received`, in days. **This is the governing metric for the 72-day ceiling.** | Publisher-deposited PubMed `<History>`, or JATS `<history>` in PMC. |
| submission → first decision | Not measured. No reliable primary source exists across this candidate pool. | — |
| *received → revised* (proxy only) | `revised − received`. An **upper bound** on first-decision time for revised papers, because it also contains the authors' own revision time. Recorded in the JSON, **never** presented as a first-decision time. | Same source. |
| acceptance → online publication | Not measured; not constraint-relevant. | — |

### Stated limitations of the computed medians (these are real and are not hidden)

1. **Accepted papers only.** Rejected and desk-rejected manuscripts are invisible to this
   method. The medians therefore describe the papers that got in, and say **nothing about
   acceptance rate or rejection risk**. Rejection risk is assessed separately, in
   `selected_journal.md` and later in `REVIEW/rejection_risk_report.md`.
2. **Publisher-deposited dates are not independently audited.** If a publisher resets the
   `received` date at a revision or transfer stage, the interval is understated. No
   correction is applied, because none can be applied from this data.
3. **A median is not a promise.** The per-journal distributions are wide. The `% ≤ 45d` and
   `% ≤ 72d` columns are reported precisely so that the constraint is read as a probability,
   not a guarantee.
4. **ASM figures are PARTIAL confidence** — see §4 below.

---

## 2. Primary target: Frontiers in Microbiology — claim-by-claim

| Claim | Value | Source | Confidence |
| --- | --- | --- | --- |
| Publisher | Frontiers Media S.A. | journal pages | VERIFIED |
| Electronic ISSN | 1664-302X | `frontiersin.org/journals/microbiology/about`, "Facts" block: "Electronic ISSN: 1664-302X" | VERIFIED |
| Print ISSN | None (online-only) | No print ISSN stated on the About page. One third-party directory (Editage) reprints 1664-302X as a print ISSN; this is inconsistent with the publisher's own page and is not used. | VERIFIED (absence) |
| Journal Impact Factor | **5.8** | `frontiersin.org/about/impact`, table row "Frontiers in Microbiology \| 5.8 \| 9.9 \| Q1 \| Q1". Also shown as "5.8 Impact Factor" on the journal's own About page and home page. | VERIFIED (publisher-reported) |
| CiteScore | 9.9 | Same table and journal pages. | VERIFIED (publisher-reported) |
| JIF quartile | **Q1** | Same table, column "JIF rank quartile". | **PARTIAL** — see §3 |
| CiteScore quartile | Q1 | Same table, column "CiteScore rank quartile". | PARTIAL (publisher-reported) |
| JCR release the IF refers to | "Following the 2026 release of the Web of Science Group's Journal Citation Report (JCR 2025)". The page further states: "2025 Journal Impact Factors (published in 2026) are based on citations in 2025 for articles published in 2023 and 2024." | `frontiersin.org/about/impact` | VERIFIED (publisher-reported) |
| JCR subject category | Microbiology | Not stated in the Frontiers table (the table has no category column). Category attributed to Microbiology by a Web of Science aggregator profile and by search results reporting rank 38/163 in Microbiology. | **PARTIAL** — see §3 |
| Web of Science index | Science Citation Index Expanded (SCIE) | The journal's own About page lists SCIE among its indexing services, alongside PubMed, PMC, DOAJ, Scopus, ZB MED. | VERIFIED (publisher-reported) |
| Web of Science "on hold" / delisting status | **No evidence of any hold or delisting found.** | A targeted search for Clarivate holds and delistings (2025–2026) returned the Cureus delisting, the Heliyon hold and its subsequent lifting, and the IJSPG surgery-journal holds. **No Frontiers title appeared in any of those results.** The authoritative registry could not be read directly — see §3. | **PARTIAL (negative finding)** |
| Median submission → acceptance | **61 days** (n = 374; IQR 42–85; 31.3 % ≤ 45 d; 63.1 % ≤ 72 d) | Computed by me from publisher-deposited PubMed `<History>` dates. Raw records in `journal_selection/evidence/pubmed_timelines.json`. | VERIFIED (computed; limitations in §1) |
| Submission → first decision | **ACCEPTANCE-ADJACENT METRIC UNVERIFIED.** The journal's About page, home page and section page state **no** decision or review time at all. A Frontiers marketing claim of a decision "in just 77 days" was seen in a third-party summary of the Frontiers site; it is a first-decision claim, is not reproduced on the pages I fetched, and is **not used**. | Pages fetched 2026-12-28 | UNVERIFIED |
| Acceptance rate | Not published. The Frontiers impact page states no acceptance rate for any journal. | `frontiersin.org/about/impact` | UNVERIFIED (publisher does not disclose) |
| APC, A-type article | **CHF 3,250** | `frontiersin.org/journals/microbiology/for-authors/publishing-fees`, verbatim row: "Frontiers in Microbiology \| CHF 3,250 \| CHF 2,600 \| Free" under columns "A Type Articles \| B Type Articles \| C Type Articles". | VERIFIED |
| Which types are A-type | Original Research, Systematic Review, Methods, Review, Hypothesis and Theory, **Technology and Code** | Same page. | VERIFIED |
| Fee support — low/lower-middle income countries | "Authors in countries classified by the World Bank as low or lower-middle income countries may be eligible for discounts to their APC." | Same page. | VERIFIED |
| Fee support — institutional | "If your institution is partnered with us you can benefit from full or partial support for article processing charges (APCs)". | Same page. | VERIFIED |
| **Whether this student qualifies for a discount** | **UNVERIFIED — must be checked before submission.** Eligibility depends on the World Bank income classification applicable at submission and on Frontiers' assessment of the application, neither of which I can determine. Whether VIT holds a Frontiers institutional agreement is also UNVERIFIED. | — | UNVERIFIED |
| Word limit, Original Research | "maximum word count of 12,000" | `.../for-authors/article-types` | VERIFIED |
| Required sections, Original Research | 1. Abstract, 2. Introduction, 3. Materials and Methods, 4. Results, 5. Discussion | Same page. | VERIFIED |
| Figure / table / reference limits | **NOT STATED ON PAGE** for Original Research, Methods or Technology and Code. | Same page. | VERIFIED (absence) |
| Validation requirement for computational work | "Frontiers' journals require that manuscripts primarily comprising computational studies of public data, must include appropriate validation" | `frontiersin.org/journals/microbiology/about` | **VERIFIED — and this is a binding design constraint on ResistNet.** See `selected_journal.md` §Key rejection risks. |
| Scope exclusion | The journal excludes papers that "focus solely on clinical aspects of diseases, such as treatment outcomes, clinical trials, patient management, and epidemiological studies". | Same page. | VERIFIED |
| Relevant section | "Antimicrobials, Resistance and Chemotherapy". Specialty Chief Editor listed as Rustam Aminov (University of Aberdeen). Page shows "See all (5,307)" articles. | `.../sections/antimicrobials-resistance-and-chemotherapy` | VERIFIED |
| Section scope statement | **NOT STATED ON PAGE** — the section page carries no scope paragraph. Scope fit was therefore established empirically instead, from papers the journal has actually published (§5). | Same page. | VERIFIED (absence) |
| Data / code availability policy | No explicit data-or-code availability policy statement found on the pages fetched. The About page refers to "Frontiers Standards for research methodology". | Pages fetched 2026-12-28 | PARTIAL — the author-guidelines policy pages were not fetched and must be read in full before submission. |

---

## 3. What I could not verify, and exactly what I tried

### 3.1 Clarivate JCR quartile — direct confirmation failed

**Claim at issue:** that Frontiers in Microbiology is **Q1** in the latest JCR.

**What I tried:**
1. `https://mjl.clarivate.com/search-results?issn=1664-302X...` — returned HTTP 200 with a
   67-character body containing only the page title. The Master Journal List is rendered
   client-side in JavaScript and returns no usable content to a non-browser fetch.
2. `https://mjl.clarivate.com/api/mjl/search?searchTerm=1664-302X...` and
   `https://mjl.clarivate.com/api/mjl-search/journal?issn=1664-302X` — both returned the
   SPA's HTML shell, not JSON.
3. Journal Citation Reports itself (`jcr.clarivate.com`) requires an institutional
   subscription and was not accessible from this environment.

**What I have instead, and why I judge it sufficient to proceed but not sufficient to call
VERIFIED:**
- Frontiers' own impact page states Q1 for both JIF and CiteScore, attributed explicitly to
  JCR 2025 released 2026. Frontiers is a DORA signatory and states so on that page.
- Multiple independent third parties agree on Q1 and on rank 38/163 in Microbiology.
- One third-party source disagrees and reports Q2; one reports the 5.8 figure as a **2023**
  JIF rather than a 2025 one; one reports 4.5 as the 2025 figure, which matches Frontiers'
  earlier-year value. These disagreements are recorded here rather than smoothed over.

**Status: PARTIAL.** The quartile claim rests on publisher self-report corroborated by
third parties, not on the authoritative registry.

> **Action required of the student (I cannot do this from here):** confirm the quartile and
> category in Clarivate JCR through the VIT library's Web of Science subscription before
> submission, and before any statement of quartile is made in the project report. If JCR
> shows anything other than Q1, fallback 1 or 2 in `selected_journal.md` applies.

### 3.2 Web of Science hold status — negative finding only

I can show that no Frontiers title surfaced in a targeted search of 2025–2026 Clarivate hold
and delisting coverage. I cannot show from the authoritative registry that no hold exists.
**Absence of evidence is reported as such, not as evidence of absence.**

### 3.3 Acceptance rate — not disclosed

Frontiers publishes no acceptance rate. This is a material gap, because the project's target
is "major revision or better at first decision", and a first-decision distribution cannot be
estimated without it. Treated as a risk in `selected_journal.md`, not papered over.

---

## 4. ASM figures are PARTIAL confidence — the artefact I found and did not hide

The PMC-derived figures for ASM titles contain an artefact that would mislead if reported
plainly. Raw PMC parsing gave **mBio a median of 29 days**, with **28 of 182 research
articles accepted within 7 days of receipt** and a lower quartile of 13 days.

**Diagnosis attempted:**
- First hypothesis: commissioned non-research content was contaminating the sample. I
  therefore wrote `scripts/asm_timeline_fix.py` to join every record to its PubMed entry by
  DOI and filter on the NLM `PublicationType` vocabulary.
- **Result: the hypothesis was wrong.** Essentially nothing was dropped (mBio: 1 of 182;
  mSystems and mSphere: 0). PubMed classifies these as research journal articles, and the
  29-day median **survived** the filter.

**Remaining hypothesis, explicitly UNVERIFIED:** ASM operates manuscript transfer between its
sibling journals, and for a transferred manuscript the deposited `received` date may be the
date received by the *accepting* journal, after review elsewhere. If so, the ASM figures
measure time-at-the-accepting-journal and understate an author's true elapsed time. **I could
not confirm this from any source reachable here, so it is recorded as a hypothesis.**

**Consequence for the decision:** ASM timeline figures are labelled PARTIAL and are **not
used as deciding evidence**. This does not change the outcome — see `selected_journal.md`
§Why mBio was rejected despite being fastest.

A secondary, honest caveat applies to all PMC-derived figures: PMC holds only the deposited
subset of a hybrid journal's output, which for Journal of Clinical Microbiology and
Antimicrobial Agents and Chemotherapy is not a random sample of submissions.

---

## 5. Scope fit was verified empirically, not from the aims statement

The Frontiers in Microbiology section page states no scope paragraph, and the journal's
mission sentence emphasises anthropogenic effects on microbial communities, which on its own
would read as a poor fit for a supervised-learning paper on clinical isolates.

Scope fit was therefore established from **what the journal has actually published**, using
the reproducible Europe PMC harvest in `scripts/literature_harvest.py`
(`results/literature_candidates.csv`, 4,384 de-duplicated records). Filtering that pool to
titles matching a resistance concept **and** a learning/prediction concept **and** a genomic
concept yields 151 core papers, of which the following appeared in the primary target:

| Year | Cited | Title (truncated) |
| --- | ---: | --- |
| 2020 | 65 | Systematic Evaluation of Whole Genome Sequence-Based Predictions of *Salmonella* Serotype and Antimicrobial Resistance… |
| 2020 | 55 | Prediction of Antimicrobial Resistance in Gram-Negative Bacteria From Whole-Genome Sequencing Data |
| 2020 | 46 | Evaluation of Machine Learning Models for Predicting Antimicrobial Resistance of *Actinobacillus pleuropneumoniae* |
| 2023 | 35 | Machine learning and feature extraction for rapid antimicrobial resistance prediction of *Acinetobacter baumannii* |
| 2023 | 17 | Highly sensitive quantitative phase microscopy and deep learning aided with whole genome sequencing for rapid detection… |
| 2019 | 16 | Pan-Genomic and Polymorphic Driven Prediction of Antibiotic Resistance in *Elizabethkingia* |
| 2026 | — | Utilizing whole genome sequencing data for machine learning driven prediction of antibiotic resistance in *Escherichia coli* (DOI 10.3389/fmicb.2026.1842717; 1,952 isolates; gene, SNP and k-mer features; 10 antibiotics) |

**Status: VERIFIED.** The journal demonstrably publishes this exact problem, at this exact
granularity, including as recently as 2026. Confidence in scope fit is therefore higher than
the aims statement alone would support.

Each of these is also a competitor and is carried into Phase B for prior-art analysis. The
2026 *E. coli* paper in particular is a near neighbour and is a direct threat to novelty; it
is analysed in `REVIEW/novelty_stress_test.md`.

---

## 6. Sources

Publisher pages fetched 2026-12-28:
- https://www.frontiersin.org/journals/microbiology/about
- https://www.frontiersin.org/journals/microbiology
- https://www.frontiersin.org/journals/microbiology/sections/antimicrobials-resistance-and-chemotherapy
- https://www.frontiersin.org/journals/microbiology/for-authors/publishing-fees
- https://www.frontiersin.org/journals/microbiology/for-authors/article-types
- https://www.frontiersin.org/about/impact

Registry access attempted and failed (recorded in §3.1):
- https://mjl.clarivate.com/search-results?issn=1664-302X
- https://mjl.clarivate.com/api/mjl/search?searchTerm=1664-302X
- https://mjl.clarivate.com/api/mjl-search/journal?issn=1664-302X

Primary metadata APIs used to compute the timeline evidence:
- https://eutils.ncbi.nlm.nih.gov/entrez/eutils (PubMed and PMC)
- https://www.ebi.ac.uk/europepmc/webservices/rest (literature harvest; the timeline run
  against this endpoint failed on read timeouts and was replaced by the NCBI PMC route)

Third-party aggregators consulted and treated as lower confidence, used only for
cross-checking and for surfacing disagreement:
- https://www.frontiersin.org/about/impact (publisher, not third party — listed above)
- wos-journal.info, scimagojr.com, ooir.org, journalmetrics.org, en.wikipedia.org
