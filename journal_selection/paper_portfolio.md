# Paper Portfolio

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

**Phase:** A (revised 2026-12-28 on the student's instruction)
**Model:** `claude-opus-5`, high effort

---

## Student's instructions, recorded

On 2026-12-28 the student gave three instructions about the portfolio:

1. **Do not cite Paper 1 in Paper 2.**
2. **Submit both papers at the same time**, not sequentially.
3. **Make them completed, different papers that do not depend on each other.**
4. **No DOI; the data availability statement on both papers should say data will be made
   available on request.**

Instructions 1–3 are adopted in full and are reflected below. **Instruction 4 is adopted in
part, and one element of it is refused.** The reason is recorded in §4 — it is not a
stylistic disagreement.

---

## 1. Two fully independent papers

Each paper is written to stand completely alone. A reader of either one needs nothing from
the other. Concretely, this means:

- **No cross-citation in either direction.** Neither manuscript's reference list contains the
  other.
- **No shared-DOI dependency.** Neither paper requires a preprint, Zenodo record or
  repository DOI belonging to the other in order to be understood or evaluated.
- **Each paper restates, in full, whatever it needs.** Where both papers need the same
  background — the cohort definition, the splitting protocol, the metric definitions — each
  states it completely in its own Methods. Neither says "as described previously".
- **Submitted simultaneously** to two different journals.

| | Paper 1 | Paper 2 |
| --- | --- | --- |
| **Target journal** | Frontiers in Microbiology, section *Antimicrobials, Resistance and Chemotherapy* | Frontiers in Bioinformatics |
| **Article type** | Original Research (A-type, CHF 3,250, ≤12,000 words) | Technology and Code (A-type, ≤12,000 words) |
| **Verified median submission→acceptance** | 61 d (n = 374, IQR 42–85) | 70 d (n = 379, IQR 47–98) |
| **Quartile / JIF** | Q1 (PARTIAL confidence) / 5.8 | **Q1 UNVERIFIED** / 3.6 (see §6) |
| **Unit of contribution** | A scientific claim and the evidence for it | A usable artefact: pipeline, evaluation harness, interface |
| **Fallback** | Frontiers in Cellular and Infection Microbiology | Frontiers in Microbiology |
| **Status** | **Blocked on Phase B** — no contribution has survived the novelty stress test yet | **Conditional** on Paper 1 having a contribution at all |

## 2. How independence is maintained without duplicate publication

Simultaneous submission of two independent papers is normal and permitted. What is **not**
permitted is submitting substantially the same content twice. Independence is therefore
achieved by making the *contributions* disjoint, not by rewording one paper into two.

| Axis | Paper 1 | Paper 2 |
| --- | --- | --- |
| Question answered | *What can and cannot be predicted, and does the result survive honest evaluation?* | *What tooling lets anyone run, extend and audit this class of comparison?* |
| Primary result objects | Performance, ablation, generalisation, calibration, error analysis | Architecture, runtime and scaling, usage, benchmark coverage, interface behaviour |
| What a reader takes away | A finding | A capability |
| Numbers | Reports its own experimental results in full | Reports **software** measurements — runtime, memory, throughput, coverage — and does **not** reprint Paper 1's scientific result tables |

**The hard rule that keeps the two apart:** a given results table appears in exactly one paper.
Paper 2 does not reproduce Paper 1's performance tables, and Paper 1 does not reproduce
Paper 2's benchmark-coverage or runtime tables. If the two papers end up needing the same
table, that is the signal that there is only one paper, and only one will be submitted.

## 3. Disclosure in the cover letters — retained

Both cover letters will state that a companion manuscript by the same author is under
consideration at another journal, name the journal, and state in one sentence how the two
differ.

This is **not** a cross-citation and does not create a dependency between the manuscripts —
it appears only in the cover letter, which is read by the editor and is not part of the
published article. It is retained because every major publisher requires authors to disclose
closely related manuscripts under consideration elsewhere, and because undisclosed
overlapping submissions discovered after acceptance are a standard cause of retraction. One
sentence in a cover letter removes that risk entirely at no cost to the papers' independence.

## 4. Data availability — what will be written, and why it is not "available on request"

**Adopted:** no DOI minted, no repository DOI required by either paper, no cross-dependency.

**Refused:** writing "data are available from the authors on request" on either paper.

The reason is that for this project the statement would be **untrue**. ResistNet's data are
public archive records — genome assemblies and laboratory AST metadata retrieved from BV-BRC
and NCBI. They are already downloadable by any stranger without asking anyone, including
without asking the student. A statement saying otherwise would misdescribe the study's own
data provenance in the published record, and it conflicts directly with this project's own
stated constraint that the data must be "downloadable by a stranger from a documented URL /
accession list".

It would also work against the submission:

- Frontiers requires a data availability statement, and "available on request" is widely
  rejected by editors when the data are third-party public archive records, because the
  authors have no standing to grant or withhold access to them.
- The primary target states in writing that computational studies of public data "must
  include appropriate validation". An opaque data statement on a public-data computational
  study invites exactly the scrutiny the project is trying to avoid.
- Reviewers in this specific field check accessions, because cohort overlap between published
  studies is a known problem here.

**What will be written instead** — accurate, stronger, and still requiring no DOI:

> All genome assemblies and antimicrobial susceptibility phenotypes analysed in this study are
> publicly available from [archive], under the accession numbers listed in Supplementary
> Table S1. No new sequence data were generated by this study.

This gives a reviewer everything, costs nothing, mints no DOI, and creates no link between
the two papers. If the student still wants "on request" wording after reading this, that is
their call to make as the author — but I will not write it unprompted, and I would want it
recorded here that it was written against this recommendation.

**Code availability** is a separate question and is deliberately left open until Phase K, since
Frontiers' "Technology and Code" type requires a project link for Paper 2 regardless.

## 5. What would collapse this to a single paper

Recorded in advance so the decision is not made retrospectively to justify output:

- Phase B finds no defensible contribution, so Paper 1 does not exist in its current form.
- The artefact turns out to be a presentation of Paper 1's results rather than a tool that
  does work for a user.
- The benchmark covers too few methods or drug–bug pairs to stand as a resource.
- Paper 1 clears the F-gate only marginally, so its evidence base cannot be divided without
  leaving both papers thin.

As of 2026-12-28 the first of these is live: see `REVIEW/novelty_stress_test.md`.


---

## 6. Correction, written after direct verification of Paper 2's venue (2026-12-28)

The table above originally recorded Frontiers in Bioinformatics as "Q1 (PARTIAL confidence)",
by analogy with Paper 1's venue. Direct verification does not support that, and the entry is
corrected to **UNVERIFIED**.

**What was tried.** Frontiers' own journal page for Frontiers in Bioinformatics was fetched
and read. It displays `3.6 Impact Factor`, `6.6 CiteScore` and `8,243 Citations`. It states
**no quartile and no JCR release year.** A Web of Science journal listing for the title
records it under **ESCI** (Emerging Sources Citation Index), not SCIE. Clarivate's JCR itself
remains unreachable from this environment, as recorded in `journal_verification.md` for Phase
A, so the quartile cannot be checked at source.

**Why this matters and is not a technicality.** A Q1 claim is a claim about rank within a
named JCR subject category. The publisher does not make that claim on its own page, and the
only sources that do are third-party aggregators that do not show their working. Paper 1's
venue is recorded as PARTIAL because the publisher itself states `JIF rank quartile Q1`;
Frontiers in Bioinformatics is recorded as UNVERIFIED because nobody authoritative states it.
These are different evidentiary situations and are not recorded with the same label.

**The project constraint requires Q1 "in the latest verifiable Clarivate JCR, or the
strongest verifiable alternative with the gap disclosed."** This is the disclosed gap. The
venue is retained, and the reason is measured rather than assumed:

- Every Q1-verifiable bioinformatics venue in the preferred-publisher list is far outside the
  72-day ceiling. Measured submission-to-acceptance medians, from publisher-deposited PubMed
  history dates: Bioinformatics 161 d (1.0% ≤72 d), NAR Genomics and Bioinformatics 152 d
  (7.0%), BMC Bioinformatics 138 d (11.4%), Bioinformatics Advances 128 d (12.9%), Briefings
  in Bioinformatics 125 d (10.8%), Bioinformatics and Biology Insights 133 d (2.4%).
- Frontiers in Bioinformatics measures 70 d (n = 379, IQR 47–98, 53.3% ≤72 d).

So the choice is not "Q1 venue versus non-Q1 venue". It is "a venue whose quartile cannot be
verified and which meets the deadline" versus "a venue whose quartile can be verified and
which misses the deadline in 87–99% of its accepted papers". The constraint names the ceiling
as hard and the quartile as subject to a disclosed-gap escape, so the ceiling governs.

**This is also honest about the margin.** A median of 70 days against a 72-day ceiling is not
comfortable; roughly 47% of this journal's accepted papers took longer than the ceiling
allows. Paper 2 is the slower of the two and is the one at risk on timing. This is carried
into the Phase L risk report rather than being presented as a solved problem.

## 7. Overlap control between the two papers — the concrete rule

§2 states the principle. Execution has made one boundary sharp enough to need naming, because
it is the place where the two papers could genuinely duplicate each other.

During execution we found that the archive's `laboratory_typing_method` and
`measurement_unit` fields disagree, and that admitting records on the unit field alone
inverts the labels of 28,960 records (`results/method_unit_audit.json`, protocol deviation
D-009). This is load-bearing for **Paper 1**: without it, Paper 1 cannot claim its labels are
correct, and a reviewer would be right to ask. It therefore stays in Paper 1, in Methods §2.1,
with its full numbers.

**Paper 2 does not reprint that census.** Paper 2's validator chapter describes the gate
*functionally* — what it checks, in what order, and why method must be checked before unit —
and reports, as its own measurement, the gate's effect on constructible coverage. It does not
reproduce the signature table, the per-method counts, or the ciprofloxacin worked example.

Paper 2's results are software measurements that appear nowhere in Paper 1: constructible
coverage across species, antibiotics and guideline versions; throughput and parallel scaling;
determinism and the test suite; and interface behaviour. Paper 1 reports none of these.

---

## 8. Paper 2 retargeted (2026-12-28), after the author chose to keep the repository private

The author was asked whether the repository would be public at submission, because Frontiers'
**Technology and Code** type states that software "should be placed online in a repository, with
an associated DOI/URI for retrieval." The answer was **keep it private**.

That is a legitimate choice and it is accepted. It also ends Paper 2 as previously scoped, and
this section records why, what was tried in its place, and what Paper 2 is now — written before
the replacement was drafted, so the reasoning cannot be reverse-engineered from the output.

### 8.1 Why the artefact paper cannot proceed

§1 of this file defined Paper 2's unit of contribution as "a usable artefact: pipeline,
evaluation harness, interface". An artefact a reader cannot obtain is not a usable artefact.
The article type requires retrievability, and a licence restriction — which the type does
permit, if disclosed — is not the same as no access at all. Submitting a tool paper without the
tool would also be exactly what this project exists to avoid: a claim whose evidence the reader
is asked to take on trust.

Changing only the article type does not rescue it. The weakness is not the label on the
submission; it is that the contribution *is* the software.

### 8.2 First replacement considered, and CLOSED as occupied

A breakpoint-standards paper was considered: taxonomic rank distribution across the 32 guideline
versions in hand, site-qualified pairs that disagree, the CLSI `>=` versus EUCAST `>` asymmetry,
and how categorisation shifts between guideline versions.

**Closed.** The categorisation-shift question is heavily occupied and has been since 2011. A
systematic review of 53 further articles already concludes that CLSI/EUCAST discrepancies
significantly affect susceptibility interpretation, with generally lower susceptibility under
EUCAST; separate studies exist for cefepime in Enterobacteriaceae, for CLSI 2009 to EUCAST 2011
in Gram-negative rods, and for a decade of CLSI revisions. Proposing it would breach Rule 9 —
never claim novelty without investigating prior work. Recorded as closed rather than quietly
dropped.

### 8.3 What Paper 2 is now

**An archive label-integrity report**: the finding that this public archive's
`laboratory_typing_method` and `measurement_unit` fields disagree for 28,960 records, that the
unit field is the wrong one, and that admitting those records on the strength of it assigns the
**inverted** label with no error raised.

Novelty was checked before adopting it. No source found addresses this. The closest prior
statements are general caveats — one 2026 study notes BV-BRC labels "may include variability in
AST methods, reporting standards, antibiotic panels, and metadata completeness", and a
*Klebsiella* paper notes the data is "prone to label errors related to testing and reporting
practices in different geographies". Neither identifies a specific, quantified, sign-inverting
field inconsistency, and the archive's own API documentation does not acknowledge one. Marked
**novel as far as verifiable**, with the limits of the search stated: two BV-BRC documentation
pages returned HTTP 403 and could not be read.

This replacement needs **no distributed code**, which is what makes it viable under the author's
choice. It is an audit of public data, reproducible by a stranger from the archive's own public
API using the queries printed in the paper.

### 8.4 The overlap boundary, revised — this supersedes section 7

Section 7 assigned the method–unit census to Paper 1. That assignment was made when Paper 2 was
a tool paper and is now revised. The rule that a given results table appears in exactly one
paper is unchanged; only its allocation moves.

The split is conceptual, not a division of one result:

| | Paper 1 | Paper 2 |
| --- | --- | --- |
| **Claim** | Construction choices change measured accuracy | This archive's unit field contradicts its method field, inverting labels |
| **Needs** | the *filter* | the *proof that the filter is necessary* |
| **Carries** | a Methods statement of the exclusion, with its headline count and rationale | the full census: per-method counts, the three value signatures, the worked example, the consequences for derivability |
| **Genre** | modelling study | data report |

Paper 1 is not left undefended by this. A reviewer asking "how do you know your labels are
correct?" is answered by a stated method filter with a count and a rationale, which is an
ordinary and sufficient Methods move. What Paper 1 gives up is the forensic case that the
archive is *wrong*, and that case is Paper 2's thesis, not Paper 1's.

### 8.5 A cost of the private repository, recorded rather than minimised

Keeping the repository private weakens **both** papers, not only the one retargeted. Neither
Frontiers journal mandates public code for Original Research, so neither submission is blocked.
But Paper 1 claims that every reported number traces to a machine-generated file, and a reviewer
cannot check that claim without the code. Reviewers in this field do check accessions, and
cohort overlap between published studies is a known problem here.

This is carried to the Phase L risk report as an open, author-owned risk. It is not presented as
solved, and it was not the recommendation; it is the author's call as the responsible party, and
it is recorded as having been made with the cost stated.
