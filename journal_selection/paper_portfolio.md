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
| **Quartile / JIF** | Q1 (PARTIAL confidence) / 5.8 | Q1 (PARTIAL confidence) / 3.6 |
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
