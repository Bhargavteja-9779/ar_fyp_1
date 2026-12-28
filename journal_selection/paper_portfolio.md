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

**Phase:** A — Journal discovery and verification
**Model:** `claude-opus-5`, high effort
**Status of this document:** **PROVISIONAL.** The split below is a plan, conditional on
Phase B establishing a defensible contribution and Phase F clearing the competitive
benchmark gate. If the evidence supports only one paper, **only one paper will be written.**
Splitting thin evidence into two thin papers is a rejection risk in both venues, not a
doubling of output.

---

## Decision: plan for two papers, commit to one

The project rules permit and encourage splitting where the evidence supports it. Two
conditions must hold before Paper 2 is written, and both are decided later:

1. Paper 1 clears the F-gate (`results/competitive_benchmark.md`) on performance, evaluation
   rigour and breadth of evidence.
2. The software, benchmark and dashboard artefacts amount to a contribution a reader could
   **use**, independent of Paper 1's scientific claim — not a restatement of it.

If condition 2 fails, the dashboard and code ship as Paper 1's supplementary material and
the graded demonstration, and no second manuscript is submitted.

---

## Paper 1 — the core scientific claim

| Field | Value |
| --- | --- |
| **Working title** | To be fixed in Phase D, after the contribution is locked. No title is committed before the contribution is. |
| **Target journal** | **Frontiers in Microbiology**, section *Antimicrobials, Resistance and Chemotherapy* |
| **Article type** | Original Research (A-type, CHF 3,250, 12,000-word limit) |
| **Verified median submission → acceptance** | 61 days (n = 374, IQR 42–85) |
| **Fallbacks** | 1. Frontiers in Cellular and Infection Microbiology · 2. Frontiers in Bioinformatics |
| **Scientific content** | The supervised genotype→phenotype claim: predicting laboratory AST outcome from archived public genome assemblies, under leakage-controlled evaluation, against the catalogue incumbent and strong classical and deep baselines, with calibration, generalisation, efficiency, error analysis and attribution-versus-catalogue validation. |
| **What it must contain to survive review there** | External validation on a cohort not used in training (the journal requires validation in writing for computational studies of public data); a catalogue baseline actually executed rather than cited; population-structure-aware, temporal and leave-one-site-out splits reported alongside a naive random split; statistics with multiple-comparison correction across drugs. |
| **Status** | Blocked on Phase B. The contribution does **not** yet exist, and the primary target has itself published a near-identical *E. coli* paper (10.3389/fmicb.2026.1842717). Phase B's job is to find an axis the existing work leaves open, or to discard the direction. |

## Paper 2 — the tool and benchmark (CONDITIONAL)

| Field | Value |
| --- | --- |
| **Working title** | To be fixed only if the paper is written. |
| **Target journal** | **Frontiers in Bioinformatics** |
| **Article type** | **Technology and Code** (A-type, 12,000-word limit) |
| **Verified median submission → acceptance** | 70 days (n = 379, IQR 47–98) |
| **Why this type, specifically** | Frontiers in Bioinformatics' "Technology and Code" type requires, in the journal's own words, a project link (e.g. GitHub), the operating system, the programming language and any non-academic-use restriction, and its required structure is Abstract / Introduction / Method (including code description) / Results (including examples of use **and limitations**) / Discussion (including **scalability and limitations**). That is an unusually exact match for a reproducible pipeline plus an offline, presentation-grade dashboard. |
| **Content** | The reproducible pipeline, the leakage-controlled evaluation harness, the benchmark of catalogue and learned methods on common splits, and the interactive decision-support interface with its calibrated-abstention behaviour. |
| **Status** | CONDITIONAL on both tests above. |

---

## How the two papers differ — no duplicate submission

This is stated explicitly because duplicate or salami submission is a publication-integrity
violation and would end both submissions.

| Axis | Paper 1 | Paper 2 |
| --- | --- | --- |
| **Unit of contribution** | A scientific claim about predictability under leakage-controlled evaluation | A usable artefact: software, harness, benchmark, interface |
| **Question answered** | *Can laboratory AST outcome be predicted from public genome assemblies, and how much of the reported performance in this field survives honest splitting?* | *Here is the tooling by which anyone can run, extend and audit that comparison.* |
| **What is new to the reader** | Evidence and its interpretation | Capability and reproducibility |
| **Primary tables/figures** | Performance, ablation, generalisation matrix, calibration, error analysis | Architecture, API, runtime and scaling, usage walkthrough, coverage of the benchmark |
| **Overlap management** | Paper 2 **cites** Paper 1 for the scientific result and does not re-argue it. Paper 1 **cites** Paper 2 (or the repository DOI) for availability and does not re-describe the implementation. Shared numbers appear in full in exactly one paper and are cited, not reprinted, in the other. | |
| **Submission order** | Paper 1 first. Paper 2 is not submitted until Paper 1 is under review, so that each cover letter can state truthfully and specifically what is and is not under consideration elsewhere. | |

Both cover letters will disclose the companion manuscript explicitly, with its venue and
status.

---

## What would make me abandon the split

Recorded in advance so the decision is not made retrospectively to justify output:

- Paper 1 clears the F-gate only marginally, so that its evidence base is needed in full and
  cannot be divided.
- The dashboard turns out to be a presentation of Paper 1's results rather than a tool that
  does work for a user.
- The benchmark covers too few methods or too few drug–bug pairs to stand as a resource.
- Phase B concludes the whole direction is incremental, in which case **neither** paper is
  written in its current form and the contribution is re-chosen.
