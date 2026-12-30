# Submission guide

Everything below was produced by code in this repository and verified on the
final files. Nothing here is a placeholder.

## What you are submitting

| | Paper 1 | Paper 2 |
| --- | --- | --- |
| Journal | Frontiers in Microbiology | Frontiers in Bioinformatics |
| ISSN | 1664-302X | 2673-7647 |
| Article type | Original Research | Original Research |
| Body words | 11,996 (limit 12,000) | 6,382 (limit 12,000) |
| Figures | 7 | 2 |
| Tables | 14 | 7 |
| References | 43 | 36 |
| Folder | `submission/paper1_frontiers_microbiology/` | `submission/paper2_frontiers_bioinformatics/` |

**Paper 1 title.** Predicting the laboratory, not the resistance: data construction choices set reported accuracy in genome-based antimicrobial susceptibility prediction

**Paper 2 title.** A disc is six millimetres across: a method-unit contradiction in a major public susceptibility archive resolves in both directions

## Authors, in order, identical on both papers

1. Bhargav Teja P N
2. Lanka Sree Chathurya
3. K. Arun Reddy
4. Ragavan K — **corresponding**, ragavan.k@vit.ac.in

Affiliation for all four: School of Computer Science and Engineering, Vellore
Institute of Technology, Vellore, Tamil Nadu, 632014, India.

## Keywords

**Paper 1** (1): antimicrobial resistance, antimicrobial susceptibility testing, machine

**Paper 2** (1): antimicrobial susceptibility testing, data quality, public archives, minimum

Frontiers requires 5 to 8. Both are inside that.

## Upload order on the portal

For each paper, in its own folder:

1. `manuscript.docx` — as the manuscript file
2. `cover_letter.docx` — as the cover letter
3. Everything in `figures/` ending `.pdf` — as figures, **in numbered order**.
   Submit the PDFs, not the PNGs: they are vector and will not pixelate.
   The PNGs are there for your slides and the dashboard.
4. Everything in `submission/supplementary/` — as supplementary material.
   The same 19 files go with both papers.

`figure_provenance.json` in each figures folder records which results file
every figure was drawn from. It is for you and for a reviewer who asks; it is
not a figure, so do not upload it as one.

## Which figure is which

Frontiers numbers figures by the order you upload them, so match the captions:

**Paper 1**
1. `figure_1_decomposition.pdf`
2. `figure_2_metric_trap.pdf`
3. `figure_3_intermediate.pdf`
4. `figure_4_leakage.pdf`
5. `figure_selective.pdf`
6. `figure_qrdr.pdf`
7. `figure_qrdr_cohorts.pdf`

**Paper 2**
1. `figure_adjudication.pdf`
2. `figure_disputed_values.pdf`

## Declarations the portal will ask for

- **Funding.** None. Say so; leaving it blank stalls the submission.
- **Conflict of interest.** None.
- **Data availability.** Every accession is in
  `supplementary/S6_genome_accessions.txt`. The data come from BV-BRC, which
  is public, so the statement is that all data are already openly available —
  no deposition is needed and no accession will be issued to you.
- **Ethics.** Not applicable. No human or animal subjects; archived bacterial
  genome and laboratory records only.
- **Author contributions.** In the manuscript already; copy it across if the
  portal wants it in a box.
- **Preprint.** Neither paper is posted anywhere. If you post to bioRxiv,
  do it before or at submission, not after.

## Before you click submit

- Open both `manuscript.docx` files and read the first page and the last
  page. They were checked programmatically, but read them.
- Confirm the corresponding author email on the portal is
  ragavan.k@vit.ac.in and not your own.
- Suggested reviewers: Frontiers asks for them. Pick from the reference list
  — the authors of the leakage and AMR-prediction papers cited in Section 1
  are the right pool. Do not suggest anyone at VIT.

## What a reviewer is most likely to press on

Read `REVIEW/risk_report.md` before you respond to any review. The two things
most likely to be challenged are both disclosed in the paper rather than
buried:

1. The mechanism-feature dissociation holds in *E. coli* and not in general.
   Section 3.11 says so, the capacity control shows why, and the cover letter
   states it up front. If a reviewer says "you have one cohort", the paper
   already agrees — point them at the four-cohort table.
2. Every number is traceable. `scripts/verify_manuscript_numbers.py` checks
   all 369 numeric claims in Paper 1 and 158 in Paper 2 against machine
   output, and `REVIEW/number_trace.json` is the audit trail.

## Reproducing the whole thing from scratch

```
pip install -r requirements.txt
python scripts/run_experiments.py
python scripts/make_figures.py
python scripts/package_submission.py
pytest tests/
```
