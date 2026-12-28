# ResistNet: Decoding Antibiotic Resistance Directly from Bacterial DNA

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

Supervised prediction of laboratory antimicrobial susceptibility testing (AST) outcome from
publicly archived bacterial genome assemblies, for faster clinical decision support and
antimicrobial stewardship. Applied machine learning on public surveillance data and
diagnostic informatics.

> **Project status: Phase A complete.** The contribution is **not yet fixed** — Phase B must
> establish a defensible one or the direction is re-chosen. No experimental results exist yet.
> No number anywhere in this repository is simulated, placeholder or illustrative; the
> repository currently contains only measurements of journal metadata and a reproducible
> literature harvest.

## Repository map

| Path | Contents |
| --- | --- |
| `journal_selection/` | Phase A: target journal, 45-candidate comparison, claim-by-claim verification, paper portfolio |
| `journal_selection/evidence/` | Machine-generated timeline evidence (raw per-article records + tables) |
| `scripts/` | Reproducible evidence generators |
| `results/` | Machine-readable outputs. Every manuscript number must trace here. |
| `REVIEW/handoffs/` | Phase-boundary handoff notes |
| `data/`, `src/`, `experiments/`, `tests/`, `figures/`, `tables/`, `dashboard/`, `manuscript/`, `supplementary/` | Created, not yet populated |

## Reproducing Phase A

```bash
pip install requests
```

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

```bash
python3 scripts/literature_harvest.py results/
```

Timeline figures depend on the PubMed/PMC window and on what publishers have deposited, so
re-running at a later date will shift them. The window is recorded in each output file.

## Selected venue

**Frontiers in Microbiology**, section *Antimicrobials, Resistance and Chemotherapy* —
JIF 5.8, Q1 (publisher-reported; see verification record for the confidence caveat), median
submission-to-acceptance 61 days (n = 374 research articles, IQR 42–85). Full reasoning and
the two ranked fallbacks: `journal_selection/selected_journal.md`.
