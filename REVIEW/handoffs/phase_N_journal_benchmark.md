# Phase N — Journal benchmark and hardening

**Model:** Opus 5, high effort. **Prompt:** "Improvise even more / Make it more
strong / Check for journals accepted papers if this has chance of getting
accepted / Make it very very strong."

## What was asked, and what is answerable

The request has two parts. The second — benchmark against accepted papers and
judge the chance of acceptance — splits into an answerable and an unanswerable
half, and the unanswerable half is named rather than faked.

**Not answerable: a probability of acceptance.** CrossRef and Europe PMC list
what was *published*. Neither journal publishes a submission count, so there
is no denominator and no base rate. `scripts/journal_fit_report.py` refuses to
emit one and `test_journal_fit_report_refuses_to_estimate_acceptance` fails if
it ever does.

**Answerable: whether these manuscripts look like what the venues print.**
165 recent subject-matched articles were harvested
(`results/benchmark/journal_corpus.json`) and compared on measurable features.

## What the benchmark found, and it was not flattering

| | Venue median refs | IQR | Before | Percentile |
| --- | --- | --- | --- | --- |
| *Frontiers in Microbiology* | 51 | 38–77 | 11 | 2.9 |
| *Frontiers in Bioinformatics* | 48 | 36–64 | 9 | 1.1 |

Worse: of Paper 1's 11 references 4 were cited in the text; of Paper 2's 9,
**none** were. Length, figures and tables were already typical — the
bibliography was the single conspicuous defect, and it was self-inflicted.

## What was done

1. **Bibliographies rebuilt** (D-015). 40 works resolved title-to-DOI against
   Europe PMC, 31 by exact title; 9 free-text hits returned the wrong paper and
   were discarded, not cited. 6 more via CrossRef. An earlier CrossRef-only
   pass is retained but unused — roughly half its top hits were peer-review
   reports, preprints or supplementary files rather than the articles sought.
   Paper 1 now 43 references (36th percentile), Paper 2 36 (23rd).
2. **Citation architecture changed so the defect cannot recur.** Manuscripts
   are authored as `manuscript.src.md` citing by handle;
   `scripts/resolve_citations.py` generates the numbered text and the list from
   those handles, so the list *is* the cited set. `scripts/check_citations.py`
   verifies the output and runs in the suite.
3. **Capacity ladder** (D-014) — the standing "your models are weak" objection.
   The strongest model is best under both protocols and still loses 0.1130
   balanced accuracy (p = 3.34e-06). New Section 3.10, new dashboard panel.
4. **Word counts resolved against the publisher's own rule** (body, footnotes
   and in-text citations only): 9,244 and 6,181 against a 12,000 limit. This
   had been logged as UNVERIFIED and no longer is.

## Two claims removed because the data would not carry them

- The capacity experiment first reported the leakage penalty *growing* with
  model skill (slope +0.39). It does not: that slope came from the untrained
  baselines, and across the four trained models the sign reverses over a
  0.0064 span of skill. No slope is reported; a test enforces it.
- The verifier began flagging DOI fragments and citation numbers as untraced
  numeric claims once the bibliography grew. These were false positives, and
  the verifier was fixed rather than the count explained away.

## State

92 tests pass. 289/289 and 154/154 numeric claims traced. Citations: 43 listed
/ 43 cited, 36 / 36. Dashboard builds clean in both themes, no console errors.
Package: 15 + 7 files, 12 shared supplementary.

## The most defensible next experiment

Point-mutation features. BV-BRC's `sp_gene` carries no allele-level variant
data (checked), so this needs RGI or PointFinder over 17,449 assemblies — out
of scope here. It is the one open question Section 3.10 names and cannot
answer, and it bounds the capacity result.
