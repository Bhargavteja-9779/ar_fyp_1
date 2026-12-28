# Baseline status against the pre-registration

**Written 2026-12-28, Phase F.** This file exists because the pre-registration committed to
eight baselines with the heading "all run, none weakened", and that is **not** what happened.
Stating it here, in advance of the manuscript tables, is the only honest way to handle it.

It also corrects an error of my own. Earlier handoff notes described the unattempted baseline as
"the GLM baseline (7th of 8)". That is wrong on both counts: baseline 7 is the pretrained
genomic language model, there is no GLM in the pre-registered list, and more than one baseline
is unattempted. The error is corrected in `phase_D.md` and `phase_E.md`.

## Status of each pre-registered baseline

| # | Baseline | Status | Escape clause in the pre-registration? |
| --- | --- | --- | --- |
| 1 | Majority-class / prevalence | **RUN** (`majority`) | — |
| 2 | **Catalogue-based (the clinical incumbent)** | **IMPLEMENTED** (`catalogue`), see D-010 | **No** |
| 3 | Logistic regression / elastic net | **RUN** (`logreg_elasticnet`) | — |
| 4 | Gradient boosting on gene presence | **RUN** (`lightgbm`) | — |
| 5 | Interpretable rule-based (set-covering-machine style) | **NOT ATTEMPTED** | **No** |
| 6 | Standard deep baseline (CNN or MLP) | **NOT ATTEMPTED** | Yes |
| 7 | Pretrained genomic language model + head | **NOT ATTEMPTED** | Yes |
| 8 | ResistNet (the decomposition framework) | **RUN** | — |

A fifth model, **random forest**, is run although it is not in the pre-registered list. Adding a
comparator is not a weakening, and it is reported as an addition rather than quietly folded in.

The contingency section of the pre-registration covers 6 and 7: "Compute proves insufficient for
the deep and language-model baselines → those baselines are reported as not attempted, with the
reason." Both are in that position, and the reason is accurate — the container has no GPU, and
the only GPU offered during the project was declined on the merits recorded in
`compute_strategy.md`, since Phase B had already closed "another deep model on genomes" as an
occupied direction. Neither could have been the contribution.

**Baselines 2 and 5 had no such cover.** Baseline 2 has since been implemented (D-010);
baseline 5 remains not attempted and is reported as such below.

## Why baseline 2 is the serious one

The catalogue baseline is what clinical microbiology actually does: look for known resistance
determinants and call the isolate resistant if one is present. It is the incumbent any
genome-based predictor has to beat to be worth deploying, and a reviewer in this field will
look for it before anything else. Its absence is the single most predictable reviewer objection
to Paper 1.

There is a narrower defence available and it is worth stating precisely, because it is
partially valid and must not be overstated. Paper 1's claim is **not** "our model is good". It
is a decomposition: how much of a reported accuracy figure is attributable to construction
choices made before fitting. That claim is tested by varying construction axes against a fixed
genome set with the model held constant, and it is strengthened — not weakened — by the four
learners already run spanning a trivial baseline, a linear model and two tree ensembles. If the
construction effect were an artefact of one weak model it would not appear across all four.

What the defence does **not** cover is the natural follow-up: *if construction choices move the
error rate by more than the gap between a catalogue lookup and a trained model, that is a far
more striking result than the decomposition alone* — and we cannot state it, because the gap is
unmeasured.

## What was done about it

Baseline 2 is implemented rather than excused, and the work of getting it right is recorded in
deviation **D-010** because two of its construction rules are interpretive choices that change
results and were not pre-registered. Two earlier implementations would have been straw men: one
called 99% of genomes ciprofloxacin-resistant by counting point-mutation targets and intrinsic
efflux genes as determinants, and the next missed CTX-M entirely because the archive writes the
same determinant under two naming conventions. The final version admits only acquired genes,
from NCBI's AMRFinderPlus Reference Gene Catalog. It is feasible from data already held: the
archive's specialty-gene collection attributes antibiotics to each called resistance gene, so a
catalogue rule — predict Resistant where the genome carries at least one gene attributed to the
target antibiotic — needs no new sequence data and no new model.

The gene-to-antibiotic mapping was fetched during feature extraction and then discarded by the
aggregation step, which kept only gene symbols per genome.
`scripts/fetch_gene_drug_map.py` recovers it. Two honest limitations are already visible in that
recovery and will be reported with the baseline rather than after a reviewer finds them:

1. **Mapping coverage is incomplete.** Not every gene symbol in the local feature set resolves
   to an entry in the specialty-gene collection, and the script reports the unresolved set
   explicitly rather than treating an unresolved gene as affecting nothing.
2. **Some genes resolve with no antibiotic attributed at all.** The archive knows the gene and
   attributes no drug to it. This is a different case from an unresolved gene and is counted
   separately, because conflating the two would understate the mapping's incompleteness.

A catalogue baseline built on an incomplete mapping is **biased towards under-calling
resistance**, which inflates its very major error rate. That direction must be stated when the
baseline is reported, since it is the direction that flatters the trained models.

**Baseline 5 (rule-based set-covering machine) remains not attempted** and will be reported as
such with its reason. It is a distinct algorithm requiring its own implementation, its nearest
published instance is one of the tools benchmarked in Briefings in Bioinformatics 2024, and
reimplementing it to a standard that would not constitute a weakened baseline is not achievable
in the remaining budget. Shipping a poor imitation of it would breach the protocol's prohibition
on weakening a baseline more seriously than omitting it does.
