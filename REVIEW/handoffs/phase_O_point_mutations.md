# Phase O — Mutation-aware features

Model: Opus 5, high effort. Prompted by the user's instruction "Try point mutations".

## Why this phase exists

Section 3.10 ended by naming an open question: whether the capacity result was
bounded by the representation rather than the learner. Section 4.3 asserted,
without evidence, that the poor absolute error rates were "partly a property of
the feature set". Both were loose ends a reviewer would pull.

## Route taken, and the route rejected

BV-BRC's `sp_gene` collection carries no allele-level variants, so the obvious
route was to download the assemblies and run a resistance-calling tool over
them. At 17,449 assemblies that is roughly 290 CPU-hours on this container, and
it was rejected on cost.

Instead the gyrA and parC **proteins** were pulled straight from the archive and
the QRDR residues read off. The 6,337 genomes resolve to 366 distinct protein
sequences, so the work is trivial once deduplicated.

## What was found

- Residue calls validate against phenotype with a textbook stepwise
  dose-response (1.8% resistant at zero substitutions through 100% at four).
- *E. coli* ciprofloxacin: 13 mechanism features beat 364 gene features by 0.29
  balanced accuracy under study-aware splitting.
- The leakage penalty in that cohort falls from 0.1683 to 0.0005 — the paper's
  own explanation of its headline effect, confirmed constructively.
- Two of the three ciprofloxacin cohorts (98.6% and 3.8% resistant) cannot carry
  the comparison and are reported as such.

## What changed in the papers

Paper 1 gained Methods 2.11, Results 3.11, Figure 6, and three *weakened*
claims: the abstract now qualifies the 0.24-0.46 very major error range as
applying to gene features, Section 4.3's causal explanation became a measurement
rather than an assertion, and the limitation on absolute error rates is now
quantified. Deviation D-016 records that the experiment is post hoc.

## What a reviewer can still say

That it is one cohort, one organism, one drug class, and that the pooled
mechanism-only test is underpowered (n = 12). All three are in the manuscript
and in risk report §1.3. The right answer to the first is more drug classes,
which this project did not have the data to do well.
