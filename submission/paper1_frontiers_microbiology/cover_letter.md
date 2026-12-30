**Ragavan K** (corresponding author)
ragavan.k@vit.ac.in
School of Computer Science and Engineering
Vellore Institute of Technology, Vellore, Tamil Nadu 632014, India

On behalf of: Bhargav Teja P N, Lanka Sree Chathurya, K. Arun Reddy, Ragavan K

To the Editors, *Frontiers in Microbiology*
Section: Antimicrobials, Resistance and Chemotherapy

---

Dear Editors,

We are submitting **"Predicting the laboratory, not the resistance: data construction choices set reported accuracy in genome-based antimicrobial susceptibility prediction"** for
consideration as an Original Research article.

**The problem.** Published accuracies for genome-based resistance prediction are
routinely compared with one another although the studies behind them admitted
different records, applied different breakpoint standards, handled Intermediate
isolates differently and split their data differently. Any of those decisions
moves the headline number. Nobody had measured how much, or which one matters
most, so a reader facing two figures has no basis for preferring either.

**What the paper does.** It holds the genome set fixed and varies one construction
decision at a time, across 66,589 genomes and 367,346 susceptibility records from
a public archive, in 13,311 completed experimental cells. The decisions are not
of comparable size. The splitting protocol dominates at 0.10–0.12 balanced
accuracy; requiring a record to name its testing standard is worth 0.017; the
handling of Intermediate isolates, restricted to the comparison that runs on an
identical genome set, is worth 0.0094. The ordering is the contribution.

Two features may interest reviewers particularly. First, an **untrained resistance-gene
catalogue is scored alongside the models under every regime**. Because it does not
learn, it cannot carry population structure from a training fold into a test fold,
and its invariance confirms that the pooled evaluation set is the same genomes in
every column — so the trained models' loss cannot be a harder test set. Second,
the cross-convention comparison is **not** reported as balanced accuracy, because the
conventions do not share a label space: EUCAST has withdrawn the Intermediate
category for several of these agents, so in every complete cell one convention
yields two classes where another yields three, and a class-averaged metric would
compare chance levels of 1/2 and 1/3 as well as methods.

Third, and added late, the paper asks whether its own headline effect is an
artefact of a feature set that cannot express point mutations. For the one
ciprofloxacin cohort balanced enough to measure it, 13
quinolone-resistance-determining substitutions raise study-aware balanced accuracy
from 0.6803 to 0.9667 and collapse the
leakage penalty from 0.1683 to 0.0005. Because the
obvious reading of that — thirteen features cannot memorise what
364 can — would have been a mechanism we had asserted
rather than measured, we ran a **capacity-matched control**: 10 sets of
13 accessory genes drawn at random keep a penalty of
0.1492 in all 40 draw-models, and fall
from 0.6779 to 0.5287, which is chance.
What those features appeared to know was the submitting laboratory.

We then ran the same comparison in every ciprofloxacin cohort balanced enough to carry it,
and report that it **does not replicate uniformly**: mechanism features reduce the penalty
in 3 of 4 cohorts and remove it in
1, and in *Neisseria gonorrhoeae* they do not reduce it at
all (0.3587 with genes, 0.3802 with the mutations). Running the capacity-matched control in
all four cohorts narrowed it again, and against us: in *S. aureus* the matched draws carry
0.1090 against 0.1203 for the mutations, so there the mutations behave like any small
feature set, and in *P. aeruginosa* the control is degenerate because its draws sit at
chance under both regimes. We now state the dissociation as demonstrated in *E. coli* and
not established in general, rather than report the one cohort that supports it. The
model-free check passes there as elsewhere, so this is the argument's premise failing
rather than the residue calls: *N. gonorrhoeae* is clonal and its resistant lineages have
disseminated, so the mutations are close to a clone label there. We changed the claim to
the weaker one it supports — the penalty follows what the features encode about population
structure, and mechanism features escape it only where the mechanism is not itself
clonally distributed — rather than report the *E. coli* cohort alone.

**What the paper does not claim.** No model here is clinically usable, and the
Discussion says so plainly. Very major error runs 0.24–0.46 against regulatory
expectations in the low single digits. The contribution is a measurement, not a
predictor, and we would rather state that than let a balanced accuracy of 0.79
under a random split imply otherwise.

**On rigour.** The hypotheses, grid, metrics and seeds were registered before any
model was fitted; eighteen subsequent deviations are logged with their reasons,
including two that invalidated completed work and forced the full grid to be
re-run rather than patched. Every numeric claim in the manuscript — 366 of them —
is machine-traced to a generated file by a script included with the submission;
that check caught two faults in our own drafting before submission. Four of eight
pre-registered baselines were not attempted for want of compute, and this is
stated in the Limitations rather than passed over.

**Related submission.** A companion manuscript by the same authors, on metadata
contradictions in the same public archive, is being submitted concurrently to
*Frontiers in Bioinformatics*. Neither cites the other and neither depends on the
other: each stands and is read on its own. They are not wholly disjoint, and I
would rather say so than let an editor discover it. One measurement appears in
both — the count of records that a method-before-unit filter discards even
though their values are genuine concentrations. The companion establishes that
figure and is about it; this manuscript states it once, because a filter it
applies to its own data has a cost and that cost should not go unreported. No
other result, no figure and no passage of text is shared.

The manuscript is original, is not under consideration elsewhere, and has no
funding or competing interests to declare. We have no preferred or excluded
reviewers.

Thank you for your consideration.

Yours sincerely,

**Ragavan K**, on behalf of all authors
