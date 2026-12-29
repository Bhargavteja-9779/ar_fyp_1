**Ragavan K**
School of Computer Science and Engineering
Vellore Institute of Technology

To the Editors, *Frontiers in Microbiology*
Section: Antimicrobials, Resistance and Chemotherapy

---

Dear Editors,

I am submitting **"How much of antimicrobial resistance prediction is the dataset?
A fixed-genome decomposition of four construction choices"** for consideration as
an Original Research article.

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

**What the paper does not claim.** No model here is clinically usable, and the
Discussion says so plainly. Very major error runs 0.24–0.46 against regulatory
expectations in the low single digits. The contribution is a measurement, not a
predictor, and I would rather state that than let a balanced accuracy of 0.79
under a random split imply otherwise.

**On rigour.** The hypotheses, grid, metrics and seeds were registered before any
model was fitted; twelve subsequent deviations are logged with their reasons,
including two that invalidated completed work and forced the full grid to be
re-run rather than patched. Every numeric claim in the manuscript — 248 of them —
is machine-traced to a generated file by a script included with the submission;
that check caught two faults in my own drafting before submission. Four of eight
pre-registered baselines were not attempted for want of compute, and this is
stated in the Limitations rather than passed over.

**Related submission.** A companion manuscript by the same author, on metadata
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
funding or competing interests to declare. I have no preferred or excluded
reviewers.

Thank you for your consideration.

Yours sincerely,

**Ragavan K**
