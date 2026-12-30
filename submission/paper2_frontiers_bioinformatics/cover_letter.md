**Ragavan K** (corresponding author)
ragavan.k@vit.ac.in
School of Computer Science and Engineering
Vellore Institute of Technology, Vellore, Tamil Nadu 632014, India

On behalf of: Bhargav Teja P N, Lanka Sree Chathurya, K. Arun Reddy, Ragavan K

To the Editors, *Frontiers in Bioinformatics*

---

Dear Editors,

We are submitting **"Neither field is authoritative: a testing-method and
measurement-unit contradiction in a major public genome archive resolves in both
directions"** for consideration as an Original Research article.

**The problem.** A widely used public archive of bacterial genomes with laboratory
susceptibility results carries, for each record, a field naming the testing method
and a field naming the measurement unit. For a substantial block of records these
two fields contradict each other: the method names a technique that cannot produce
a minimum inhibitory concentration while the unit claims one, or the reverse.
Anyone building a dataset from this archive must decide which field to believe,
and the decision changes which records are admitted and what their values mean.

**What the paper does.** It adjudicates the disagreement on the measured values
themselves rather than on either field, across 367,346 records, and finds that
**the obvious answer is wrong**. The disagreement does not resolve in one direction.
Of 28,561 disputed records in pairs large enough to decide, 21,577 (75.5%) are
zone diameters whose unit field is wrong, but 6,502 (22.8%) are genuine minimum
inhibitory concentrations whose method field is wrong; 482 are an inseparable
mixture. Neither field is authoritative, and a filter that trusts either one
uniformly will corrupt part of its dataset.

The discriminator is physical rather than statistical. A zone diameter is read
from the edge of a 6 mm disc and therefore cannot be smaller than 6; an MIC
frequently is. We want to draw attention to a negative result that shaped the
method: **a Kolmogorov–Smirnov test was tried first and discarded as useless here**.
At this sample size it rejected every pair, including one whose medians agreed to
three decimal places at p = 5 × 10⁻¹⁵⁸. The paper reports that failure and the
effect-size-plus-physical-floor criterion that replaced it, because a reader
tempted by the same test should know why it does not work.

**Why it matters practically.** The paper quantifies what the contradiction costs
downstream: which species–antibiotic pairs remain derivable under a correct filter,
and how much data each candidate rule discards. It also states the cost of the
conservative choice — preferring the method field throws away 6,502 sound records —
rather than presenting that rule as free.

**On rigour.** Every numeric claim in the manuscript, 154 of them, is machine-traced
to a generated result file by a script included with the submission. An error in
our own drafting was caught that way: a set of percentages computed against an
undeclared denominator that read as a partition while silently excluding 399
records. Reference metadata was retrieved from CrossRef by DOI rather than written
from memory.

**Related submission.** A companion manuscript by the same authors, on dataset
construction choices in resistance prediction, is being submitted concurrently to
*Frontiers in Microbiology*. Neither cites the other and neither depends on the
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
