# Phase M — selective prediction, and the dashboard demonstration

**Model: Opus 5, high.** Requested after Phase L: raise novelty and make the work read as
solving a real problem; compute was explicitly unconstrained.

## The decision

The paper's weakness and its headline were the same sentence: very major error of 0.24-0.46
means no model here may report a result. Rather than argue the models are better than they
are, the extension asks the question a diagnostic laboratory actually asks -- whether a
*subset* of the caseload can be cleared early while the rest goes to culture. That is
selective prediction with a one-sided rule-out rule, and it has the property that made it
worth doing: the achievable coverage is itself a function of how the data were split, so the
new result is the existing result restated in units a deployment decision is made in.

## What was run

900 cells (15 pairs x 4 regimes x 3 models x 5 seeds), 811 of which produced out-of-fold
probabilities; 15 minutes on 4 cores. Probabilities were not cached by the main runner, so
`scripts/selective_prediction.py` is a separate resumable runner reusing the identical cohort
and fold construction.

## Three things the work got wrong first, and how they were caught

**The threshold did not generalise.** Selecting the highest-coverage threshold whose point
estimate cleared a 3% target returned 20% error on held-out isolates, with a coverage standard
deviation of 0.34. The selection was fitting the calibration sample's luck. Replaced with a
one-sided Clopper-Pearson upper bound plus a minimum of 20 released isolates; realised
held-out error is now 0.0067 against the 3% target. Regression-tested.

**The curve code was O(n^2) and did not finish.** Rewritten as a sort plus two cumulative
sums, with ties released together rather than split across the threshold. Also tested.

**The demonstration misrepresented the system -- in the pessimistic direction.** The first
export took the worst failure from every cohort, which made 14 of 41 released cases very major
errors, a 34% rate. A success-only reel and a failure-enriched reel are the same mistake. The
cases are now a uniform random draw from 35,556 real predictions, with real failures reachable
on demand, flagged, and excluded from the tally. Rendering then showed the cases were sorted by
probability, so browsing walked safest-first and the first six were always released and always
correct; the sample is now shuffled.

## The dashboard demonstration

Real genomes, real detected resistance genes, real out-of-fold probabilities under
leakage-controlled splitting, real laboratory results. The viewer steps through isolates, sees
the release decision, and reveals the outcome. The release threshold is read from the analysis,
not chosen for the demonstration. Rendering caught a label collision (the threshold caption ran
through the probability figure) that no validator would have reported.

## What is deliberately not claimed

Not a validated triage rule. Calibrated and evaluated within one archive. Exploratory and
post-registration (D-013). In 19 of 42 cohort-models nothing is releasable at all, and the
very major error among released isolates, 0.0666, remains above device-regulatory
expectations -- so Section 4.3's conclusion stands unretracted.
