# Phases P–S — authorship, dashboard, self-review, package

Model: Opus 5, high effort throughout.

## P — Authorship

Four authors (Bhargav Teja P N, Lanka Sree Chathurya, K. Arun Reddy,
Ragavan K), VIT Vellore with postcode, ragavan.k@vit.ac.in as corresponding.
Added the three statements Frontiers requires and that neither paper had:
CRediT contributions, funding, conflict of interest.

**Marked, not invented.** This document cannot establish who did what, or
whether a grant funded the work. The contribution split and the
no-funding declaration carry HTML comments asking the authors to confirm
or correct them before submission. They are the two things in the package
that are not derived from evidence.

The cover letters had drifted further than expected: Paper 1's quoted a
title the manuscript had not carried for several revisions, 248 numeric
claims against 336, and twelve deviations against seventeen. Both were
written for one author. A test now ties each letter to its manuscript.

## Q — The dashboard opening

A reviewer who does not know microbiology landed on a wall of prose. The
page now opens by showing the central claim instead of asserting it: dots
are genomes, plates are laboratories, and switching from a random to a
study-aware split turns two whole plates blue while the counter falls
0.7911 -> 0.6780.

Design decisions worth keeping:
- Held-out share is identical in both states, so the two pictures differ in
  arrangement and not in how much is held back.
- Layout is seeded, so a screenshot matches what a reviewer sees.
- Held-out dots lift and gain a ring; the change is never colour alone.
- The same numbers sit in a table beneath for anyone who cannot use the
  animation, including the catalogue control at 0.6153 either way.
- Two colours, not one per laboratory: a six-way categorical swarm failed
  CVD separation (pink against teal, deutan dE 4.4) and the identity of an
  individual study was never the point.

## R — Self-review of the new material

The round found one substantive problem and three smaller ones.

**Substantive.** Section 3.11 explained the missing leakage penalty by
saying mechanism features cannot encode a lineage, with an untested
competitor sitting next to it: thirteen features cannot memorise what 364
can. That is a mechanism asserted rather than measured, in a paper about
exactly that failure. Fixed by running the control (D-017), not by
softening the sentence. The control came back decisively in the paper's
favour.

**Smaller.** A line grading our own result as the paper's second most
consequential, removed. A dangling em-dash where the table should have
carried the random-split figure for the combined feature set. Seven
e-notation p-values on a typeset page. An abstract that had grown to 768
words.

**On the abstract.** Frontiers publishes no abstract word limit — checked
against the author guidelines and the journal's article-types page, both of
which give only the 12,000-word article figure. Recorded UNVERIFIED rather
than asserted. Cut to 482 anyway, with the exact order to cut further
recorded in risk report 1.4 should an editor ask for ~350.

## S — Package

Two manuscripts, 17 and 7 files, 16 shared supplementary items.
104 tests. 336 and 154 numeric claims machine-traced, zero untraced.
43 and 36 references, every one cited and resolved. 10,903 and 6,278 words
against a 12,000 limit. Dashboard renders in both themes with no console or
page errors.

## What a reviewer can still say, and we cannot answer

The feature-set result is one cohort, one organism, one drug class. The
right answer is more drug classes, and this project does not have the data
to do that well: for acquired-gene resistance the accessory genome *is* the
mechanism, so no separation between mechanism and population structure
exists to demonstrate. Stated in Section 3.11, the Limitations, and risk
report 1.3.
