# Phase I — adversarial review, rounds 6–10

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

---

## Round 6 — Hostile reviewer: "what is actually new?"

**6.1 MAJOR. Each ingredient has been published; the Introduction concedes this and then does
not sharpen the claim enough.** Leakage in genomic prediction is known. CLSI/EUCAST
discordance is quantified. Intermediate handling is a known nuisance. A hostile reviewer will
say the paper rediscovers three known things and tabulates them.

The defensible novelty is narrower than the paper currently implies, and is worth stating in
one sentence rather than leaving the reader to assemble it: *these effects have not previously
been placed on a common scale under a design that holds the genome set fixed, and the
comparison of their magnitudes — not the existence of any one of them — is the result.* The
second genuinely new element is the **untrained incumbent as a leakage probe**, which to our
knowledge has not been used this way.
*Disposition: state both in one paragraph; drop any implication that leakage itself is news.*

**6.2 MINOR. "At least one widely used comparison is invalid" (end of §1) is vague.**
It refers to cross-convention balanced accuracy. Name it there.

---

## Round 7 — Internal-consistency reviewer

**7.1 MAJOR. The catalogue-invariance argument is overstated, and a sharp reviewer will catch
it.** §3.6 presents the catalogue's bit-identical score as empirical evidence that the trained
models' drop is leakage. But for a deterministic per-genome rule evaluated on a *complete*
partition, pooled metrics are **mathematically invariant** to the partition. The flat line is
an identity, not an observation, and a reviewer who notices will distrust the surrounding
argument.

What the invariance actually establishes is still valuable and should be claimed precisely:
it confirms the pooled evaluation set is the *same set of genomes* under all three regimes, so
the trained models' loss cannot be attributed to a harder or different test set. That is the
step the leakage argument needs. It also verifies the partitioning code is correct — every
genome tested exactly once — which is a real check that could have failed.
*Disposition: restate. Claim the identity as a correctness check plus a same-test-set
guarantee, not as independent evidence.*

**7.2 MINOR. §3.6's temporal column sits in the same table as the other three** while resting
on 44.8% of each cohort. The caveat follows the table.
*Disposition: mark the column in the table itself, not only below it.*

---

## Round 8 — Reproducibility reviewer

**8.1 MAJOR. "Derived data available on request" is weak for a paper whose entire argument is
that undisclosed construction choices make results incomparable.** The paper asks the field to
be more transparent than it is being itself. This is a defensible position given a private
repository, but it must be acknowledged rather than passed over.
*Disposition: acknowledge the tension explicitly in Limitations.*

**8.2 MINOR. The pre-registration and deviation log are referenced but not reachable** by a
reviewer, for the same reason.
*Disposition: state that both accompany the submission.*

**8.3 PASS. Number traceability is strong.** `verify_manuscript_numbers.py` traces 175/175 and
137/137 numeric claims to generated files, with derived quantities individually explained.
This is better than most submissions and should be mentioned in the cover letter.

---

## Round 9 — Limitations-completeness reviewer

Checked the Limitations section against every known weakness in the repository record.
**Four are missing:**

**9.1** The 6,502 genuine MIC records discarded by the conservative admission rule (D-012).
**9.2** Four of eight pre-registered baselines unattempted (D-record / `baselines_status.md`).
**9.3** Non-independence of cohorts within species (Round 1.2).
**9.4** Temporal splitting evaluates 44.8% of each cohort; it is mentioned in Results but not
carried into Limitations where a reader looks for it.

**9.5 PASS.** The limitations that *are* present are unusually honest — particularly the
admission that breakpoints come from a third-party encoding and that an error there would
propagate.

---

## Round 10 — Presentation and figures

**10.1 MAJOR. Figure captions are not in the manuscript.** Four figures exist and are
referenced by the dashboard and provenance file, but Section 3 contains no figure callouts and
no captions. A Frontiers submission needs both.
*Disposition: add callouts and captions tied to the generated files.*

**10.2 PASS. Figure 4 is now sound.** Direct labels on every series, the control visually
distinguished, palette validated (no failures; the contrast warning is discharged by the
labels). No collisions.

**10.3 MINOR. Tables in Section 3 bold the "best" cell in several places** (`merge_to_r` in
3.7, `names_standard` in 3.4). Bolding a winner invites the reading that the paper is
recommending it, which §3.7 explicitly argues against.
*Disposition: keep the bold where the point IS the contrast; remove where it implies a
recommendation.*

---

# Summary of dispositions

| # | Severity | Finding | Action |
| --- | --- | --- | --- |
| 4.1 | BLOCKER | §2.1 contradicts D-012 | rewrite §2.1 |
| 5.1 | BLOCKER | Discussion is a placeholder | write §4 |
| 5.2 | BLOCKER | References empty | write |
| 1.1 | BLOCKER | No multiplicity correction in new analyses | add BH + q-values |
| 1.2 | MAJOR | Cohorts not independent | disclose + species-level sensitivity |
| 2.1 | MAJOR | Clinical unusability not stated | state in Discussion + Abstract |
| 2.2 | MAJOR | VME denominator moves across Intermediate rules | recompute on common-R subset |
| 3.1 | MAJOR | Baselines unattempted | add to Limitations |
| 3.2 | MAJOR | No tuning described | state, disclaim model ranking |
| 4.2 | MAJOR | D-012 cost absent from Limitations | add |
| 6.1 | MAJOR | Novelty claim unsharpened | one paragraph |
| 7.1 | MAJOR | Catalogue invariance overstated | restate precisely |
| 8.1 | MAJOR | Transparency tension unacknowledged | acknowledge |
| 10.1 | MAJOR | No figure captions or callouts | add |
| 1.3, 2.3, 4.3, 6.2, 7.2, 8.2, 10.3 | MINOR | see rounds | apply |
