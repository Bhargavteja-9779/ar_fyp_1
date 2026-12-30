# Phase L — reviewer-risk report and readiness verdict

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

**Model:** Opus 5. **Written after** ten adversarial review rounds, the fixes they forced,
and the assembly of both submission packages.

---

## 1 Verdict

**Paper 1 — "Predicting the laboratory, not the resistance: data construction choices set reported accuracy in genome-based antimicrobial susceptibility prediction"
→ *Frontiers in Microbiology*. READY TO SUBMIT. Expected first decision: major revision.**

*Verdict unchanged after the mutation-feature work (D-016), its capacity-matched
control (D-017) and its extension to three further cohorts (D-018), but the paper is
stronger and its risk profile has shifted. Two changes in this round **weakened** claims, and both are
reported in full. Running the capacity control in all four cohorts (D-019) showed that it
supports the mechanism dissociation in* E. coli *alone: in* S. aureus *the matched random
draws carry 0.1090 against 0.1203 for the mutations, so there the
mutations behave like any set of that size, and in* P. aeruginosa *the control is degenerate
because its draws sit at chance under both regimes. Fixing a cache bug that pooled cohorts
was what made that visible; no published number changed, and the bug is recorded in D-019
rather than quietly corrected. The four-cohort extension (D-018) was the other: mechanism features reduce the leakage penalty in
3 of 4 cohorts and remove it in
1, and in* N. gonorrhoeae *they do not reduce it at all
(0.3587 to 0.3802). The manuscript was changed to the
weaker claim rather than the result set aside, and the exception is now the most
reviewer-resistant part of the section, because it supplies the condition under which the
mechanism holds instead of asserting that it always does. The
single most predictable reviewer objection — "your feature set cannot represent
point mutations, so your effect is an artefact of an impoverished
representation" — is now answered with an experiment rather than a paragraph, and
the concession it forces (the absolute error rates are partly a representation
artefact) has been made in the abstract. The paper's explanation of its own
headline effect is no longer an assertion, and it is now bounded: 10 capacity-matched draws of
13 random accessory genes keep a penalty of
0.1492 where 13 causal features
keep 0.0005, so the mechanism is measured. What has not changed is the
honest weakness: it is one drug class, three of the four cohorts hold fewer than 700
genomes, and nothing here extends to resistance carried by acquired genes, where the
accessory genome is the mechanism and no separation of the two exists.*

*Paper 2 gained a second figure late: the value distributions of the two largest
adjudicated pairs, which is the evidence the adjudication runs on and had been
left in prose. Both panels hold records the archive labels mg/L and attributes to
disc diffusion, so both are disputed; one sits entirely above 6 on whole
millimetres and the other is 99.5% below 6 on a doubling ladder. A reader can now
see the discriminator rather than take the summary statistic on trust.*

**Paper 2 — "A disc is six millimetres across"
→ *Frontiers in Bioinformatics*. READY TO SUBMIT. Expected first decision: major revision,
with a real chance of minor.**

*Updated after Paper 2's own ten-round adversarial review, which it had not previously had.
Two blockers were found and fixed, one of them substantive: the inversion test in Section 3.4
contained no zone-diameter records at all, so the inference the section drew from it was
invalid. The conclusion was unaffected — it rests on the adjudication — but the argument had to
be rewritten. The review also added three measurements the paper lacked, and all three came
back in its favour: the classification cutoffs leave the primary verdict invariant across a
400-point grid, the reference set is uncontaminated (0 of 41 pairs), and a phenotype-presence
signature from an independent field corroborates the partition. On balance the paper is
stronger than before the review and my expectation for it is unchanged.*

Neither is a candidate for acceptance without revision, and I would distrust any assessment
that said otherwise. The target set in the brief was *major revision or better* at first
decision, and I judge both to meet it. Paper 2 is the safer of the two: its claim is narrower,
its evidence is a measurement rather than an inference, and its central finding contradicts
the convenient answer, which reviewers tend to read as a sign the work was not steered.

The honest reservation is that neither paper reports a new method or a better predictor. Both
report that something widely assumed is not true. That is a real contribution and it is the
kind a reviewer can also dismiss as negative or incremental if they are unsympathetic. The
mitigation is not rhetorical: it is that the measurements are paired, controlled, pre-registered
and traceable, and that the papers say plainly what they do not show.

**Update — Section 3.9 changes the shape of that reservation for Paper 1.** The
selective-prediction analysis gives the paper something it previously lacked: a result stated
in a quantity a laboratory would act on, rather than a difference in a classification metric.
"A random split indicates 24.95% of the caseload could be cleared early, study-aware splitting
supports 14.88%" is a sentence an applied reviewer can use, and it answers the "so what"
directly. It also produced a finding the metric comparison could not reach — that for 19 of 42
cohort-models no safely releasable subset exists under either protocol.

Two cautions attach to it and both are in the manuscript. It is exploratory and
post-registration (D-013), which a strict reviewer will weigh, and it is calibrated and
evaluated within the same archive, so it bounds what this data supports rather than
predicting prospective performance. I judge it to raise Paper 1's expected decision slightly
within the major-revision band rather than to move it to minor.

### 1.1 What a benchmark against the venues actually showed

The brief asks whether these papers have a chance of acceptance at the chosen
journals, benchmarked against what those journals publish. That question
splits into one I can answer with evidence and one I cannot, and the second is
worth stating first.

**I cannot estimate a probability of acceptance, and no number offered as one
would be real.** CrossRef and Europe PMC list what was *published*. The
denominator — what was submitted and rejected — is not public for either
journal. There is no base rate to condition on. Any percentage here would be
invented, and `scripts/journal_fit_report.py` is written to refuse to produce
one; a test fails if the report ever acquires an acceptance figure.

What can be measured is whether a manuscript looks like what the venue prints.
165 recent articles matching this subject area were harvested from both
journals (`results/benchmark/journal_corpus.json`). On that comparison the
papers were, before this round, conspicuously atypical in one respect:

| | Venue median refs | IQR | This manuscript, before | Percentile |
| --- | --- | --- | --- | --- |
| *Frontiers in Microbiology* | 51 | 38–77 | 11 | 2.9 |
| *Frontiers in Bioinformatics* | 48 | 36–64 | 9 | 1.1 |

Worse than the counts was what sat behind them: of Paper 1's 11 references, 4
were cited in the text; of Paper 2's 9, **none** were. A reference list that
the text never engages is a reviewer's first impression and an unfavourable
one, independent of the quality of the work. This is the single most likely
cause of a poor first impression that I found, and it was entirely
self-inflicted.

Both bibliographies were rebuilt against verified sources (D-015). Paper 1 now
carries 43 references at the 36th percentile of its venue, Paper 2 carries 36
at the 23rd — both inside the interquartile range — and every one is cited
where the text makes a claim it supports. Length, figure and table counts were
already typical.

**Does this change my verdict? Modestly, and only for Paper 2.** The
substantive content of both papers is what it was; a bibliography does not make
an argument stronger. What it removes is a specific, avoidable reason for an
editor or reviewer to form an unfavourable view before reaching the argument.
Paper 2, whose text previously cited nothing at all, benefited most: a data
quality paper that does not locate itself in the metadata quality literature
invites the question of whether the author knows that literature exists. I now
place Paper 2 at major revision with a genuine chance of minor, and leave
Paper 1 at major revision.

### 1.2 The weak-models objection is now answered, within a stated bound

Section 2.5 of this report has carried, since the first draft, a residual
objection I could not close: that construction effects measured on modest
learners need not transfer to strong ones. A higher-capacity arm was added
(D-014) and the objection does not survive in its strong form — the best model
is best under both protocols and still loses 0.1130 balanced accuracy
(*p* = 3.34×10⁻⁶).

It is closed only within a bound the manuscript states. The experiment varies
model capacity, not feature richness, and with a mean of 208 binary gene
indicators per cohort the representation is plainly the binding constraint, not
the learner. A reviewer may still ask what a mutation-aware or sequence-based
feature set would do. That question is open, it is named as open in
Section 3.10, and answering it would require calling point mutations across
17,449 genomes — out of scope here, and the most defensible single next
experiment for either paper.

I also removed a claim this experiment appeared to support. See D-014: the
first analysis reported the leakage penalty *growing* with model capacity. It
does not, and the slope that suggested it was an artefact of the untrained
baselines.

---

### 1.3 "Your features cannot represent the mechanism, so the result is an artefact"

**The strongest remaining objection to Paper 1, and it is now partly conceded.**
A reviewer can say: you report a large leakage penalty on a feature set of gene
presence/absence, but for several of your drugs resistance is caused by point
mutations your features cannot express. Your models are therefore learning
population structure because that is the only signal available to them, and your
headline effect is an artefact of a deliberately impoverished representation.

**What we did about it.** Section 3.11 adds QRDR substitutions in *gyrA* and
*parC* for the ciprofloxacin cohorts and repeats the whole comparison. The
objection is substantially correct on absolute performance and substantially
wrong on the headline effect.

- Correct on absolute level: 13 mechanism features reach
  0.9667 balanced accuracy under study-aware splitting where
  364 gene features reach 0.6803.
  The paper now states that its absolute figures are a floor set by the
  representation, in the abstract, in Section 4.3 and in the limitations.
- Wrong on the mechanism of the headline effect, and in a way that supports the
  paper: with mechanism features the leakage penalty in that cohort falls from
  0.1683 to 0.0005. That is the paper's own explanation
  confirmed — the penalty is carried by features that proxy lineage, and a feature
  set of causal determinants has nothing to proxy with. It behaves like the
  untrained catalogue control, which is bit-identical under both regimes.

**Residual risk, stated plainly.** This rests on one cohort. The other two
ciprofloxacin cohorts are 98.6%
and 3.8%
resistant and cannot carry the comparison; the manuscript says so before giving
the numbers rather than after. The pooled test across all three is not
significant for the mechanism-only feature set
(*p* = 0.47, n = 12), which
is absence of evidence at low power and is not reported as evidence of absence.
The experiment is post hoc (deviation D-016). A reviewer may reasonably ask for
more drug classes; the honest answer is that point mutations dominate for
fluoroquinolones and rifampicin, that we covered the first, and that for
acquired-gene drug classes the accessory genome *is* the mechanism so no such
separation exists to demonstrate.

**A second objection, which we raised against ourselves.** The explanation
above — that mechanism features carry no penalty because they cannot encode a
lineage — had an untested competitor: 13 features simply cannot
memorise what 364 can. We ran the control
(D-017): 10 random draws of 13 accessory genes,
identical folds, models and seeds. They retain a penalty of
0.1492, positive in all 40
draw-models, against 0.0005 for QRDR.
Capacity does not explain it. A reviewer who raises this objection will find
it already answered with data.

**Verdict: both objections are now answered with experiments rather than
arguments, and the concession the first forces has been made in the
abstract.**

### 1.4 Abstract length — limit UNVERIFIED

**What we tried.** Fetched https://www.frontiersin.org/guidelines/author-guidelines
and the Frontiers in Microbiology article-types page. Neither states a word
limit for the abstract. The guidelines say only "Please pay close attention
to the word count limits" and defer to the article-types page, which gives
only the whole-article figure of 12,000 words. **The abstract limit is
therefore UNVERIFIED**, and we have not found it stated anywhere we can
cite.

**Where we landed.** The abstract was 768 words, which is far outside normal
practice whatever the stated rule, and was cut to 482. It is structured, as
the guidelines require, and carries eight keywords, the stated maximum.

**Residual risk.** An editor may still ask for roughly 350. That is a
request to shorten, not a rejection, and the paper should not lose findings
pre-emptively against a limit nobody has published. If the request comes,
cut in this order, which removes reporting detail and no claim:

1. The deployment sentence (24.95% / 14.88%) — the finding survives in
   Section 3.9 and in the Discussion.
2. The Intermediate-rule inversion sentence — Section 3.7 carries it.
3. The second half of the capacity-control sentence (the fall to chance),
   keeping the penalty figure.

That reaches approximately 360 words without touching the splitting result,
the catalogue control or the feature-set finding.

## 2 The five things most likely to cost a recommendation

**2.1 "This is not new — leakage in genomic AMR prediction is already documented." (HIGH)**
Hu et al. 2024 benchmarked four tools across phylogeny- and homology-aware folds against a
rules-based tool; Moradigaravand et al. 2018 showed population structure alone reaches 0.79 in
*E. coli*. A reviewer who knows that literature will reach for it immediately.
*Standing:* this is the single most likely objection, and it is partly fair. Section 4.2 now
names both papers, states what they already established, and restricts our claim to the part
that is ours — the relative magnitude of the splitting protocol against the other construction
axes, with the genome set held fixed. We no longer claim the untrained-incumbent device as
novel. If a reviewer still finds the remaining claim too thin, the paper survives only on the
strength of the decomposition being useful, not on priority.

**2.2 "Your cohorts are not independent, so your statistics are inflated." (MEDIUM, mitigated)**
True, and we found it ourselves in review round 1. Several antibiotics within a species draw
on overlapping genomes; *E. coli* alone supplies a large share. The cohort-level *p*-values are
anticonservative.
*Standing:* mitigated as well as it can be. The analysis is repeated with the species as the
unit, where the effect survives at 7 of 7 species concordant, and the species-weighted effect
is *larger*, not smaller. Both are reported. A reviewer may still want a mixed-effects model;
that would be a reasonable revision request and is straightforward to supply.

**2.3 "You did not tune anything, so your model comparison is meaningless." (MEDIUM)**
Correct. No hyperparameter search was run for any family.
*Standing:* disclosed in Limitations, and the paper explicitly disclaims the rankings *among*
model families. The construction-choice claims are measured with the model held constant, so
tuning does not threaten them. The risk is a reviewer who does not accept that separation.

**2.4 "Four of eight pre-registered baselines are missing." (MEDIUM)**
Including a pretrained genomic language model.
*Standing:* disclosed, with the reason — compute. A reviewer entitled to insist would be asking
for work this project cannot do on four CPUs. If insisted upon, the honest responses are to
narrow the claims further or to decline the comparison explicitly.

**2.5 "Your admission rule throws away 6,502 valid records." (LOW–MEDIUM, self-reported)**
It does, and we proved it ourselves: the method field is wrong for 22.8% of adjudicated
disputed records.
*Standing:* this started as a contradiction between Paper 1 and our own evidence and was a
blocker in review round 4. Section 2.1 now describes the rule as conservative rather than
correct and names the cost. A reviewer raising it is agreeing with the paper.

---

**2.6 "Your deployment claim is calibrated and tested on the same archive." (MEDIUM — new)**
Section 3.9 selects thresholds on a calibration half and scores them on a held-out half, which
defeats in-sample threshold optimism and is stated as such. It does not defeat the deeper
objection: both halves come from the same pooled out-of-fold predictions over the same public
archive, so the coverage figures estimate what this data supports, not what a laboratory would
obtain on its own isolates.
*Standing:* fair, unanswerable with the data available, and conceded explicitly in Section 4.3
and the Limitations. No prospective evaluation has been performed and the manuscript says the
operating points are not a validated triage rule. A reviewer may still ask for external
validation on an independent collection; that would be a reasonable major-revision request and
we could not satisfy it without new data.

**2.7 "Nineteen of forty-two cohorts release nothing — is the mean meaningful?" (MEDIUM — new)**
The coverage distribution is bimodal, so a mean of 14.88% does not describe a typical cohort.
*Standing:* correct, and the manuscript says so rather than leaving it to be found. Section 3.9
reports the split explicitly, Figure 5A draws the 19 at the origin with a label, the Limitations
state that a laboratory could not infer its own achievable coverage from the mean, and the
per-cohort values ship as supplementary S8. The paired Wilcoxon is computed over all 42 pairs
including the ties, which is the conservative choice: dropping them would raise the apparent
effect.

---

**2.8 "Your Section 3.4 inference does not follow." (WAS A BLOCKER — now fixed)**
The published draft read a failed inversion prediction as evidence against the all-zones
account. Counting the test's records by verdict showed 0.0% came from zone-diameter pairs and
98.9% from genuine-MIC pairs, with 2,040 of 2,071 susceptible records in a single pair that the
paper itself classifies as a genuine MIC.
*Standing:* a competent reviewer would have found this, and it would have been the most
damaging single comment the paper could receive, because it attacks the pivot of the results
section. It is now corrected in the text, the reason is given (no zone-diameter record carries
a depositor phenotype), and the failure is reported as the authors' own rather than smoothed
away. The residual risk is that a reviewer reads the correction as evidence of carelessness
rather than of checking; I judge that less likely than the alternative, but it is real.

**2.9 "The 22.8% figure is cutoff-dependent." (LOW — disclosed)**
The genuine-MIC share ranges 14.79%–22.77% across the cutoff grid.
*Standing:* fair, now stated in the abstract, the results and the limitations, with 22.8%
labelled as the upper end. The primary claim, the 75.5% zone share, is identical at all 400
grid points, which is the stronger half of the finding and the half the title rests on.

**2.10 Concurrent submission overlap — found late, and it had made a cover letter untrue.**
Both cover letters stated that the two manuscripts "share no text, no figure and no result".
That was false. Paper 1's Section 2.1 reproduced Paper 2's central result in prose — the
three-way partition, its shares, the 6 mm discriminator and the adjudicated total — without
citing it, while both papers were to be submitted at the same time. Simultaneous submission of
two papers reporting the same novel measurement, neither acknowledging the other, is the
pattern editors screen for, and the cover-letter sentence would have turned an overlap problem
into a candour problem.
*Fixed in both directions.* Paper 1 now states only what its own filter requires: that
adjudicating on values resolves the block in both directions, and that preferring the method
field costs it 6,502 records. The partition, the shares and the mechanism are left to Paper 2,
where they belong. Both cover letters now name the single shared figure explicitly, say which
paper establishes it and why the other repeats it, and confirm that nothing else is shared.
*Residual risk:* low, and lower than the risk of leaving it. The author's instruction that the
papers not cite each other is preserved.

---

## 3 What is unverified, and what was tried

**3.1 Q1 status of both journals — PARTIAL, not VERIFIED.**
Frontiers' own impact page states Q1 for JIF and CiteScore, attributed to JCR 2025 released
2026, and several third parties agree, reporting rank 38/163 in Microbiology. The authoritative
registry could not be read: Clarivate's Master Journal List renders client-side and returns a
67-character body to a non-browser fetch, and its internal API was likewise unusable. **One
third-party source disagrees and reports Q2**, one reports the 5.8 figure as a 2023 rather than
2025 JIF, and one reports 4.5 for 2025. Those disagreements are recorded rather than smoothed.
*Consequence:* the brief's Q1 requirement is met on publisher self-report corroborated by third
parties, not on the registry. If a reader with Web of Science access finds anything other than
Q1, the documented fallbacks apply.

**3.2 Submission-to-acceptance is a probability, not a promise.**

| Journal | n | Median | IQR | ≤45 d | ≤72 d |
| --- | --- | --- | --- | --- | --- |
| Frontiers in Microbiology | 374 | **61 d** | 42–85 | 31.3% | 63.1% |
| Frontiers in Bioinformatics | 379 | **70 d** | 47–98 | 22.4% | 53.3% |

Computed from publisher-deposited PubMed `<History>` dates, not from marketing claims. Both
clear the 72-day hard ceiling **at the median**; neither clears the 45-day target at the median.
Paper 2's venue sits 2 days inside the ceiling, and barely half its accepted papers cleared it.
Two cautions a reader should carry: these are **accepted papers only**, so rejected and
long-revision manuscripts are invisible, and submission-to-acceptance is **not** first-decision
time. Frontiers publishes no decision-time figure on the pages fetched; a third-party "77 days"
claim was seen and is **not used**.

**3.3 The outstanding citation — FOUND AND CLOSED, and the claim corrected with it.**
Paper 1's Introduction referred to a published source on CLSI/EUCAST discrepancies for which
no resolvable identifier had been recorded. It has been located: Cusack TP, Ashley EA, Ling CL,
Rattanavong S, Roberts T, Turner P, et al., *Clinical Microbiology and Infection*
2019;25(7):910–911, doi:10.1016/j.cmi.2019.03.007, metadata verified from NCBI (PMID 30910717,
PMC6587648).

Finding it also corrected the claim. The draft described it as a **systematic review**; it is a
letter reporting the authors' own literature search. The text now says what the source actually
supports — that of 20 articles whose main aim was the comparison, 19 reported significant
discrepancies in at least one pathogen–antimicrobial combination, with EUCAST generally
yielding lower susceptibility — rather than inflating a letter into a systematic review.

*Noted as a process point:* the edit that was supposed to add the leakage citations earlier in
the same sentence had silently failed, because the replacement targeted "Each ingredient is
known individually" while the manuscript reads "Each of these is known individually", and that
one edit was applied without an assertion. It is fixed, and it is the reason every other
manuscript edit in this project asserts its target matches exactly once before replacing.

**3.4 Two papers in the literature matrix were never obtained.**
`10.1016/j.cmi.2022.05.024` and `10.1093/bib/bbab313`, neither open access. Both exist and
their metadata is CrossRef-verified; neither is characterised beyond its title and abstract
anywhere in either manuscript.

**3.5 A suspected competitor in Paper 2's target journal — CHECKED AND CLOSED.**
`10.3389/fbinf.2026.1885813` was flagged in Phase B and left unexamined. Retrieved during this
phase: it is a graph-neural-network versus classical-ML comparison for carbapenem resistance in
*A. baumannii* on 2,448 genomes. It is a prediction-methods paper and competes with neither
manuscript. It is mild positive evidence of scope fit.

**3.6 BV-BRC circularity — OPEN.**
Whether the archive's own resistance annotations were themselves derived from models trained on
archive data could not be established. Relevant because 91.18% of susceptibility records in the
archive carry computational rather than laboratory evidence. Both papers filter to laboratory
evidence, which contains the risk but does not resolve the question.

---

## 4 What is incomplete, stated plainly

- **Paper 1 reports no new predictor and makes no clinical claim.** Very major error runs
  0.24–0.46. Nothing here is usable in a laboratory.
- **Temporal splitting evaluates 44.8% of each cohort.** Forward-chaining never tests the
  earliest block, so that column is not interchangeable with the other three. Disclosed in the
  Results, the Limitations and the Figure 4 caption.
- **The splitting effect is heterogeneous**, from +0.004 in *S. pneumoniae* to +0.298 in
  *S. aureus*. The averages are not a constant to subtract from published figures, and the
  papers say so.
- **Features are gene presence and absence**, so point mutations driving fluoroquinolone and
  rifampicin resistance cannot be represented.
- **The repository is private**, at the user's instruction. A paper arguing for disclosure is
  submitted without an open repository. Acknowledged in Paper 1 Section 4.5 rather than passed
  over, and mitigated by shipping the pre-registration, the twelve-entry deviation log, the
  number-trace report, the literature matrix with per-entry verification status, and the 66,589
  genome accessions as supplementary files, so a reviewer can rebuild the cohort without it.
- **Word counts: resolved, and both papers are comfortably within the limit.**
  This was previously logged here as unverified. Frontiers' author guidelines
  state that manuscript length "includes only the main body of the text,
  footnotes, and all citations within it" and "excludes the abstract, section
  titles, figure and table captions, contents of tables and boxes, funding
  statement, acknowledgments, and references in the bibliography", against a
  12,000-word cap for Original Research confirmed on both journals'
  article-types pages. Counted that way by `scripts/word_count.py`, Paper 1 is
  **9,244** words
  (2,756 of headroom) and Paper 2
  is **6,181**
  (5,819). The whole-file
  figures of 12,770 and 8,649 are not the measure the publisher uses. One
  residual: the guidelines do not specify how in-text citations are tokenised,
  so the journal's own count may differ slightly from this one — immaterial at
  this margin.
- **The reference expansion cites 37 works resolved by machine from title to
  DOI, not works read in full.** Each is cited for a claim its title and
  abstract support — that a tool exists and does what it is named for, that a
  problem has been studied — and none is cited for a specific numerical
  finding. That is a defensible standard for background citation and it is the
  standard applied, but it is weaker than having read each paper, and a
  reviewer who checks a citation closely is entitled to expect the stronger
  one.

---

## 5 What would change the verdict

| If this happened | Verdict becomes |
| --- | --- |
| A reader with WoS access finds either journal is not Q1 | Switch to the documented fallback venue |
| A reviewer requires the four missing baselines | Negotiate scope, or narrow the claims; do not fabricate |
| A reviewer requires a mixed-effects reanalysis | Supply it; the data supports it and it would strengthen 2.2 |

---

## 6 Integrity statement

No number in either manuscript, in any figure, or on the dashboard was written before the code
producing it had been run. All 336 numeric claims in Paper 1 and 154 in Paper 2 are
machine-traced to generated files by a script shipped with the submission. That check caught
two faults in my own drafting — three figures quoted from an unsaved interactive computation,
and a set of percentages computed against an undeclared denominator that read as a partition
while silently dropping 399 records.

Twelve protocol deviations are logged, including two that invalidated completed work: a
method/unit contradiction found after the full grid had run, which forced deletion of every
completed cell and a re-run rather than a patch, and a change of primary cross-convention
metric after we established the conventions do not share a label space.

Negative and inconvenient results are retained, not discarded: the inversion hypothesis that
failed in the wrong direction, the Kolmogorov–Smirnov test that classified nothing, the
`exclude` rule that is flattered by deleting the hardest isolates, and the finding that our own
conservative admission rule is wrong for 22.8% of the records it judges.
