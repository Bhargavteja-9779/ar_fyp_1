# Paper 2 — ten adversarial review rounds

*Model: Opus 5, high. Paper 2 had never been reviewed in its own right: the ten rounds in
`rounds_01_05.md` and `rounds_06_10.md` were written against Paper 1. Each round below attacks
a different joint, and four of them were settled by running code rather than by reading.*

Two findings are blockers and both have been fixed in the manuscript. One of them invalidates
an inference the paper leaned on.

---

## Round 1 — Are the adjudication cutoffs arbitrary?

**Objection.** A pair is called a zone diameter when under 5% of values fall below 6 and at
least 90% are whole numbers, and a genuine MIC at 70%/70%. Those four numbers are stated
without justification. Move them and the headline shares move.

**Tested.** `scripts/adjudication_robustness.py` re-classifies every pair over a 400-point grid
(sub6_zone 0.01–0.15, int_zone 0.80–0.99, sub6_mic 0.50–0.80, int_mic 0.50–0.80).

**Result — the objection is half right, and the half that is right is the secondary claim.**
The zone-diameter share is **0.755471 at all 400 grid points**: not one pair changes verdict
when either zone cutoff is moved anywhere in its range. The MIC share is **not** invariant, and
ranges **14.79% to 22.77%**. The only pairs that ever move are *N. gonorrhoeae* ciprofloxacin,
penicillin and tetracycline, which sit at 72.1%, 79.9% and 73.9% below 6 and so fail a stricter
80% rule.

**Disposition.** The manuscript now reports the sensitivity, states 22.8% as the upper end of a
14.8–22.8% range rather than a point estimate, and notes that the zone verdict is invariant.

---

## Round 2 — Is the 6 mm floor actually a floor?

**Objection.** "A zone diameter cannot be below 6 mm" is the decisive criterion. But many
laboratories record **0** for no zone of inhibition — growth right up to the disc. If such
records exist, the floor is not a floor and the criterion leaks.

**Tested.** Counted zero-valued and negative mg/L records directly.

**Result.** 30 zero-valued records in the whole archive subset, **all of them on the reference
(genuine-MIC) side**, none in the disputed block; no negative values. The floor holds for every
record the criterion is applied to. The concern is real in principle and empty in this data.

**Disposition.** The exclusion of non-positive values, and the count, are now stated in the
methods instead of being a silent `if v <= 0: continue`.

---

## Round 3 — The reference set is defined by the field the paper says is unreliable

**Objection.** This is the sharpest structural objection available. The thesis is that
`laboratory_typing_method` cannot be trusted. The adjudication then uses that same field to
decide which records are "genuine MICs" and uses those as the reference distribution. If the
field is also wrong in the other direction — zone diameters wearing an MIC method label — the
reference is contaminated and every median ratio in Table 2 is measured against a ruler made of
the same faulty material. The paper tested one direction only.

**Tested.** Applied the paper's own zone-diameter criterion to the reference set.

**Result.** **0 of 41 reference pairs** meet the zone criterion. The field fails in one
direction only, and the reference is clean by the paper's own standard.

**Disposition.** This is new evidence and it strengthens the paper rather than wounding it. A
reviewer would have asked; the manuscript now answers before being asked.

---

## Round 4 — Provenance and generalisation

**Objection.** One archive, one field pair, 8 species. Is the title's "neither field is
authoritative" licensed? And is this BV-BRC's error or an upstream depositor's?

**Result.** Already handled, and handled well. Limitations states that one archive and one field
pair were audited, and that depositor error, upstream harmonisation and schema migration cannot
be distinguished. The title is scoped to "a major public genome archive", not to archives in
general.

**Disposition.** No change. This round found nothing.

---

## Round 5 — BLOCKER: the inversion test cannot support the inference drawn from it

**Objection.** Section 3.4's turn depends on a failed prediction: reading disputed records as
MICs calls 3.62% of depositor-susceptible isolates resistant against 7.79% for genuine-MIC
controls, so "the premise was wrong". That inference requires zone-diameter records to be in
the test. Are they?

**Tested.** Counted the test's usable records by the verdict their pair received.

**Result — they are not. Not one.** Of 2,817 usable records, **0.0% come from zone-diameter
pairs and 98.9% from genuine-MIC pairs**; 2,040 of 2,071 susceptible records are a single pair,
*S. pneumoniae* penicillin, which the paper itself adjudicates as a genuine MIC. The test was
run almost entirely on records that are not zone diameters, so it could not have detected the
inversion it was looking for. Restricting both arms to pairs with at least 30 susceptible
records on each side leaves exactly **one** comparable pair.

**Why.** **21,567 of 21,577 zone-diameter records (100.0%) carry no depositor phenotype at
all**, so they are excluded before scoring.

**Disposition.** The conclusion — that the block resolves in both directions — is unaffected,
because it rests on the adjudication, not on this test. The *inference* was invalid and has
been rewritten. The inversion test is now reported as uninformative about the zone block, with
the reason given, rather than as evidence against the simple account.

---

## Round 6 — Could a reader reproduce this without the private repository?

**Objection.** The repository is private, so the paper's reproducibility rests entirely on
Section 2.5.

**Result.** Section 2.5 is genuinely sufficient: it names the collection, the cross-tabulation,
the facet operator, and the solidus-encoding trap that silently returns zero rows. A reader with
API access can rebuild every count. This is also why the paper is Original Research rather than
Technology and Code, which is reasoned in the header.

**Disposition.** No change.

---

## Round 7 — Novelty

**Objection.** Is the method–unit contradiction really unreported?

**Result.** Checked before scoping; no source found addressing it, closest prior statements
being general metadata-variability caveats. Two BV-BRC documentation pages returned HTTP 403 and
could not be read, which is disclosed in Limitations as load-bearing: the claim is an absence of
evidence in retrievable documentation, not an absence of any such statement.

**Disposition.** No change. The hedging is already correctly calibrated.

---

## Round 8 — BLOCKER: a limitation contradicts the paper's own central result

**Found by reading Limitations against Section 3.4.** The limitation on the conservative
correction says the gate "also discards **the small number** in that block whose value *is* a
genuine concentration". The paper's own result is that this number is **6,502 records, 22.8% of
the adjudicated block** — one of its two headline findings. The sentence survives from a draft
written before the adjudication was run and understates the paper's own contribution.

Also stale: the header comment claims every numeric claim was machine-traced, "137 of 137 at the
last run". The current count is 155 of 155.

**Disposition.** Both fixed.

---

## Round 9 — Completeness of the limitations

**Objection.** Three things a reviewer would expect and did not find: that the four cutoffs are
judgement calls with an untested sensitivity, that the reference set is defined by the suspect
field, and that the phenotype-presence contrast is correlational.

**Disposition.** All three added, the first two now backed by the measurements of Rounds 1
and 3.

---

## Round 10 — Presentation and the strength of the abstract

**Objection.** The abstract states 22.8% as a point estimate when Round 1 shows it is the upper
end of a range. The abstract also inherits the invalid inversion-test inference from Section 3.4.

**Disposition.** Both corrected. The abstract now carries the sensitivity range and the
phenotype signature, which is the strongest single number in the paper: **0 of 21,577**.

---

## Disposition table

| Round | Angle | Outcome |
| --- | --- | --- |
| 1 | Cutoff sensitivity | Partly upheld — zone invariant, MIC share 14.8–22.8%; disclosed |
| 2 | The 6 mm floor | Not upheld — 30 zeros, all reference side; methods now state it |
| 3 | Reference contamination | Not upheld — 0 of 41; added as new evidence |
| 4 | Provenance, generalisation | Not upheld — already handled |
| 5 | Inversion-test inference | **Upheld, blocker** — 0% zone records; rewritten |
| 6 | Reproducibility | Not upheld |
| 7 | Novelty | Not upheld — hedging already correct |
| 8 | Internal consistency | **Upheld, blocker** — "small number" was 6,502; fixed |
| 9 | Limitations completeness | Upheld — three added |
| 10 | Abstract precision | Upheld — range and signature added |
