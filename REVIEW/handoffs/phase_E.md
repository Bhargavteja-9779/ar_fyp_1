# Phase E handoff — Implementation

**Model:** Sonnet 5.6, high reasoning. **Status:** complete. 70 tests passing.

## Hardware, and the one permitted blocking question

The protocol permits exactly one blocking question, asked once before code is written: what
hardware is available. It was asked and answered — **run in the cloud**. The container is
**4 CPUs, 15 GB RAM, no GPU, ~61 GB disk**, Python 3.13.18.

A subsequent offer of a Colab T4 GPU was **declined on the merits**, not for convenience, and
the reasoning is recorded in `REVIEW/compute_strategy.md`. The grid is CPU-bound on
tree-ensemble and linear models over sparse gene-presence matrices; none of it is GPU-shaped.
The only genuinely GPU-bound extension — genomic language-model embeddings — was closed by
Phase B as an occupied direction and could only ever be a robustness arm, never the
contribution.

## Layout

`src/` is a library, `scripts/` are thin drivers, so every stage is independently invocable and
its intermediate artefact inspectable. Stages 1–2 reach the network; stages 3–5 do not, so the
analytical half is reproducible offline from a fixed snapshot and a re-run cannot silently pick
up a changed archive.

| Module | Responsibility |
| --- | --- |
| `src/preprocessing/labels.py` | MIC parsing, censoring intervals, per-standard operators, method denylist |
| `src/data/cohort.py` | admission gates, breakpoint resolution, label derivation, fixed-genome set |
| `src/splits/regimes.py` | random, grouped (lineage, study), temporal forward-chaining, LOGO |
| `src/training/runner.py` | cell addressing, execution, atomic writes, determinism register |
| `src/evaluation/metrics.py` | error decomposition, balanced accuracy, bootstrap intervals |

## Library-level decisions that are not obvious from the code

- **`parse_mic` takes the testing method and checks it before the unit.** The unit field is the
  untrustworthy one in this archive. The check is enforced in both the parser and the cohort
  admission path, because the parser is reachable directly by library users.
- **Censored values become intervals, not points.** A category is assigned only when the
  interval lies wholly on one side of a boundary; otherwise the record is excluded with a
  reason. Resolving a censored value to its endpoint would manufacture labels asymmetrically,
  since censoring is not symmetric across the dilution range.
- **The resistant-side operator is a per-standard lookup**, not a written comparison, so the
  CLSI `>=` / EUCAST `>` distinction cannot be lost to a later edit.
- **Breakpoints resolve along a taxonomic chain**, most specific rank first, with the depth
  tracked so an order-rank row can never displace a species-rank one by file order.
- **`DETERMINISTIC_MODELS`** causes the majority baseline to run once rather than five times,
  which removes misleading zero-variance intervals rather than merely saving time.
- **`RESULTS_DIR` honours `RESISTNET_RESULTS_DIR`**, so the determinism claim can be tested by
  re-running completed cells into a scratch directory and comparing.

## Environment facts worth carrying forward

- scikit-learn 1.10 **replaced `LogisticRegression`'s `penalty` with `alpha`/`l1_ratio`**, and
  removed `n_jobs`. Code written against older examples will not run.
- BV-BRC RQL treats `/` as a path separator; unencoded `mg/L` matches nothing *silently*.
- `eucast.org` returns HTTP 403 to every request; CLSI M100 is paywalled; FTP is blocked.
  Breakpoints therefore come from a third-party encoding, and that dependency is disclosed in
  both manuscripts.

## Testing posture

Tests assert **pinned expected values**, not self-consistency. An earlier revision contained an
assertion of the form `... or True`, which cannot fail and is worse than no test because it
reports success; it was replaced with pinned hashes. A regression test asserts that a record
declaring `mg/L` under a disc-diffusion method is refused with the method-specific reason, and
that Etest and broth/agar dilution are accepted.

## Open at hand-off to Phase F

- Throughput was **not** measured at this point; the figure carried forward from Phase D was
  later found to be wrong by ~8× (see `phase_D.md`).
- Four of the eight pre-registered baselines remain not attempted; see
  `REVIEW/baselines_status.md`. The catalogue baseline (number 2, the clinical incumbent) has
  **no** pre-registered escape clause and is the most serious of the four.
