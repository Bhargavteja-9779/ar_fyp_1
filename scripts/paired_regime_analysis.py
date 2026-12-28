"""Paired comparison of split regimes, and of each model against the catalogue.

Why paired, and why this script exists separately from aggregate_results.py:

A split regime is not always defined. A grouped (BioProject) split needs enough
distinct groups and a temporal split needs enough dated isolates, and where the
archive's provenance metadata is too sparse the regime has no valid folds and the
cell is recorded `unrunnable` (REVIEW/protocol_deviations.md D-011). The regimes
therefore cover DIFFERENT sets of cohorts: comparing their marginal means would
compare different denominators and confound "leakage-controlled splitting is
harder" with "the cohorts that support leakage-controlled splitting are harder".

Everything here is computed on the subset of cohorts where EVERY regime being
compared is defined, so each comparison is within-cohort.

Two questions are answered:

  Q1. How much does random splitting inflate measured performance?
      Paired across regimes, per model.

  Q2. How much does random splitting inflate the APPARENT ADVANTAGE OF LEARNING
      over the rules catalogue that clinical labs actually use?
      This is the question that matters, and it is not the same as Q1: if every
      method lost the same amount under a harder split, the comparison between
      methods would be unaffected and the inflation would not mislead anyone.

The catalogue is the control. It does not train, so it cannot leak population
structure from train to test, and its score should not move when the split
changes. Whether it does is an empirical check on the whole pipeline, reported
here rather than assumed.

Writes results/paired_regime_analysis.json. Every number quoted in a manuscript
about split regimes must come from that file.
"""
import collections
import csv
import json
import os
import statistics as st

from scipy.stats import wilcoxon

TABLE = "results/tables/e3_cohort_effect.csv"
OUT = "results/paired_regime_analysis.json"
REGIMES = ["random", "lineage", "study", "temporal"]
BASELINE = "catalogue"
MODELS = ["majority", "catalogue", "logreg_elasticnet", "random_forest", "lightgbm"]
TRAINED = ["logreg_elasticnet", "random_forest", "lightgbm"]
METRICS = ["balanced_accuracy", "very_major_error", "major_error"]


def load():
    with open(TABLE, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    by = collections.defaultdict(dict)
    for r in rows:
        by[(r["species"], r["drug"], r["admission"], r["model"])][r["split_regime"]] = r
    return rows, by


def _paired_vectors(by, model, metric, regimes):
    """Return one value per cohort, per regime, keeping only cohorts where the
    metric is defined under EVERY regime asked for. Order is stable across
    regimes so the vectors are genuinely paired."""
    keys = sorted(k for k in by
                  if k[3] == model and all(g in by[k] for g in regimes)
                  and all(by[k][g].get(metric, "") != "" for g in regimes))
    return keys, {g: [float(by[k][g][metric]) for k in keys] for g in regimes}


def _wilcoxon(a, b):
    """Paired Wilcoxon signed-rank. Returns None where it is not defined."""
    diffs = [x - y for x, y in zip(a, b)]
    if len(diffs) < 6 or all(d == 0 for d in diffs):
        return None
    try:
        s, p = wilcoxon(a, b)
    except ValueError:
        return None
    return {"statistic": float(s), "p_value": float(p), "n_pairs": len(diffs),
            "median_difference": float(st.median(diffs))}


def main() -> int:
    if not os.path.exists(TABLE):
        print(f"missing {TABLE}; run scripts/aggregate_results.py first")
        return 1
    rows, by = load()
    out = {
        "source_table": TABLE,
        "n_table_rows": len(rows),
        "regimes": REGIMES,
        "note": ("All comparisons are within-cohort. A cohort enters a comparison "
                 "only when every regime in that comparison is defined for it."),
        "q1_regime_effect": {},
        "q2_advantage_over_catalogue": {},
        "catalogue_invariance": {},
    }

    # ---- Q1: regime effect, per model, paired across all four regimes --------
    for model in MODELS:
        for metric in METRICS:
            keys, vecs = _paired_vectors(by, model, metric, REGIMES)
            if not keys:
                continue
            entry = {"n_cohorts": len(keys),
                     "mean": {g: round(st.mean(vecs[g]), 6) for g in REGIMES}}
            for g in REGIMES:
                if g == "random":
                    continue
                entry[f"random_vs_{g}"] = {
                    "mean_difference": round(st.mean(vecs["random"]) - st.mean(vecs[g]), 6),
                    "wilcoxon": _wilcoxon(vecs["random"], vecs[g]),
                }
            out["q1_regime_effect"].setdefault(model, {})[metric] = entry

    # ---- catalogue invariance: the control ----------------------------------
    for metric in METRICS:
        keys, vecs = _paired_vectors(by, BASELINE, metric, REGIMES)
        if not keys:
            continue
        out["catalogue_invariance"][metric] = {
            "n_cohorts": len(keys),
            "mean": {g: round(st.mean(vecs[g]), 6) for g in REGIMES},
            "max_abs_change_vs_random": round(
                max(abs(st.mean(vecs[g]) - st.mean(vecs["random"])) for g in REGIMES), 6),
            "identical_to_random": [g for g in REGIMES
                                    if vecs[g] == vecs["random"]],
        }

    # ---- Q2: does the split regime change how far learning beats the rules? --
    # Per cohort, margin = trained model - catalogue, under each regime.
    for model in TRAINED:
        for metric in METRICS:
            margins = {}
            for g in REGIMES:
                ks = sorted(k[:3] for k in by
                            if k[3] == model and g in by[k]
                            and by[k][g].get(metric, "") != "")
                cat = {k[:3]: by[k][g] for k in by
                       if k[3] == BASELINE and g in by[k]
                       and by[k][g].get(metric, "") != ""}
                margins[g] = {c: float(by[(*c, model)][g][metric]) - float(cat[c][metric])
                              for c in ks if c in cat}
            common = sorted(set.intersection(*[set(m) for m in margins.values()]))
            if not common:
                continue
            vec = {g: [margins[g][c] for c in common] for g in REGIMES}
            entry = {"n_cohorts": len(common),
                     "mean_margin": {g: round(st.mean(vec[g]), 6) for g in REGIMES}}
            for g in REGIMES:
                if g == "random":
                    continue
                entry[f"random_vs_{g}"] = {
                    "mean_difference": round(st.mean(vec["random"]) - st.mean(vec[g]), 6),
                    "wilcoxon": _wilcoxon(vec["random"], vec[g]),
                }
            out["q2_advantage_over_catalogue"].setdefault(model, {})[metric] = entry

    # ---- test coverage per regime -------------------------------------------
    # Forward-chaining never tests the earliest block, so a temporal split scores
    # only part of the cohort. This is inherent to the design, not a defect, but
    # it means a temporal number rests on a different (later) set of isolates
    # than a random, lineage or study number on the same cohort, and it explains
    # why a deterministic rule is bit-identical under the other three regimes and
    # not under this one. Measured from the written folds, not assumed.
    import glob as _glob
    cover = collections.defaultdict(list)
    for f in _glob.glob("results/experiment_logs/*.json"):
        try:
            with open(f, encoding="utf-8") as fh:
                d = json.load(fh)
        except (json.JSONDecodeError, OSError):
            continue
        if d.get("unrunnable"):
            continue
        c = d.get("cell") or {}
        n = d.get("n_genomes") or 0
        if not n:
            continue
        tested = sum(fd.get("n", 0) for fd in d.get("per_fold", [])
                     if "skipped" not in fd)
        cover[c.get("split_regime")].append(tested / n)
    out["test_coverage"] = {
        g: {"n_cells": len(v),
            "mean_fraction_of_cohort_tested": round(st.mean(v), 6),
            "min": round(min(v), 6), "max": round(max(v), 6)}
        for g, v in sorted(cover.items()) if v
    }

    os.makedirs("results", exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)

    # ---- human-readable summary --------------------------------------------
    print(f"wrote {OUT}\n")
    m = "balanced_accuracy"
    print(f"Q1  balanced accuracy, paired across all four regimes")
    print(f"{'model':<20}{'n':>4}" + "".join(f"{g:>11}" for g in REGIMES)
          + f"{'rand-study':>12}{'p':>10}")
    for model in MODELS:
        e = out["q1_regime_effect"].get(model, {}).get(m)
        if not e:
            continue
        w = e["random_vs_study"]["wilcoxon"]
        p = f"{w['p_value']:.2e}" if w else "n/a"
        print(f"{model:<20}{e['n_cohorts']:>4}"
              + "".join(f"{e['mean'][g]:>11.4f}" for g in REGIMES)
              + f"{e['random_vs_study']['mean_difference']:>+12.4f}{p:>10}")
    print()
    print("Q2  margin of trained model OVER the catalogue, same metric")
    print(f"{'model':<20}{'n':>4}" + "".join(f"{g:>11}" for g in REGIMES)
          + f"{'shrink':>12}{'p':>10}")
    for model in TRAINED:
        e = out["q2_advantage_over_catalogue"].get(model, {}).get(m)
        if not e:
            continue
        w = e["random_vs_study"]["wilcoxon"]
        p = f"{w['p_value']:.2e}" if w else "n/a"
        print(f"{model:<20}{e['n_cohorts']:>4}"
              + "".join(f"{e['mean_margin'][g]:>11.4f}" for g in REGIMES)
              + f"{e['random_vs_study']['mean_difference']:>+12.4f}{p:>10}")
    print()
    c = out["catalogue_invariance"].get(m)
    if c:
        print(f"CONTROL  catalogue, n={c['n_cohorts']}: "
              f"max |change| vs random = {c['max_abs_change_vs_random']:.6f}; "
              f"bit-identical to random under: {c['identical_to_random'] or 'none'}")
    print()
    print("test coverage (fraction of each cohort that is ever in a test fold)")
    for g, v in out["test_coverage"].items():
        print(f"  {g:<10} cells={v['n_cells']:>5}  "
              f"mean={v['mean_fraction_of_cohort_tested']:.3f}  "
              f"min={v['min']:.3f}  max={v['max']:.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
