#!/usr/bin/env python3
"""Coverage and error for a genome-based rule-out of resistance.

THE OPERATING RULE. Report Susceptible from the genome when the estimated
probability of resistance is at or below a threshold t; send every other
isolate for full phenotypic testing. Two error rates matter and they are not
the same number, so both are reported:

  released error rate  P(truly R | reported S)  -- the operational quantity.
      Of the results the laboratory releases early, what share are wrong in
      the direction that harms a patient. This is a false omission rate.

  very major error     P(reported S | truly R)  -- the regulatory quantity.
      Of all resistant isolates, what share were released as susceptible.
      Comparable with the language used for susceptibility testing devices.

THRESHOLD SELECTION IS THE TRAP. Choosing t on the same isolates used to
report coverage inflates coverage, for the same reason that evaluating a model
on its training data does. Every headline number here therefore uses a SPLIT
protocol: t is chosen on a calibration half and coverage and error are measured
on a held-out half, repeated over several random halvings and averaged. The
naive in-sample figure is also computed, labelled, and reported alongside, so
the size of that optimism is visible rather than hidden.
"""
from __future__ import annotations

import glob
import json
import os
import statistics as st
import sys
from collections import defaultdict

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = os.path.join(ROOT, "results", "selective_cache")
OUT = os.path.join(ROOT, "results", "selective_prediction.json")

REGIMES = ["random", "lineage", "study", "temporal"]
MODELS = ["logreg_elasticnet", "random_forest", "lightgbm"]
TARGETS = [0.01, 0.03, 0.05]
N_HALVINGS = 20
RNG_SEED = 20118


def load_cells():
    cells = []
    for f in glob.glob(os.path.join(CACHE, "*.json")):
        try:
            with open(f, encoding="utf-8") as fh:
                cells.append(json.load(fh))
        except (OSError, json.JSONDecodeError):
            continue
    return cells


def _sweep(truth, prob):
    """All thresholds at once.

    Sorting by probability turns the threshold sweep into two cumulative sums,
    so the whole curve costs O(n log n) instead of O(n^2). The earlier
    implementation evaluated every threshold against every isolate and did not
    finish on the larger cohorts.

    Returns, for each distinct threshold: the threshold, the number released,
    the number of released isolates that were truly resistant, and both error
    rates.
    """
    order = np.argsort(prob, kind="mergesort")
    p_sorted = prob[order]
    r_sorted = (truth[order] == "R").astype(np.int64)
    n = len(p_sorted)
    n_r = int(r_sorted.sum())

    # Last index of each run of equal probabilities: releasing at threshold t
    # must release ALL isolates with that probability, never part of a tie.
    last = np.nonzero(np.diff(p_sorted))[0]
    last = np.append(last, n - 1) if n else last

    n_released = last + 1
    missed = np.cumsum(r_sorted)[last]
    with np.errstate(divide="ignore", invalid="ignore"):
        released_err = np.where(n_released > 0, missed / n_released, 0.0)
        vme = (missed / n_r) if n_r else np.zeros_like(missed, dtype=float)
    return {
        "threshold": p_sorted[last],
        "n_released": n_released,
        "n_missed": missed,
        "coverage": n_released / n if n else np.zeros_like(n_released,
                                                           dtype=float),
        "released_error_rate": released_err,
        "very_major_error": vme,
        "n": n, "n_resistant": n_r,
    }


def _coverage_at(truth, prob, t):
    """Coverage and both error rates for a single threshold t."""
    rel = prob <= t
    n = len(truth)
    n_rel = int(rel.sum())
    n_r = int((truth == "R").sum())
    miss = int(((truth == "R") & rel).sum())
    return {
        "threshold": float(t),
        "coverage": n_rel / n if n else 0.0,
        "released_error_rate": (miss / n_rel) if n_rel else 0.0,
        "very_major_error": (miss / n_r) if n_r else 0.0,
        "n_released": n_rel,
        "n_missed_resistant": miss,
    }


#: A release rule is only worth anything if it holds on isolates it has not
#: seen. Selecting the highest-coverage threshold whose POINT estimate of the
#: error clears the target does not hold: measured that way, a 3% target came
#: back at 20% on held-out isolates, because the chosen threshold sits exactly
#: where the calibration sample happened to look clean. Selection therefore
#: uses a one-sided Clopper-Pearson UPPER bound on the error rate, so a
#: threshold backed by few released isolates cannot be chosen on luck.
CP_ALPHA = 0.05
MIN_RELEASED_FOR_SELECTION = 20


def _upper_bound(k, n, alpha=CP_ALPHA):
    """One-sided Clopper-Pearson upper bound for k errors out of n."""
    k = np.asarray(k, dtype=float)
    n = np.asarray(n, dtype=float)
    out = np.ones_like(n, dtype=float)
    try:
        from scipy.stats import beta
    except ImportError:
        # Without scipy, fall back to a conservative Wilson-style bound.
        with np.errstate(divide="ignore", invalid="ignore"):
            phat = np.where(n > 0, k / n, 1.0)
            se = np.sqrt(np.maximum(phat * (1 - phat), 1e-12) / np.maximum(n, 1))
            return np.minimum(1.0, phat + 1.645 * se + 1.0 / np.maximum(n, 1))
    ok = n > 0
    out[ok] = beta.ppf(1 - alpha, k[ok] + 1, np.maximum(n[ok] - k[ok], 1e-9))
    return np.minimum(out, 1.0)


def _best_threshold(truth, prob, target, key="released_error_rate",
                    conservative=True):
    """Highest-coverage threshold whose error clears the target.

    With `conservative`, the test is applied to the upper confidence bound of
    the error rate rather than to its point estimate, and a threshold must
    release a minimum number of isolates to be eligible at all.
    """
    if len(truth) == 0:
        return None
    sw = _sweep(truth, prob)
    if conservative:
        miss = sw["n_missed"] if key == "released_error_rate" else sw["n_missed"]
        denom = (sw["n_released"] if key == "released_error_rate"
                 else np.full_like(sw["n_released"], sw["n_resistant"]))
        bound = _upper_bound(miss, denom)
        ok = np.nonzero((bound <= target)
                        & (sw["n_released"] >= MIN_RELEASED_FOR_SELECTION))[0]
    else:
        ok = np.nonzero(sw[key] <= target)[0]
    if ok.size == 0:
        return None
    # Among admissible thresholds take the one releasing the most isolates.
    j = ok[int(np.argmax(sw["coverage"][ok]))]
    return {
        "threshold": float(sw["threshold"][j]),
        "coverage": float(sw["coverage"][j]),
        "released_error_rate": float(sw["released_error_rate"][j]),
        "very_major_error": float(sw["very_major_error"][j]),
        "n_released": int(sw["n_released"][j]),
        "n_missed_resistant": int(sw["n_missed"][j]),
    }


def honest_operating_point(truth, prob, target, rng):
    """Pick t on one half, measure on the other. Averaged over halvings."""
    n = len(truth)
    if n < 40:
        return None
    covs, errs, vmes, used = [], [], [], []
    for _ in range(N_HALVINGS):
        idx = rng.permutation(n)
        a, b = idx[: n // 2], idx[n // 2:]
        pick = _best_threshold(truth[a], prob[a], target, conservative=True)
        if pick is None:
            covs.append(0.0)
            errs.append(0.0)
            vmes.append(0.0)
            continue
        t = pick["threshold"]
        got = _coverage_at(truth[b], prob[b], t)
        covs.append(got["coverage"])
        errs.append(got["released_error_rate"])
        vmes.append(got["very_major_error"])
        used.append(t)
    return {
        "target_released_error_rate": target,
        "n_halvings": N_HALVINGS,
        "coverage_mean": round(st.mean(covs), 6),
        "coverage_sd": round(st.pstdev(covs), 6) if len(covs) > 1 else 0.0,
        "released_error_rate_mean": round(st.mean(errs), 6),
        "very_major_error_mean": round(st.mean(vmes), 6),
        "median_threshold": round(st.median(used), 6) if used else None,
        "halvings_with_no_valid_threshold": N_HALVINGS - len(used),
    }


def main():
    cells = load_cells()
    if not cells:
        print("no cached cells yet")
        return 1
    print(f"{len(cells)} cached cells")

    rng = np.random.default_rng(RNG_SEED)

    #: Pool across seeds within (pair, regime, model): the seeds differ only
    #: in fold assignment, so pooling gives one out-of-fold prediction set per
    #: cohort rather than five correlated ones.
    grouped = defaultdict(lambda: {"truth": [], "prob": []})
    for c in cells:
        k = (c["species"], c["drug"], c["split_regime"], c["model"])
        grouped[k]["truth"].extend(c["truth"])
        grouped[k]["prob"].extend(c["prob_r"])

    per_cohort = []
    for (sp, dr, rg, mo), v in sorted(grouped.items()):
        truth = np.asarray(v["truth"], dtype=object)
        prob = np.asarray(v["prob"], dtype=float)
        n_r = int((truth == "R").sum())
        row = {"species": sp, "drug": dr, "split_regime": rg, "model": mo,
               "n": int(len(truth)), "n_resistant": n_r,
               "resistant_prevalence": round(n_r / len(truth), 6)
               if len(truth) else None, "operating_points": {}}
        for target in TARGETS:
            row["operating_points"][str(target)] = {
                "held_out": honest_operating_point(truth, prob, target, rng),
                "in_sample_OPTIMISTIC": (
                    lambda r: {k: (round(val, 6) if isinstance(val, float)
                                   else val) for k, val in r.items()}
                    if r else None)(_best_threshold(truth, prob, target,
                                                    conservative=False)),
            }
        per_cohort.append(row)

    #: Headline: mean held-out coverage by regime and model.
    summary = {}
    for target in TARGETS:
        by = defaultdict(list)
        for r in per_cohort:
            op = (r["operating_points"][str(target)] or {}).get("held_out")
            if op:
                by[(r["split_regime"], r["model"])].append(op["coverage_mean"])
        summary[str(target)] = {
            f"{rg}|{mo}": {"n_cohorts": len(v),
                           "mean_coverage": round(st.mean(v), 6)}
            for (rg, mo), v in sorted(by.items())
        }

    #: The claim the paper makes: measuring on a random split overstates how
    #: much of the caseload can safely be released early. Paired by cohort.
    inflation = {}
    for target in TARGETS:
        rows = defaultdict(dict)
        for r in per_cohort:
            op = (r["operating_points"][str(target)] or {}).get("held_out")
            if op:
                rows[(r["species"], r["drug"], r["model"])][
                    r["split_regime"]] = op["coverage_mean"]
        pairs = [(v["random"], v["study"]) for v in rows.values()
                 if "random" in v and "study" in v]
        if not pairs:
            continue
        ent = {
            "n_paired_cohort_models": len(pairs),
            "mean_coverage_random": round(st.mean([a for a, _ in pairs]), 6),
            "mean_coverage_study": round(st.mean([b for _, b in pairs]), 6),
            "mean_overstatement": round(
                st.mean([a - b for a, b in pairs]), 6),
        }
        try:
            from scipy.stats import wilcoxon
            diff = [a - b for a, b in pairs if a != b]
            if len(diff) >= 6:
                s_, p_ = wilcoxon([a for a, b in pairs if a != b],
                                  [b for a, b in pairs if a != b])
                ent["wilcoxon"] = {"statistic": float(s_), "p_value": float(p_),
                                   "n_pairs": len(diff)}
        except ImportError:
            pass
        inflation[str(target)] = ent

    #: Everything the manuscript quotes is computed HERE and written to the
    #: file, including percentage forms and the in-sample optimism. A figure
    #: worked out at a shell prompt and typed into the text does not trace,
    #: which this project has been caught by once already.
    headline = {}
    for target in TARGETS:
        key = str(target)
        ent = dict(inflation.get(key, {}))
        if ent:
            ent["coverage_random_percent"] = round(
                ent["mean_coverage_random"] * 100, 2)
            ent["coverage_study_percent"] = round(
                ent["mean_coverage_study"] * 100, 2)
            ent["overstatement_percentage_points"] = round(
                ent["mean_overstatement"] * 100, 2)
        by_reg = defaultdict(lambda: {"opt": [], "err": [], "vme": [],
                                      "cov": []})
        for r in per_cohort:
            op = r["operating_points"][key]
            h, i = op.get("held_out"), op.get("in_sample_OPTIMISTIC")
            if not h:
                continue
            g = by_reg[r["split_regime"]]
            g["err"].append(h["released_error_rate_mean"])
            g["vme"].append(h["very_major_error_mean"])
            g["cov"].append(h["coverage_mean"])
            if i:
                g["opt"].append(i["coverage"] - h["coverage_mean"])
        ent["by_regime"] = {
            rg: {
                "n": len(v["cov"]),
                "mean_coverage": round(st.mean(v["cov"]), 6),
                "mean_realised_released_error": round(st.mean(v["err"]), 6),
                "mean_very_major_error": round(st.mean(v["vme"]), 6),
                "mean_in_sample_optimism": round(st.mean(v["opt"]), 6)
                if v["opt"] else None,
                "mean_in_sample_optimism_percentage_points": round(
                    st.mean(v["opt"]) * 100, 2) if v["opt"] else None,
            } for rg, v in sorted(by_reg.items())}

        #: How the paired cohort-models divide, which the means hide.
        rows = defaultdict(dict)
        for r in per_cohort:
            h = (r["operating_points"][key] or {}).get("held_out")
            if h:
                rows[(r["species"], r["drug"], r["model"])][
                    r["split_regime"]] = h["coverage_mean"]
        pr = [(v["random"], v["study"]) for v in rows.values()
              if "random" in v and "study" in v]
        ent["paired_split"] = {
            "n": len(pr),
            "neither_releases_anything": sum(1 for a_, b_ in pr
                                             if a_ == 0 and b_ == 0),
            "random_higher": sum(1 for a_, b_ in pr if a_ > b_),
            "study_higher": sum(1 for a_, b_ in pr if a_ < b_),
            "feasible_under_either": sum(1 for a_, b_ in pr
                                         if not (a_ == 0 and b_ == 0)),
        }
        headline[key] = ent

    out = {
        "headline": headline,
        "_description": (
            "Rule-out operating points for a genome-based susceptibility "
            "report. Thresholds are chosen on a calibration half and scored "
            "on a held-out half; the in-sample figure is reported beside each "
            "as the optimism it would carry."),
        "_rule": ("Report Susceptible when P(resistant) <= t; send every "
                  "other isolate for full phenotypic testing."),
        "admission": "all_lab", "convention": "uniform_clsi",
        "intermediate": "exclude",
        "n_cached_cells": len(cells),
        "n_cohort_model_groups": len(per_cohort),
        "targets": TARGETS,
        "summary_mean_coverage": summary,
        "leakage_overstates_deployable_coverage": inflation,
        "per_cohort": per_cohort,
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True, default=str)
    print(f"wrote {OUT}\n")

    for target in TARGETS:
        inf = inflation.get(str(target))
        if not inf:
            continue
        print(f"target released error rate <= {target:.0%}")
        print(f"  random split : {inf['mean_coverage_random']:.1%} of isolates "
              f"releasable early")
        print(f"  study-aware  : {inf['mean_coverage_study']:.1%}")
        print(f"  overstatement: {inf['mean_overstatement']:+.1%} "
              f"over {inf['n_paired_cohort_models']} cohort-model pairs"
              + (f", p={inf['wilcoxon']['p_value']:.2e}"
                 if inf.get("wilcoxon") else ""))
        print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
