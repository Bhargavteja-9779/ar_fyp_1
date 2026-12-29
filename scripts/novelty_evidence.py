#!/usr/bin/env python3
"""Two analyses that answer the strongest objection to this paper.

The objection is that leakage-aware splitting is already known to cost accuracy,
so the paper reports nothing new. Two things are computed here in reply, and
neither is rhetorical.

(1) CALIBRATION AGAINST THE PUBLISHED BENCHMARK. Hu et al. 2024 (Briefings in
    Bioinformatics, doi:10.1093/bib/bbae206) report the share of
    species-antibiotic experiments reaching macro-F1 >= 0.8 under random,
    homology-aware and phylogeny-aware folds. The same quantity is computed here
    on an independent cohort. If the pattern reproduces, this project's
    measurement is calibrated against an outside result rather than asserted;
    if it does not, that is reported, because a measurement that disagrees with
    a published one is a finding and not an embarrassment.

    This is a PATTERN comparison, not a replication: different species-antibiotic
    set, different features, different models, different splitting definitions.
    Their homology-aware and phylogeny-aware schemes are not our lineage-aware
    and study-aware schemes. The shares are not expected to match and are not
    claimed to.

(2) DO THE CONSTRUCTION AXES INTERACT? The paper's own framing invites the
    question and nobody appears to have asked it: is the cost of random
    splitting the SAME whatever else you decided? If the leakage gap depends on
    the admission rule or the Intermediate rule, then "control your splits" is
    incomplete advice, and that is a claim no prior study makes.
"""
import collections
import csv
import json
import os
import statistics as st
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "src"))

TABLES = "results/tables"
OUT = "results/novelty_evidence.json"
TRAINED = ["logreg_elasticnet", "random_forest", "lightgbm"]

#: Hu et al. 2024, Table/abstract figures, recorded here as EXTERNAL data with
#: their source. They are never mixed into our own computed values.
HU_2024 = {
    "source": "Hu et al. 2024, doi:10.1093/bib/bbae206",
    "metric": "macro_f1",
    "threshold": 0.8,
    "share_random": 0.81,
    "share_homology_aware": 0.60,
    "share_phylogeny_aware": 0.50,
    "_note": ("Published shares of species-antibiotic experiments reaching "
              "macro-F1 >= 0.8. Quoted from the paper; NOT computed by us."),
}


def load(name):
    path = os.path.join(TABLES, f"{name}.csv")
    if not os.path.exists(path):
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def fnum(row, key):
    v = (row.get(key) or "").strip()
    try:
        return float(v)
    except ValueError:
        return None


def _wilcoxon(a, b):
    try:
        from scipy.stats import wilcoxon
    except ImportError:
        return None
    pairs = [(x, y) for x, y in zip(a, b)
             if x is not None and y is not None and x != y]
    if len(pairs) < 6:
        return None
    s, p = wilcoxon([x for x, _ in pairs], [y for _, y in pairs])
    return {"statistic": float(s), "p_value": float(p), "n_pairs": len(pairs),
            "median_difference": float(st.median([x - y for x, y in pairs]))}


#: The admission level the comparison is computed at. Stated rather than
#: implied: pooling admission levels would count the same cohort five times.
CALIB_ADMISSION = "all_lab"


def calibration():
    """Share of cohorts clearing macro-F1 >= 0.8 under each regime.

    Computed so it can be set beside Hu et al. 2024, who report the same
    quantity. The comparison is NOT expected to be flattering and is not
    presented as validation: our absolute performance is well below theirs,
    for reasons stated in the result, and the honest use of this number is as
    a disclosed limitation plus a check that the DIRECTION of the effect
    agrees with the published one.
    """
    rows = [r for r in load("e3_cohort_effect")
            if r.get("admission") == CALIB_ADMISSION]
    by = collections.defaultdict(dict)
    for r in rows:
        if r["model"] not in TRAINED:
            continue
        by[(r["species"], r["drug"], r["model"])][r["split_regime"]] = r

    regimes = ["random", "lineage", "study", "temporal"]
    complete = [v for v in by.values()
                if all(g in v and fnum(v[g], "macro_f1") is not None
                       for g in regimes)]
    if not complete:
        return {"error": "no cohort has macro_f1 under every regime"}

    cohorts = {k[:2] for k, v in by.items()
               if all(g in v and fnum(v[g], "macro_f1") is not None
                      for g in regimes)}
    out = {"n_cohort_model_cells": len(complete),
           "n_distinct_cohorts": len(cohorts),
           "admission_level": CALIB_ADMISSION,
           "threshold": 0.8,
           "metric": "macro_f1", "share_at_or_above": {}, "mean": {}}
    for g in regimes:
        vals = [fnum(v[g], "macro_f1") for v in complete]
        out["share_at_or_above"][g] = round(
            sum(1 for x in vals if x >= 0.8) / len(vals), 6)
        out["mean"][g] = round(st.mean(vals), 6)

    ours = out["share_at_or_above"]
    out["comparison_with_published"] = {
        "published": HU_2024,
        "ours": {"random": ours["random"], "lineage_aware": ours["lineage"],
                 "study_aware": ours["study"]},
        "direction_reproduces": (ours["random"] > ours["lineage"]
                                 and ours["random"] > ours["study"]),
        "our_absolute_level_is_lower": ours["random"] < HU_2024["share_random"],
        "_caveat": ("Pattern comparison only. Different species-antibiotic "
                    "set, features, models and split definitions; their "
                    "homology-aware and phylogeny-aware schemes are not our "
                    "lineage-aware and study-aware schemes. Absolute shares "
                    "are not expected to match."),
        "_why_ours_is_lower": (
            "Our features are gene presence and absence only, with no SNPs "
            "and no k-mers, so point-mutation resistance cannot be "
            "represented; no hyperparameter search was run for any model; "
            "and our cohort set was chosen for breakpoint coverage rather "
            "than for predictability. The paper's claims concern RELATIVE "
            "effects measured with the model held constant, which do not "
            "require matching published absolute accuracy -- but the gap is "
            "a real limitation and is reported as one."),
    }
    return out


def interaction(table, axis):
    """Does the random-minus-study gap depend on another construction choice?

    Paired strictly: the gap is computed within one (species, drug, model) for
    each level of the axis, so a difference between levels cannot come from a
    different cohort or a different model.
    """
    rows = load(table)
    by = collections.defaultdict(dict)
    for r in rows:
        if r["model"] not in TRAINED:
            continue
        by[(r["species"], r["drug"], r["model"], r[axis])][
            r["split_regime"]] = r

    gaps = collections.defaultdict(dict)
    for (sp, dr, mo, lvl), v in by.items():
        if "random" not in v or "study" not in v:
            continue
        a, b = fnum(v["random"], "balanced_accuracy"), \
            fnum(v["study"], "balanced_accuracy")
        if a is None or b is None:
            continue
        gaps[(sp, dr, mo)][lvl] = a - b

    levels = sorted({lvl for g in gaps.values() for lvl in g})
    if len(levels) < 2:
        return {"error": f"fewer than two levels of {axis}"}

    res = {"axis": axis, "levels": levels, "n_units_total": len(gaps),
           "mean_gap_by_level": {}, "pairwise": {}}
    for lvl in levels:
        vals = [g[lvl] for g in gaps.values() if lvl in g]
        if vals:
            res["mean_gap_by_level"][lvl] = {
                "n": len(vals), "mean": round(st.mean(vals), 6),
                "median": round(st.median(vals), 6)}

    for i, x in enumerate(levels):
        for y in levels[i + 1:]:
            both = [(g[x], g[y]) for g in gaps.values() if x in g and y in g]
            if len(both) < 6:
                continue
            res["pairwise"][f"{x}_vs_{y}"] = {
                "n_paired_units": len(both),
                "mean_gap_difference": round(
                    st.mean([p - q for p, q in both]), 6),
                "wilcoxon": _wilcoxon([p for p, _ in both],
                                      [q for _, q in both]),
            }
    sig = [k for k, v in res["pairwise"].items()
           if v.get("wilcoxon") and v["wilcoxon"]["p_value"] < 0.05]
    res["levels_whose_gap_differs"] = sig
    res["interaction_detected"] = bool(sig)

    #: An interaction can be real and still be negligible beside the main
    #: effect, so report a magnitude and not only a p-value.
    #:
    #: The magnitude must come from the PAIRED differences, not from the
    #: spread of the marginal means. Each level covers a different set of
    #: cohorts -- the labelling conventions especially, where coverage runs
    #: from 6 cohorts to 42 -- so the marginal spread mixes an interaction
    #: with a change of population. That is the very error this paper is
    #: about, and committing it here would be indefensible. The marginal
    #: spread is still recorded, labelled as confounded, so the difference
    #: between the two is visible.
    means = [v["mean"] for v in res["mean_gap_by_level"].values()]
    paired = [abs(v["mean_gap_difference"]) for v in res["pairwise"].values()]
    base = st.mean(means) if means else None
    res["mean_gap"] = round(base, 6) if base else None
    res["marginal_spread_CONFOUNDED"] = {
        "value": round(max(means) - min(means), 6) if means else None,
        "_warning": ("Marginal means are computed over different cohort sets "
                     "per level. Do NOT read this as an interaction size."),
    }
    if paired:
        res["largest_paired_gap_difference"] = round(max(paired), 6)
        res["paired_difference_as_fraction_of_gap"] = (
            round(max(paired) / base, 6) if base else None)
        res["n_paired_units_range"] = [
            min(v["n_paired_units"] for v in res["pairwise"].values()),
            max(v["n_paired_units"] for v in res["pairwise"].values())]
        #: With this few units a null is uninformative, so say so rather than
        #: letting "no interaction detected" read as "no interaction".
        res["underpowered"] = res["n_paired_units_range"][1] < 20
    return res


def main():
    out = {
        "_description": ("Evidence addressing the objection that "
                         "leakage-aware splitting is already known to cost "
                         "accuracy. Calibration against a published benchmark, "
                         "and a test of whether construction axes interact."),
        "calibration_vs_published_benchmark": calibration(),
        "interaction_with_admission": interaction("e3_cohort_effect",
                                                  "admission"),
        "interaction_with_intermediate": interaction("e4_intermediate",
                                                     "intermediate"),
        "interaction_with_label_convention": interaction("e2_label_effect",
                                                         "label_convention"),
    }
    os.makedirs("results", exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True, default=str)
    print(f"wrote {OUT}\n")

    c = out["calibration_vs_published_benchmark"]
    if "error" not in c:
        print(f"Calibration: share of {c['n_cohort_model_cells']} cohort-model "
              f"cells reaching macro-F1 >= 0.8")
        for g, v in c["share_at_or_above"].items():
            print(f"  {g:<10} {v * 100:5.1f}%   (mean macro-F1 {c['mean'][g]:.3f})")
        p = HU_2024
        print(f"  published (Hu et al. 2024): random {p['share_random'] * 100:.0f}%, "
              f"homology-aware {p['share_homology_aware'] * 100:.0f}%, "
              f"phylogeny-aware {p['share_phylogeny_aware'] * 100:.0f}%")
        print(f"  direction reproduces: "
              f"{c['comparison_with_published']['direction_reproduces']}\n")

    for key in ("interaction_with_admission", "interaction_with_intermediate",
                "interaction_with_label_convention"):
        r = out[key]
        if "error" in r:
            print(f"{key}: {r['error']}")
            continue
        print(f"{r['axis']}: leakage gap by level")
        for lvl, v in r["mean_gap_by_level"].items():
            print(f"  {lvl:<18} n={v['n']:<5} mean gap {v['mean']:+.4f}")
        sp = r.get("largest_paired_gap_difference")
        fr = r.get("paired_difference_as_fraction_of_gap")
        mc = (r.get("marginal_spread_CONFOUNDED") or {}).get("value")
        if sp is not None:
            print(f"  largest PAIRED difference {sp:+.4f} on a mean gap of "
                  f"{r['mean_gap']:+.4f}"
                  + (f"  ({fr * 100:.1f}% of the main effect)"
                     if fr is not None else ""))
            print(f"  (marginal spread would read {mc:+.4f}, but it is "
                  f"confounded by cohort composition)")
        if r["interaction_detected"]:
            print(f"  statistically detected between "
                  f"{', '.join(r['levels_whose_gap_differs'])}")
        elif r.get("underpowered"):
            print(f"  no interaction detected, but n per comparison is "
                  f"{r['n_paired_units_range'][0]}-{r['n_paired_units_range'][1]}: "
                  f"UNDERPOWERED, this is not evidence of absence")
        else:
            print("  no interaction detected at p < 0.05")
        print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
