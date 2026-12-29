#!/usr/bin/env python3
"""Paired effects of the three non-splitting construction choices, and the census.

Companion to scripts/paired_regime_analysis.py, which covers the splitting
protocol. This covers the other three axes -- labelling convention, cohort
admission rule, and Intermediate handling -- on the same principle: a
construction choice changes which isolates a cohort holds, so only within-cohort
comparisons are meaningful and only cohorts where every arm is defined are used.

It exists because those numbers were previously computed ad hoc at a shell
prompt and quoted into the manuscript without being written anywhere. A number
that no file holds cannot be checked, by a reviewer or by us, and
scripts/verify_manuscript_numbers.py flagged exactly that. Everything the
manuscripts assert about these three axes now comes from the file this writes.

Also records the subset census -- records, unique genomes -- and the three-way
cell accounting, for the same reason.

Writes results/paired_construction_effects.json.

Usage: python3 -I scripts/paired_construction_effects.py
"""
from __future__ import annotations

import collections
import csv
import glob
import json
import os
import statistics as st

from scipy.stats import wilcoxon

AST = "data/interim/ast_records.csv"
LOGS = "results/experiment_logs/*.json"
OUT = "results/paired_construction_effects.json"
METRICS = ["balanced_accuracy", "very_major_error", "major_error"]
MODELS = ["majority", "catalogue", "logreg_elasticnet", "random_forest", "lightgbm"]

AXES = [
    ("label_convention", "results/tables/e2_label_effect.csv", "label_convention"),
    ("admission",        "results/tables/e3_cohort_effect.csv", "admission"),
    ("intermediate",     "results/tables/e4_intermediate.csv",  "intermediate"),
]


def _wilcoxon(a, b):
    diffs = [x - y for x, y in zip(a, b)]
    if len(diffs) < 6 or all(d == 0 for d in diffs):
        return None
    try:
        s, p = wilcoxon(a, b)
    except ValueError:
        return None
    return {"statistic": float(s), "p_value": float(p), "n_pairs": len(diffs)}


def axis_effect(table: str, axis_col: str) -> dict:
    if not os.path.exists(table):
        return {"error": f"missing {table}"}
    with open(table, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows or axis_col not in rows[0]:
        return {"error": f"{table} has no column {axis_col}"}
    levels = sorted({r[axis_col] for r in rows})
    # Cohort identity deliberately includes the split regime: an effect is
    # measured with everything else held fixed, not averaged over it.
    by: dict[tuple, dict[str, dict]] = collections.defaultdict(dict)
    for r in rows:
        key = (r["species"], r["drug"], r["split_regime"], r["model"])
        by[key][r[axis_col]] = r

    out = {"levels": levels, "n_table_rows": len(rows), "by_metric": {}}
    for metric in METRICS:
        per_model = {}
        for model in MODELS:
            keys = sorted(k for k in by
                          if k[3] == model and all(l in by[k] for l in levels)
                          and all(by[k][l].get(metric, "") != "" for l in levels))
            if not keys:
                continue
            vec = {l: [float(by[k][l][metric]) for k in keys] for l in levels}
            # n_classes must match across levels or the metric is not comparable
            ks = {l: sorted({by[k][l].get("n_classes") for k in keys}) for l in levels}
            entry = {
                "n_cohorts": len(keys),
                "mean": {l: round(st.mean(vec[l]), 6) for l in levels},
                "n_classes_per_level": {l: ks[l] for l in levels},
                "comparable_across_levels": len({tuple(v) for v in ks.values()}) == 1,
                "range_across_levels": round(
                    max(st.mean(vec[l]) for l in levels)
                    - min(st.mean(vec[l]) for l in levels), 6),
            }
            ref = levels[0]
            for l in levels[1:]:
                entry[f"{ref}_vs_{l}"] = {
                    "mean_difference": round(st.mean(vec[ref]) - st.mean(vec[l]), 6),
                    "wilcoxon": _wilcoxon(vec[ref], vec[l]),
                }
            per_model[model] = entry
        out["by_metric"][metric] = per_model
    return out


def census() -> dict:
    c = {}
    if os.path.exists(AST):
        genomes, n = set(), 0
        with open(AST, encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                n += 1
                genomes.add(r["genome_id"])
        c["retrieved_subset"] = {"n_records": n, "n_unique_genomes": len(genomes)}
    total = unrunnable = no_metrics = usable = 0
    for f in glob.glob(LOGS):
        try:
            with open(f, encoding="utf-8") as fh:
                d = json.load(fh)
        except (json.JSONDecodeError, OSError):
            continue
        total += 1
        if d.get("unrunnable"):
            unrunnable += 1
        elif not d.get("pooled"):
            no_metrics += 1
        else:
            usable += 1
    c["cells"] = {
        "total_records": total,
        "unrunnable_no_valid_folds": unrunnable,
        "ran_but_no_metrics_empty_vocabulary": no_metrics,
        "usable": usable,
        "_note": ("`usable` is the denominator for any claim about how many "
                  "cells support a finding."),
    }
    return c


def main() -> int:
    out = {
        "_description": (
            "Within-cohort paired effects of labelling convention, cohort "
            "admission and Intermediate handling, plus the subset and cell "
            "census. Every manuscript number on these axes comes from here."),
        "census": census(),
        "axes": {name: axis_effect(table, col) for name, table, col in AXES},
    }
    os.makedirs("results", exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    print(f"wrote {OUT}\n")
    cc = out["census"]
    print(f"records {cc['retrieved_subset']['n_records']:,}  "
          f"genomes {cc['retrieved_subset']['n_unique_genomes']:,}")
    k = cc["cells"]
    print(f"cells {k['total_records']:,} = {k['usable']:,} usable + "
          f"{k['unrunnable_no_valid_folds']:,} unrunnable + "
          f"{k['ran_but_no_metrics_empty_vocabulary']:,} no-metrics\n")
    for name in out["axes"]:
        a = out["axes"][name]
        if "error" in a:
            print(f"{name}: {a['error']}")
            continue
        for metric in ("balanced_accuracy", "very_major_error"):
            pm = a["by_metric"].get(metric) or {}
            if not pm:
                continue
            print(f"-- {name} / {metric} --")
            print(f"{'model':<20}{'n':>5}" + "".join(f"{l[:12]:>14}" for l in a["levels"]))
            for m in MODELS:
                e = pm.get(m)
                if not e:
                    continue
                flag = "" if e["comparable_across_levels"] else "  <- k DIFFERS"
                print(f"{m:<20}{e['n_cohorts']:>5}"
                      + "".join(f"{e['mean'][l]:>14.4f}" for l in a["levels"]) + flag)
            print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
