#!/usr/bin/env python3
"""
ResistNet -- aggregate experiment cells into the decomposition tables.

Reads every cell under results/experiment_logs/ and produces:

  results/tables/e2_label_effect.csv       per pair x convention x regime
  results/tables/e3_cohort_effect.csv      per pair x admission x regime
  results/tables/e4_intermediate.csv       per pair x intermediate rule x regime
  results/tables/decomposition_summary.csv the headline comparison
  results/tables/statistical_tests.json    paired tests across pairs

STATISTICS
  The pre-registered test for "convention A versus convention B on the same
  genomes" is a paired Wilcoxon signed-rank across species-antibiotic pairs,
  with the pair as the unit of analysis, and Benjamini-Hochberg correction
  across the family of comparisons. Both are applied here. Seeds are averaged
  within a cell before pairing, so seed variance does not inflate the n.

  Where fewer than six pairs are available the Wilcoxon test is reported with
  its n and a note that it is underpowered, rather than being presented as if
  it carried the same weight.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import sys
from collections import defaultdict
from statistics import mean, stdev

LOGS = "results/experiment_logs/*.json"
OUT = "results/tables"

METRICS = ["balanced_accuracy", "macro_f1", "very_major_error", "major_error"]


def load_cells() -> list[dict]:
    """Load every completed cell, EXCLUDING cells that could not be run.

    A cell carrying `unrunnable` has no folds and therefore no metrics: its
    split regime is undefined for that cohort (see REVIEW/protocol_deviations.md
    D-011). Such a record must never reach aggregation. Its empty `pooled` would
    contribute no value to a mean -- but it would still be counted in any group
    size, silently inflating the number of seeds or cells a figure claims to
    rest on. They are dropped here, once, and the count is reported so that the
    exclusion is visible rather than implicit.
    """
    out, unrunnable = [], 0
    for f in glob.glob(LOGS):
        try:
            with open(f) as fh:
                d = json.load(fh)
        except (json.JSONDecodeError, OSError):
            continue
        if d.get("unrunnable"):
            unrunnable += 1
            continue
        out.append(d)
    print(f"loaded {len(out):,} runnable cells; "
          f"excluded {unrunnable:,} unrunnable (no valid folds)")
    return out


def _agg(values: list[float]) -> tuple[float | None, float | None]:
    vals = [v for v in values if v is not None]
    if not vals:
        return None, None
    return mean(vals), (stdev(vals) if len(vals) > 1 else 0.0)


def build_table(cells: list[dict], axis: str, fixed: dict) -> list[dict]:
    """Collapse cells over seeds, grouped by (pair, axis value, regime, model)."""
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for d in cells:
        c = d["cell"]
        if any(c.get(k) != v for k, v in fixed.items()):
            continue
        key = (c["species"], c["drug"], c[axis], c["split_regime"], c["model"])
        groups[key].append(d)

    rows = []
    for (sp, drug, axval, regime, model), ds in sorted(groups.items()):
        row = {"species": sp, "drug": drug, axis: axval,
               "split_regime": regime, "model": model,
               "n_seeds": len(ds),
               "n_genomes": ds[0].get("n_genomes"),
               "n_folds": ds[0].get("n_folds_run"),
               # Number of label classes actually present. Balanced accuracy
               # averages recall over the classes present, so its chance level
               # is 1/n_classes: a k=2 cohort and a k=3 cohort are NOT on the
               # same scale and must never be compared on bACC alone.
               "n_classes": len(ds[0].get("label_distribution") or {}),
               "label_distribution": json.dumps(
                   ds[0].get("label_distribution") or {}, sort_keys=True)}
        for m in METRICS:
            mu, sd = _agg([d["pooled"].get(m) for d in ds])
            row[m] = round(mu, 4) if mu is not None else ""
            row[f"{m}_sd"] = round(sd, 4) if sd is not None else ""
            cis = [d.get("bootstrap_ci", {}).get(m) or {} for d in ds]
            los = [c.get("lo") for c in cis if c.get("lo") is not None]
            his = [c.get("hi") for c in cis if c.get("hi") is not None]
            row[f"{m}_ci_lo"] = round(mean(los), 4) if los else ""
            row[f"{m}_ci_hi"] = round(mean(his), 4) if his else ""
        rows.append(row)
    return rows


def wilcoxon(a: list[float], b: list[float]) -> dict:
    """Paired Wilcoxon signed-rank. Falls back cleanly when scipy is absent."""
    pairs = [(x, y) for x, y in zip(a, b)
             if x is not None and y is not None]
    n = len(pairs)
    if n < 2:
        return {"n_pairs": n, "statistic": None, "p_value": None,
                "note": "too few pairs for a test"}
    try:
        from scipy.stats import wilcoxon as wx
        diffs = [x - y for x, y in pairs]
        if all(d == 0 for d in diffs):
            return {"n_pairs": n, "statistic": 0.0, "p_value": 1.0,
                    "note": "all differences are zero"}
        stat, p = wx([x for x, _ in pairs], [y for _, y in pairs])
        out = {"n_pairs": n, "statistic": float(stat), "p_value": float(p),
               "median_difference": float(sorted(diffs)[n // 2])}
        if n < 6:
            out["note"] = (f"UNDERPOWERED: only {n} pairs. Wilcoxon cannot reach "
                           f"p<0.05 below n=6, so a non-significant result here "
                           f"is uninformative rather than evidence of no effect.")
        return out
    except ImportError:
        return {"n_pairs": n, "statistic": None, "p_value": None,
                "note": "scipy unavailable"}


def benjamini_hochberg(pvals: list[float | None]) -> list[float | None]:
    idx = [i for i, p in enumerate(pvals) if p is not None]
    if not idx:
        return pvals
    ordered = sorted(idx, key=lambda i: pvals[i])
    m = len(ordered)
    out: list[float | None] = list(pvals)
    prev = 1.0
    for rank, i in enumerate(reversed(ordered), start=1):
        k = m - rank + 1
        q = min(prev, pvals[i] * m / k)
        out[i] = q
        prev = q
    return out


def compare_conventions(rows: list[dict], axis: str, baseline: str) -> dict:
    """Paired comparison of every axis value against the baseline value."""
    by_pair: dict[tuple, dict[str, dict]] = defaultdict(dict)
    for r in rows:
        if r["model"] == "majority":
            continue                     # baseline model, not a comparator
        key = (r["species"], r["drug"], r["split_regime"], r["model"])
        by_pair[key][r[axis]] = r

    results: dict = {}
    pvals: list[float | None] = []
    labels: list[tuple] = []
    values = sorted({r[axis] for r in rows})
    for other in values:
        if other == baseline:
            continue
        for metric in METRICS:
            a, b = [], []
            for _key, d in by_pair.items():
                if baseline in d and other in d:
                    va, vb = d[baseline].get(metric), d[other].get(metric)
                    if va not in ("", None) and vb not in ("", None):
                        a.append(float(va))
                        b.append(float(vb))
            res = wilcoxon(a, b)
            res["baseline"] = baseline
            res["comparator"] = other
            res["metric"] = metric
            res["mean_baseline"] = round(mean(a), 4) if a else None
            res["mean_comparator"] = round(mean(b), 4) if b else None
            if a and b:
                res["mean_difference"] = round(mean(b) - mean(a), 4)
            results[f"{other}_vs_{baseline}__{metric}"] = res
            pvals.append(res.get("p_value"))
            labels.append((other, metric))
    qs = benjamini_hochberg(pvals)
    for (other, metric), q in zip(labels, qs):
        results[f"{other}_vs_{baseline}__{metric}"]["q_value_bh"] = (
            round(q, 6) if q is not None else None)
    return results


def write_csv(path: str, rows: list[dict]) -> None:
    if not rows:
        return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def archive_cells(cells: list[dict], path: str) -> None:
    """Write every cell to one consolidated, version-controllable JSONL.

    The per-cell files are gitignored: a run writes them continuously, so they
    cannot be committed while one is in progress. This archive is the durable
    record every manuscript number traces back to, so it is written in a stable
    order (by cell id) to keep its diff meaningful between runs.
    """
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        for d in sorted(cells, key=lambda d: d.get("cell_id") or ""):
            fh.write(json.dumps(d, sort_keys=True) + "\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()

    cells = load_cells()
    if not cells:
        print("no cells found")
        return 1
    os.makedirs(OUT, exist_ok=True)
    print(f"{len(cells)} cells loaded")

    e2 = build_table(cells, "label_convention",
                     {"admission": "has_mic", "intermediate": "three_class",
                      "fixed_genome_set": True})
    e3 = build_table(cells, "admission",
                     {"label_convention": "uniform_clsi",
                      "intermediate": "exclude", "fixed_genome_set": False})
    e4 = build_table(cells, "intermediate",
                     {"label_convention": "uniform_clsi",
                      "admission": "has_mic", "fixed_genome_set": True})

    archive_cells(cells, "results/all_cells.jsonl")
    write_csv(os.path.join(OUT, "e2_label_effect.csv"), e2)
    write_csv(os.path.join(OUT, "e3_cohort_effect.csv"), e3)
    write_csv(os.path.join(OUT, "e4_intermediate.csv"), e4)

    tests = {
        "e2_label_convention": compare_conventions(e2, "label_convention",
                                                   "deposited") if e2 else {},
        "e3_admission_rule": compare_conventions(e3, "admission",
                                                 "has_mic") if e3 else {},
        "e4_intermediate_rule": compare_conventions(e4, "intermediate",
                                                    "exclude") if e4 else {},
        "definitions": {
            "test": ("Paired Wilcoxon signed-rank, unit of analysis = "
                     "(species-antibiotic pair, split regime, model). Seeds are "
                     "averaged within a cell before pairing so seed variance "
                     "does not inflate n."),
            "correction": "Benjamini-Hochberg across each family of comparisons.",
            "e2_validity": ("E2 runs on the fixed genome set, so the compared "
                            "conventions see identical genomes and any "
                            "difference is a labelling effect, not a cohort "
                            "effect."),
        },
    }
    with open(os.path.join(OUT, "statistical_tests.json"), "w") as fh:
        json.dump(tests, fh, indent=1)

    counts = {"e2_rows": len(e2), "e3_rows": len(e3), "e4_rows": len(e4)}
    print(json.dumps(counts, indent=1))

    if not a.quiet and e2:
        # COMPLETE CASES ONLY. Averaging a metric over whatever cells happen to
        # exist compares different drug-bug pairs with each other: on a partial
        # run this produced an apparent 0.33 bACC gap between 'deposited' and
        # 'uniform_eucast' that was entirely an artefact of 'deposited' coming
        # from one drug and 'uniform_eucast' from another. The pre-registered
        # test is PAIRED for this reason, and so is this summary.
        # LABEL SPACES MUST MATCH BEFORE bACC IS COMPARED.
        # Balanced accuracy averages recall over the classes PRESENT, so its
        # chance level is 1/k. For several pairs EUCAST's S and R breakpoints
        # are adjacent and no Intermediate range exists, giving k=2 where CLSI
        # gives k=3. Comparing those directly made uniform_eucast look 0.13-0.22
        # bACC better than every other convention under all four split regimes,
        # which is purely 1/2 against 1/3 and not a label effect at all.
        # VME and ME are defined on S and R only, so they stay comparable.
        convs = sorted({r["label_convention"] for r in e2})
        by_key: dict[tuple, dict[str, float]] = defaultdict(dict)
        nclass: dict[tuple, dict[str, int]] = defaultdict(dict)
        e2_metric: dict[tuple, dict] = {}
        for r in e2:
            if r["model"] == "majority" or r["balanced_accuracy"] == "":
                continue
            k = (r["species"], r["drug"], r["split_regime"], r["model"])
            by_key[k][r["label_convention"]] = float(r["balanced_accuracy"])
            if r.get("n_classes"):
                nclass[k][r["label_convention"]] = int(r["n_classes"])
            e2_metric[(*k, r["label_convention"])] = {
                m: (float(r[m]) if r.get(m) not in (None, "") else None)
                for m in ("very_major_error", "major_error")}
        complete = {k: v for k, v in by_key.items()
                    if all(c in v for c in convs)}
        print(f"\nE2 label effect, COMPLETE CASES only "
              f"({len(complete)} of {len(by_key)} cells have all "
              f"{len(convs)} conventions):")
        if not complete:
            print("  no cell yet has every convention; nothing comparable to "
                  "report. This is not a null result -- the run is incomplete.")
        else:
            per_regime: dict[tuple, list[float]] = defaultdict(list)
            for (sp, drug, regime, model), v in complete.items():
                for c, val in v.items():
                    per_regime[(regime, c)].append(val)
            for (regime, c), vals in sorted(per_regime.items()):
                print(f"  {regime:10s} {c:22s} bACC={mean(vals):.4f}  "
                      f"(n={len(vals)} paired cells)")
            # Refuse to let the above stand as a cross-convention claim unless
            # every convention in a cell shares a label space.
            bad = [k for k, v in nclass.items() if len(set(v.values())) > 1]
            if bad:
                print(f"\n  WARNING: {len(bad)} of {len(complete)} complete "
                      f"cells compare DIFFERENT label spaces "
                      f"(k differs between conventions).")
                ex = nclass[bad[0]]
                print("  e.g. " + ", ".join(f"{c}:k={k}"
                                            for c, k in sorted(ex.items())))
                print("  bACC above is NOT comparable across conventions for "
                      "those cells; its chance level is 1/k.")
                print("  Use VME/ME, which are defined on S and R only:")
                for metric, label in (("very_major_error", "VME"),
                                      ("major_error", "ME ")):
                    for regime in sorted({k[2] for k in complete}):
                        vals2: dict[str, list[float]] = defaultdict(list)
                        for k, v in complete.items():
                            if k[2] != regime:
                                continue
                            for c in convs:
                                m = e2_metric.get((*k, c), {}).get(metric)
                                if m is not None:
                                    vals2[c].append(m)
                        if len(vals2) != len(convs):
                            continue
                        line = "  ".join(
                            f"{c.split('_')[-1][:7]}={mean(v):.3f}"
                            for c, v in sorted(vals2.items()))
                        print(f"    {label} {regime:9s} {line}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
