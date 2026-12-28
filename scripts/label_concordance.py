#!/usr/bin/env python3
"""
ResistNet -- E2 input: concordance between deposited and re-derived labels.

Measures, on the FIXED set of records that carry both a deposited category and
a re-interpretable mg/L MIC, how often the deposited category agrees with the
category obtained by re-interpreting that record's own MIC under a named
standard.

This is the paired comparison the design rests on. Because it runs on records
that carry BOTH, no genome enters or leaves between conventions, so any
disagreement is a labelling effect and cannot be a cohort effect.

Writes:
    results/label_concordance.json
    results/label_concordance_by_pair.csv

Usage:
    python3 scripts/label_concordance.py
"""
from __future__ import annotations

import collections
import csv
import json
import os
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from preprocessing.labels import (  # noqa: E402
    derive_category, map_deposited, normalise_standard, parse_mic,
)

RECORDS = "data/interim/ast_records.csv"
BREAKPOINTS = "data/reference/breakpoints.csv"
OUT = "results"

#: Uniform conventions applied to every record regardless of what it names.
#: Latest available version of each body, systemic context.
UNIFORM = [("CLSI", "2026"), ("EUCAST", "2026")]


def load_breakpoints() -> dict:
    """(species, drug, body, year, site) -> (bp_s, bp_r)."""
    bps: dict = {}
    with open(BREAKPOINTS) as fh:
        for r in csv.DictReader(fh):
            if r["type"] != "human" or r["uti"] == "TRUE":
                continue
            if r["flag_no_S_category"] == "True" or r["flag_non_systemic"] == "True":
                continue
            s, rr = r["breakpoint_S"], r["breakpoint_R"]
            if s in ("", "NA") or rr in ("", "NA"):
                continue
            key = (r["species"], r["drug"], r["standard_body"],
                   r["standard_year"], r["site"])
            bps[key] = (float(s), float(rr))
    return bps


def pick(bps: dict, species: str, drug: str, body: str, year: str,
         site_pref: str = "") -> tuple[float, float] | None:
    """Breakpoint lookup, preferring an exact site then a siteless row."""
    for site in (site_pref, ""):
        hit = bps.get((species, drug, body, year, site))
        if hit:
            return hit
    # Any site for that body/year, only if there is exactly one -- never pick
    # arbitrarily among site-specific breakpoints that disagree.
    cands = {k[4]: v for k, v in bps.items()
             if k[0] == species and k[1] == drug and k[2] == body and k[3] == year}
    if len(cands) == 1:
        return next(iter(cands.values()))
    return None


def main() -> int:
    os.makedirs(OUT, exist_ok=True)
    csv.field_size_limit(10 ** 7)
    bps = load_breakpoints()

    stats: dict = {
        "n_records_total": 0,
        "n_dual_labelled": 0,
        "excluded": collections.Counter(),
        "by_convention": {},
    }
    per_pair: dict = collections.defaultdict(lambda: collections.defaultdict(int))

    with open(RECORDS) as fh:
        records = list(csv.DictReader(fh))
    stats["n_records_total"] = len(records)

    for body, year in UNIFORM:
        conv = f"{body} {year}"
        agree = 0
        total = 0
        conf: collections.Counter = collections.Counter()
        reasons: collections.Counter = collections.Counter()
        for r in records:
            dep, dep_reason = map_deposited(r["resistant_phenotype"])
            if dep is None:
                reasons[dep_reason.split(":")[0]] += 1
                continue
            mic, mreason = parse_mic(r["measurement_value"], r["measurement_sign"],
                                     r["measurement_unit"],
                                     r.get("laboratory_typing_method", ""))
            if mic is None:
                reasons[mreason.split(":")[0]] += 1
                continue
            species, drug = r["_species_queried"], r["antibiotic"]
            _b, site, _n = normalise_standard(r["testing_standard"])
            bp = pick(bps, species, drug, body, year, site or "")
            if bp is None:
                reasons["no_breakpoint_for_convention"] += 1
                continue
            got, greason = derive_category(mic, bp[0], bp[1], body)
            if got is None:
                reasons[greason.split(":")[0]] += 1
                continue
            # Compare only where both are a plain S/I/R category.
            if dep not in ("S", "I", "R"):
                reasons[f"deposited_not_SIR:{dep}"] += 1
                continue
            total += 1
            conf[(dep, got)] += 1
            key = f"{species}|{drug}"
            per_pair[key][f"{conv}|n"] += 1
            if dep == got:
                agree += 1
                per_pair[key][f"{conv}|agree"] += 1
        stats["by_convention"][conv] = {
            "n_comparable": total,
            "n_agree": agree,
            "pct_agree": round(100.0 * agree / total, 2) if total else None,
            "confusion_deposited_x_derived": {f"{a}->{b}": c
                                              for (a, b), c in sorted(conf.items())},
            "excluded_reasons": dict(reasons.most_common()),
        }
        print(f"{conv}: {agree}/{total} agree "
              f"({100.0 * agree / total:.2f}%)" if total else f"{conv}: no comparable records")
        for (a, b), c in sorted(conf.items(), key=lambda kv: -kv[1])[:9]:
            mark = "" if a == b else "   <-- disagreement"
            print(f"    deposited {a} -> derived {b}: {c}{mark}")

    rows = []
    for key, d in sorted(per_pair.items()):
        sp, drug = key.split("|")
        row = {"species": sp, "drug": drug}
        for body, year in UNIFORM:
            conv = f"{body} {year}"
            n, a = d.get(f"{conv}|n", 0), d.get(f"{conv}|agree", 0)
            row[f"{conv} n"] = n
            row[f"{conv} pct_agree"] = round(100.0 * a / n, 2) if n else ""
        rows.append(row)
    cpath = os.path.join(OUT, "label_concordance_by_pair.csv")
    with open(cpath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    stats["generated_utc"] = datetime.now(timezone.utc).isoformat()
    stats["interpretation"] = (
        "Computed on records carrying BOTH a deposited category and a "
        "re-interpretable mg/L MIC, so no genome enters or leaves between "
        "conventions. Disagreement here is therefore a labelling effect, not a "
        "cohort effect. It does NOT by itself show that model performance "
        "changes; that is experiment E2.")
    stats["excluded"] = dict(stats["excluded"])
    with open(os.path.join(OUT, "label_concordance.json"), "w") as fh:
        json.dump(stats, fh, indent=1, default=str)
    print(f"\nwrote {cpath}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
