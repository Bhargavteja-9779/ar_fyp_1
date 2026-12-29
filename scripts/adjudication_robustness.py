#!/usr/bin/env python3
"""Four checks the adjudication of Section 3.4 needs and did not have.

1. THE SYMMETRIC ERROR. The paper's thesis is that neither metadata field can
   be trusted, yet the adjudication uses `laboratory_typing_method` to define
   its own reference set of "genuine MICs". If that field is wrong in the other
   direction too -- zone diameters wearing an MIC method label -- the reference
   is contaminated and every comparison against it is suspect. The paper tested
   one direction only. This applies its own zone-diameter criterion to the
   REFERENCE set and reports how many reference pairs meet it.

2. WHAT THE INVERSION TEST ACTUALLY MEASURED. Section 3.4 reports that reading
   disputed records as MICs inverts fewer labels than the control (3.62% vs
   7.79%) and treats that as evidence against the simple all-zones account.
   That inference only holds if zone-diameter records are in the test. This
   counts the test's records by the verdict their pair received.

3. WHY, AND A SIGNATURE IT EXPOSES. Records are counted by whether they carry
   a depositor phenotype at all, split by verdict. The contrast is large enough
   to be evidence in its own right: it comes from a third field, independent of
   the value distribution the adjudication is built on.

4. THRESHOLD SENSITIVITY. The verdicts use cutoffs (under 5% below 6 and at
   least 90% whole for a zone; at least 70% below 6 and under 70% whole for an
   MIC). Those numbers are judgement calls. This re-runs the classification
   over a grid of them and reports how many pairs change verdict.
"""
from __future__ import annotations

import collections
import csv
import json
import os
import statistics
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from data.cohort import load_breakpoints          # noqa: E402
from preprocessing.labels import is_mic_method    # noqa: E402

AST = os.path.join(ROOT, "data/interim/ast_records.csv")
ADJ = os.path.join(ROOT, "results/method_field_adjudication.json")
OUT = os.path.join(ROOT, "results/adjudication_robustness.json")

ZONE_FLOOR = 6.0
MIN_PAIR = 100
PHENO = {"susceptible": "S", "resistant": "R", "intermediate": "I"}

#: The published cutoffs, and the grid they are varied over.
SUB6_ZONE, INT_ZONE = 0.05, 0.90
SUB6_MIC, INT_MIC = 0.70, 0.70
GRID_SUB6_ZONE = [0.01, 0.02, 0.05, 0.10, 0.15]
GRID_INT_ZONE = [0.80, 0.85, 0.90, 0.95, 0.99]
GRID_SUB6_MIC = [0.50, 0.60, 0.70, 0.80]
GRID_INT_MIC = [0.50, 0.60, 0.70, 0.80]


def classify(sub6, intf, sz, iz, sm, im):
    if sub6 < sz and intf >= iz:
        return "zone_diameter"
    if sub6 >= sm and intf < im:
        return "genuine_mic"
    return "ambiguous"


def main() -> int:
    with open(ADJ, encoding="utf-8") as fh:
        adj = json.load(fh)
    verdict = {(p["species"], p["antibiotic"]): p.get("verdict")
               for p in adj["pairs"]}

    bps = load_breakpoints(os.path.join(ROOT, "data/reference/breakpoints.csv"))
    by_pair = collections.defaultdict(list)
    for (sp, dr, _b, _y, _s), v in bps.items():
        by_pair[(sp, dr)].append(v)
    pair_bp = {k: collections.Counter(v).most_common(1)[0][0]
               for k, v in by_pair.items()}

    buckets = collections.defaultdict(lambda: {"disputed": [], "reference": []})
    pheno = collections.defaultdict(lambda: collections.Counter())
    inversion = collections.Counter()
    zero_values = collections.Counter()
    n_rows = 0

    with open(AST, encoding="utf-8") as fh:
        for rec in csv.DictReader(fh):
            n_rows += 1
            if rec["measurement_unit"] != "mg/L":
                continue
            raw = (rec["measurement_value"] or "").strip()
            try:
                val = float(raw)
            except (ValueError, TypeError):
                continue
            key = (rec["_species_queried"], rec["antibiotic"])
            ref_side = is_mic_method(rec.get("laboratory_typing_method", ""))
            side = "reference" if ref_side else "disputed"
            if val == 0:
                zero_values[side] += 1
                continue
            if val < 0:
                continue
            buckets[key][side].append(val)

            if ref_side:
                continue
            v = verdict.get(key) or "unadjudicated"
            has_ph = PHENO.get(
                (rec["resistant_phenotype"] or "").strip().lower()) is not None
            pheno[v]["n"] += 1
            pheno[v]["with_phenotype" if has_ph else "without_phenotype"] += 1
            if (has_ph and key in pair_bp
                    and (rec["measurement_sign"] or "").strip() in ("", "=")):
                inversion[v] += 1

    # ---- 1. the symmetric error ----
    ref_rows, ref_flagged = [], []
    for (sp, dr), v in sorted(buckets.items()):
        ref = v["reference"]
        if len(ref) < MIN_PAIR:
            continue
        sub6 = sum(1 for x in ref if x < ZONE_FLOOR) / len(ref)
        intf = sum(1 for x in ref if x == int(x)) / len(ref)
        row = {"species": sp, "antibiotic": dr, "n_reference": len(ref),
               "reference_fraction_below_6": round(sub6, 6),
               "reference_integer_fraction": round(intf, 6),
               "reference_median": round(statistics.median(ref), 6)}
        ref_rows.append(row)
        if sub6 < SUB6_ZONE and intf >= INT_ZONE:
            ref_flagged.append(row)

    # ---- 4. threshold sensitivity ----
    base, grid = {}, []
    for p in adj["pairs"]:
        if p.get("verdict") is None or "disputed_fraction_below_6" not in p:
            continue
        if p.get("reason", "").startswith("too few"):
            continue
        base[(p["species"], p["antibiotic"])] = (
            p["disputed_fraction_below_6"], p["disputed_integer_fraction"],
            p["verdict"], p["n_disputed"])
    for sz in GRID_SUB6_ZONE:
        for iz in GRID_INT_ZONE:
            for sm in GRID_SUB6_MIC:
                for im in GRID_INT_MIC:
                    changed = n_changed_rec = 0
                    counts = collections.Counter()
                    moved = []
                    for (sp2, dr2), (s6, itf, was, nrec) in base.items():
                        now = classify(s6, itf, sz, iz, sm, im)
                        counts[now] += nrec
                        if now != was:
                            changed += 1
                            n_changed_rec += nrec
                            moved.append({"species": sp2, "antibiotic": dr2,
                                          "from": was, "to": now,
                                          "n_disputed": nrec})
                    tot_rec = sum(counts.values()) or 1
                    grid.append({
                        "sub6_zone": sz, "int_zone": iz,
                        "sub6_mic": sm, "int_mic": im,
                        "pairs_changing_verdict": changed,
                        "records_in_changed_pairs": n_changed_rec,
                        "records_by_verdict": dict(counts),
                        "share_zone_diameter": round(
                            counts.get("zone_diameter", 0) / tot_rec, 6),
                        "share_genuine_mic": round(
                            counts.get("genuine_mic", 0) / tot_rec, 6),
                        "pairs_that_moved": moved})
    unchanged = [g for g in grid if g["pairs_changing_verdict"] == 0]

    out = {
        "_description": ("Robustness checks on the Section 3.4 adjudication: "
                         "the symmetric metadata error, what the inversion "
                         "test measured, a phenotype-presence signature, and "
                         "sensitivity of the verdicts to their cutoffs."),
        "n_rows_scanned": n_rows,
        "zero_valued_mg_L_records_excluded": dict(zero_values),

        "symmetric_error_audit": {
            "_question": ("The adjudication trusts `laboratory_typing_method` "
                          "to define its reference set while arguing that "
                          "field is unreliable. Are any reference pairs "
                          "actually zone diameters?"),
            "criterion": (f"fraction below {ZONE_FLOOR} < {SUB6_ZONE} and "
                          f"integer fraction >= {INT_ZONE}, the paper's own "
                          "zone-diameter rule"),
            "n_reference_pairs_tested": len(ref_rows),
            "n_meeting_zone_criterion": len(ref_flagged),
            "pairs_meeting_zone_criterion": ref_flagged,
            "reference_pairs": ref_rows,
        },

        "inversion_test_composition": {
            "_question": ("Section 3.4 reads the inversion test as evidence "
                          "against the all-zones account. That only follows "
                          "if zone-diameter records are in the test."),
            "usable_records_by_verdict": dict(inversion),
            "total_usable": sum(inversion.values()),
            "share_from_zone_diameter_pairs": round(
                inversion.get("zone_diameter", 0)
                / sum(inversion.values()), 6) if inversion else None,
            "share_from_genuine_mic_pairs": round(
                inversion.get("genuine_mic", 0)
                / sum(inversion.values()), 6) if inversion else None,
        },

        "phenotype_presence_by_verdict": {
            "_question": ("Why are no zone-diameter records in the inversion "
                          "test? And does the answer carry information?"),
            "by_verdict": {
                k: {"n": v["n"],
                    "with_depositor_phenotype": v["with_phenotype"],
                    "fraction_with_phenotype": round(
                        v["with_phenotype"] / v["n"], 6) if v["n"] else None}
                for k, v in sorted(pheno.items())},
        },

        "threshold_sensitivity": {
            "_question": "Do the verdicts survive moving the cutoffs?",
            "published_cutoffs": {"sub6_zone": SUB6_ZONE, "int_zone": INT_ZONE,
                                  "sub6_mic": SUB6_MIC, "int_mic": INT_MIC},
            "n_pairs_classified": len(base),
            "n_grid_points": len(grid),
            "n_grid_points_with_no_change": len(unchanged),
            "fraction_of_grid_with_no_change": round(
                len(unchanged) / len(grid), 6) if grid else None,
            "max_pairs_changing_at_any_grid_point": max(
                (g["pairs_changing_verdict"] for g in grid), default=0),
            #: What the headline shares become if the cutoffs are moved. The
            #: zone share is what the paper leads with, so its range is the
            #: number that matters.
            "share_zone_diameter_range": [
                round(min(g["share_zone_diameter"] for g in grid), 6),
                round(max(g["share_zone_diameter"] for g in grid), 6)]
            if grid else None,
            "share_genuine_mic_range": [
                round(min(g["share_genuine_mic"] for g in grid), 6),
                round(max(g["share_genuine_mic"] for g in grid), 6)]
            if grid else None,
            "share_zone_diameter_range_percent": [
                round(100 * min(g["share_zone_diameter"] for g in grid), 2),
                round(100 * max(g["share_zone_diameter"] for g in grid), 2)]
            if grid else None,
            "share_genuine_mic_range_percent": [
                round(100 * min(g["share_genuine_mic"] for g in grid), 2),
                round(100 * max(g["share_genuine_mic"] for g in grid), 2)]
            if grid else None,
            "pairs_that_ever_move": sorted({
                f"{m['species']} / {m['antibiotic']}"
                for g in grid for m in g["pairs_that_moved"]}),
            "grid": grid,
        },
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)

    print(f"wrote {OUT}")
    sa = out["symmetric_error_audit"]
    print(f"\n1. symmetric error: {sa['n_meeting_zone_criterion']} of "
          f"{sa['n_reference_pairs_tested']} reference pairs look like zones")
    ic = out["inversion_test_composition"]
    print(f"2. inversion test: {ic['total_usable']} usable records, "
          f"{100 * (ic['share_from_zone_diameter_pairs'] or 0):.1f}% from "
          f"zone-verdict pairs, "
          f"{100 * (ic['share_from_genuine_mic_pairs'] or 0):.1f}% from "
          f"MIC-verdict pairs")
    print("3. phenotype presence by verdict:")
    for k, v in out["phenotype_presence_by_verdict"]["by_verdict"].items():
        print(f"     {k:<16} {v['with_depositor_phenotype']:>7,}/{v['n']:>7,} "
              f"= {100 * (v['fraction_with_phenotype'] or 0):>5.1f}%")
    ts = out["threshold_sensitivity"]
    print(f"4. threshold sensitivity: {ts['n_grid_points_with_no_change']} of "
          f"{ts['n_grid_points']} grid points leave every verdict unchanged; "
          f"worst case {ts['max_pairs_changing_at_any_grid_point']} of "
          f"{ts['n_pairs_classified']} pairs move")
    print(f"     zone share across the whole grid : "
          f"{ts['share_zone_diameter_range']}")
    print(f"     MIC share across the whole grid  : "
          f"{ts['share_genuine_mic_range']}")
    print(f"     pairs that ever move: {ts['pairs_that_ever_move']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
