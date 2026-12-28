#!/usr/bin/env python3
"""Adjudicate, per (species, antibiotic), what a method-unit disagreement means.

BACKGROUND, AND A CORRECTION TO AN EARLIER CONCLUSION.

Protocol deviation D-009 established that this archive contains records naming a
disc-diffusion method while declaring the unit mg/L, and that admitting them to
an MIC analysis assigns an inverted label, because a large zone means
susceptible and a large MIC means resistant. The remedy adopted then was a rule:
trust the METHOD field over the UNIT field, and drop every record whose method
cannot produce an MIC.

That rule is too blunt, and this script is what showed it. The disputed block is
not homogeneous. For some pairs the values are whole millimetres far above any
breakpoint -- zone diameters, and the unit field is the wrong one. For others the
values sit on the gradient-diffusion concentration scale and their distribution
is all but identical to that pair's genuine MICs -- real MICs, and the METHOD
field is the wrong one. Dropping those loses sound data.

So neither field is authoritative. The only reliable adjudicator is the measured
VALUE, compared against the distribution of values for the same species and
antibiotic that arrived through an unambiguous MIC method.

METHOD. For each pair with enough records on both sides:

  * fraction of values below 6. This is the decisive one, and it is physical
    rather than statistical: a disc-diffusion zone is measured from the edge of
    a 6 mm disc, so a zone diameter CANNOT be smaller than 6. An MIC in mg/L
    very often is. The two groups separate almost completely on this alone.
  * integer fraction. A zone diameter is read in whole millimetres. An MIC on
    the doubling or Etest scale is mostly not an integer.
  * median ratio to the same pair's genuine MICs.
  * two-sample Kolmogorov-Smirnov against that pair's genuine MICs, reported as
    supporting evidence ONLY.

WHY THE KS P-VALUE IS NOT USED AS THE DECISION RULE. It was, in the first
version of this script, and it classified nothing. With thousands of records per
pair the test is so powerful that it rejects "same distribution" for every pair,
including one whose disputed and genuine medians are identical to three decimal
places (p = 5e-158 at a median ratio of 1.0). That is sample size, not effect
size. The criteria below are effect sizes and physical bounds, which do not
inflate with n. The KS statistic is kept in the output because it is an effect
size; the p-value is kept only so a reader can see this for themselves.

A pair is called ZONE only when the evidence is unambiguous, MIC only when the
disputed values are statistically indistinguishable from known MICs, and
AMBIGUOUS otherwise. AMBIGUOUS is a real verdict, not a failure: those records
stay excluded, because admitting a record that might be a zone diameter risks an
inverted label, and that is the error that matters clinically.

Writes results/method_field_adjudication.json.

Usage: python3 -I scripts/method_field_adjudication.py
"""
from __future__ import annotations

import collections
import csv
import json
import os
import statistics
import sys

from scipy.stats import ks_2samp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

from preprocessing.labels import is_mic_method  # noqa: E402

AST = "data/interim/ast_records.csv"
OUT = "results/method_field_adjudication.json"

MIN_DISPUTED = 100       # below this a distribution test says little
MIN_REFERENCE = 100      # genuine-MIC records needed as the reference
INTEGER_FRACTION_ZONE = 0.90   # at/above this, values are whole millimetres
INTEGER_FRACTION_MIC = 0.70    # below this, values are not whole-number readings
SUB6_FRACTION_ZONE = 0.05      # below this, essentially nothing is under 6
SUB6_FRACTION_MIC = 0.70       # at/above this, most values are impossible as zones
#: A disc is 6 mm across, so a measured zone cannot be smaller than that.
ZONE_PHYSICAL_FLOOR_MM = 6.0


def main() -> int:
    buckets: dict[tuple[str, str], dict[str, list[float]]] = collections.defaultdict(
        lambda: {"disputed": [], "reference": []})
    n_rows = 0
    with open(AST, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            n_rows += 1
            if r["measurement_unit"] != "mg/L":
                continue
            try:
                v = float(r["measurement_value"])
            except (ValueError, TypeError):
                continue
            if v <= 0:
                continue
            key = (r["_species_queried"], r["antibiotic"])
            side = ("reference" if is_mic_method(r.get("laboratory_typing_method", ""))
                    else "disputed")
            buckets[key][side].append(v)

    pairs, totals = [], collections.Counter()
    for (sp, drug), v in sorted(buckets.items()):
        dis, ref = v["disputed"], v["reference"]
        if len(dis) < MIN_DISPUTED:
            continue
        int_frac = sum(1 for x in dis if x == int(x)) / len(dis)
        sub6 = sum(1 for x in dis if x < ZONE_PHYSICAL_FLOOR_MM) / len(dis)
        med_d = statistics.median(dis)
        entry = {
            "species": sp, "antibiotic": drug,
            "n_disputed": len(dis), "n_reference": len(ref),
            "disputed_median": round(med_d, 6),
            "disputed_integer_fraction": round(int_frac, 6),
            "disputed_fraction_below_6": round(sub6, 6),
            "disputed_min": round(min(dis), 6), "disputed_max": round(max(dis), 6),
        }
        if len(ref) < MIN_REFERENCE:
            entry["verdict"] = "ambiguous"
            entry["reason"] = "too few genuine-MIC records for this pair to compare against"
        else:
            med_r = statistics.median(ref)
            ks = ks_2samp(dis, ref)
            ratio = med_d / med_r if med_r else float("inf")
            entry.update({
                "reference_median": round(med_r, 6),
                "median_ratio": round(ratio, 6),
                "ks_statistic": round(float(ks.statistic), 6),
                "ks_p_value": float(ks.pvalue),
            })
            if sub6 < SUB6_FRACTION_ZONE and int_frac >= INTEGER_FRACTION_ZONE:
                entry["verdict"] = "zone_diameter"
                entry["reason"] = (
                    f"{100 * sub6:.1f}% of values below the 6 mm disc floor and "
                    f"{100 * int_frac:.1f}% whole numbers, at a median {ratio:.1f}x "
                    f"this pair's genuine MICs: millimetres, not mg/L")
            elif sub6 >= SUB6_FRACTION_MIC and int_frac < INTEGER_FRACTION_MIC:
                entry["verdict"] = "genuine_mic"
                entry["reason"] = (
                    f"{100 * sub6:.1f}% of values are below 6, which no zone "
                    f"diameter can be, and only {100 * int_frac:.1f}% are whole "
                    f"numbers: these are MICs and the METHOD field is wrong")
            else:
                entry["verdict"] = "ambiguous"
                entry["reason"] = (
                    f"{100 * sub6:.1f}% below 6 and {100 * int_frac:.1f}% whole "
                    f"numbers: consistent with a MIXTURE of zone diameters and "
                    f"MICs under one pair, which cannot be separated per record")
        totals[entry["verdict"]] += len(dis)
        pairs.append(entry)

    out = {
        "_description": (
            "Per-pair adjudication of records whose testing method and measurement "
            "unit disagree. Decided on the measured values, because neither field "
            "is authoritative. Supersedes the blanket method-over-unit rule of "
            "D-009; see D-012."),
        "source": AST,
        "n_rows_scanned": n_rows,
        "criteria": {
            "min_disputed_records": MIN_DISPUTED,
            "min_reference_records": MIN_REFERENCE,
            "integer_fraction_for_zone": INTEGER_FRACTION_ZONE,
            "integer_fraction_for_mic": INTEGER_FRACTION_MIC,
            "sub6_fraction_for_zone": SUB6_FRACTION_ZONE,
            "sub6_fraction_for_mic": SUB6_FRACTION_MIC,
            "zone_physical_floor_mm": ZONE_PHYSICAL_FLOOR_MM,
            "_note": ("Decision uses effect sizes and the physical 6 mm disc "
                      "floor. The KS p-value is reported but NOT used: at these "
                      "sample sizes it rejects every pair regardless of effect."),
        },
        "records_by_verdict": dict(totals),
        "pairs": pairs,
    }
    os.makedirs("results", exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)

    print(f"wrote {OUT}\n")
    print(f"{'species / antibiotic':<46}{'n':>7}{'<6mm%':>7}{'int%':>7}"
          f"{'ratio':>8}  verdict")
    for e in sorted(pairs, key=lambda x: (x["verdict"], -x["n_disputed"])):
        label = f"{e['species'][:24]} / {e['antibiotic'][:19]}"
        ratio = f"{e['median_ratio']:.1f}" if "median_ratio" in e else "-"
        p = f"{e['ks_p_value']:.1e}" if "ks_p_value" in e else "-"
        print(f"{label:<46}{e['n_disputed']:>7,}"
              f"{100 * e['disputed_fraction_below_6']:>7.1f}"
              f"{100 * e['disputed_integer_fraction']:>7.1f}{ratio:>8}  "
              f"{e['verdict']}")
    print()
    for k, v in sorted(totals.items(), key=lambda x: -x[1]):
        print(f"  {k:<16} {v:,} records")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
