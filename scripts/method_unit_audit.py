#!/usr/bin/env python3
"""Audit the agreement between the archived testing-method field and the
archived measurement-unit field.

Written after protocol deviation D-009. The BV-BRC AST table carries both a
`laboratory_typing_method` and a `measurement_unit`. These two fields are not
consistent with one another: a large block of records names a disc-diffusion
method while declaring the unit mg/L, and the value such a record carries is a
zone diameter in millimetres, not a concentration. Admitting those records to an
MIC analysis on the strength of the unit field alone assigns the inverted label,
because a large zone means susceptible and a large MIC means resistant.

This script measures the size and the signature of that block. It writes a
machine-generated JSON record; no number in the manuscript describing this
phenomenon comes from anywhere else.

Usage: python3 -I scripts/method_unit_audit.py
"""
from __future__ import annotations

import csv
import json
import os
import statistics
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from src.preprocessing.labels import NON_MIC_METHODS, is_mic_method  # noqa: E402

AST = "data/interim/ast_records.csv"
OUT = "results/method_unit_audit.json"

# Reported as a worked example because a clinical breakpoint for it sits far
# below any plausible zone diameter, which makes the inversion unambiguous.
EXAMPLE_DRUG = "ciprofloxacin"


def _num(s: str) -> float | None:
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return v


def main() -> int:
    csv.field_size_limit(10 ** 7)

    method_census: dict[str, int] = {}
    unit_census: dict[str, int] = {}
    # method x unit, restricted to the units that matter
    cross: dict[str, dict[str, int]] = {}

    n_rows = 0
    n_lab = 0
    mgL = 0
    mgL_non_mic_method = 0
    mgL_non_mic_method_with_value = 0
    non_mic_by_method: dict[str, int] = {}

    ex_disk: list[float] = []
    ex_true: list[float] = []
    # Value signature of the disputed block, across all antibiotics. A zone
    # diameter is read in whole millimetres and cannot fall below the diameter
    # of the disc itself; an MIC is read on a doubling dilution series, most of
    # whose steps are not integers.
    sig_vals: dict[str, int] = {}

    with open(AST, newline="", encoding="utf-8") as fh:
        for rec in csv.DictReader(fh):
            n_rows += 1
            if (rec.get("evidence") or "").strip() != "Laboratory Method":
                continue
            n_lab += 1

            method = (rec.get("laboratory_typing_method") or "").strip()
            unit = (rec.get("measurement_unit") or "").strip()
            mkey = method or "(empty)"
            ukey = unit or "(empty)"
            method_census[mkey] = method_census.get(mkey, 0) + 1
            unit_census[ukey] = unit_census.get(ukey, 0) + 1
            cross.setdefault(mkey, {})
            cross[mkey][ukey] = cross[mkey].get(ukey, 0) + 1

            if unit != "mg/L":
                continue
            mgL += 1
            ok = is_mic_method(method)
            if not ok:
                mgL_non_mic_method += 1
                non_mic_by_method[mkey] = non_mic_by_method.get(mkey, 0) + 1
                if (rec.get("measurement_value") or "").strip():
                    mgL_non_mic_method_with_value += 1

            if not ok:
                raw = (rec.get("measurement_value") or "").strip()
                if raw:
                    sig_vals[raw] = sig_vals.get(raw, 0) + 1

            if (rec.get("antibiotic") or "").strip().lower() != EXAMPLE_DRUG:
                continue
            v = _num((rec.get("measurement_value") or "").strip())
            if v is None:
                continue
            (ex_disk if not ok else ex_true).append(v)

    def summarise(xs: list[float]) -> dict:
        if not xs:
            return {"n": 0}
        xs = sorted(xs)
        return {
            "n": len(xs),
            "min": xs[0],
            "p25": xs[len(xs) // 4],
            "median": statistics.median(xs),
            "p75": xs[(3 * len(xs)) // 4],
            "max": xs[-1],
        }

    sig_total = sum(sig_vals.values())
    sig_int = sum(n for v, n in sig_vals.items()
                  if (_num(v) is not None and float(v) == int(float(v))))
    signature = {
        "n_values": sig_total,
        "n_distinct_values": len(sig_vals),
        "pct_integer_valued": (round(100 * sig_int / sig_total, 2)
                               if sig_total else None),
        "ten_most_common": [
            {"value": v, "n": n, "pct": round(100 * n / sig_total, 2)}
            for v, n in sorted(sig_vals.items(), key=lambda kv: -kv[1])[:10]
        ],
        "_note": (
            "Reported across all antibiotics for records whose method is on the "
            "non-MIC denylist while the unit field claims mg/L. The modal value is "
            "the diameter of the antibiotic disc itself, which is the reading for an "
            "isolate that produced no zone of inhibition; it has no interpretation "
            "as a modal concentration."
        ),
    }

    out = {
        "_description": (
            "Agreement between laboratory_typing_method and measurement_unit in the "
            "BV-BRC AST table, restricted to evidence='Laboratory Method'. Generated "
            "by scripts/method_unit_audit.py; see REVIEW/protocol_deviations.md D-009."
        ),
        "source_file": AST,
        "n_rows_total": n_rows,
        "n_laboratory_method": n_lab,
        "non_mic_method_denylist": sorted(NON_MIC_METHODS),
        "method_census": dict(sorted(method_census.items(),
                                    key=lambda kv: -kv[1])),
        "unit_census": dict(sorted(unit_census.items(), key=lambda kv: -kv[1])),
        "method_by_unit": cross,
        "unit_is_mgL": {
            "n": mgL,
            "n_with_non_mic_method": mgL_non_mic_method,
            "n_with_non_mic_method_and_a_value": mgL_non_mic_method_with_value,
            "by_method": dict(sorted(non_mic_by_method.items(),
                                     key=lambda kv: -kv[1])),
            "pct_contaminated": (round(100 * mgL_non_mic_method / mgL, 4)
                                 if mgL else None),
        },
        "value_signature_of_disputed_block": signature,
        "worked_example": {
            "antibiotic": EXAMPLE_DRUG,
            "unit_claimed": "mg/L",
            "non_mic_method_values": summarise(ex_disk),
            "true_mic_method_values": summarise(ex_true),
            "_note": (
                "Both groups declare the unit mg/L. The non-MIC-method group has a "
                "distribution characteristic of zone diameters in millimetres; the "
                "true-MIC group has a distribution characteristic of concentrations."
            ),
        },
    }

    os.makedirs("results", exist_ok=True)
    tmp = OUT + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=False)
        fh.write("\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, OUT)

    print(f"laboratory-method rows: {n_lab:,} of {n_rows:,}")
    print(f"unit=mg/L: {mgL:,}")
    print(f"  of which a non-MIC method: {mgL_non_mic_method:,} "
          f"({out['unit_is_mgL']['pct_contaminated']}%)")
    for m, c in out["unit_is_mgL"]["by_method"].items():
        print(f"    {m}: {c:,}")
    print(f"\nvalue signature of the disputed block: "
          f"{signature['pct_integer_valued']}% integer-valued, "
          f"{signature['n_distinct_values']} distinct values")
    for e in signature["ten_most_common"][:5]:
        print(f"    {e['value']:>8}  {e['n']:,} ({e['pct']}%)")
    print(f"\n{EXAMPLE_DRUG}, unit claimed mg/L:")
    print(f"  non-MIC method : {out['worked_example']['non_mic_method_values']}")
    print(f"  true MIC method: {out['worked_example']['true_mic_method_values']}")
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
