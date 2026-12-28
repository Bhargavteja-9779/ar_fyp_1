#!/usr/bin/env python3
"""Quantify what trusting the measurement-unit field does to the derived label.

Companion to scripts/method_unit_audit.py, which establishes that a block of
records in this archive names a disc-diffusion method while declaring the unit
mg/L, and that the values in that block are zone diameters in millimetres.

This script answers the consequence question: if a pipeline trusts the unit
field and reads those values as MICs, HOW OFTEN does the resulting label
contradict the phenotype the depositor recorded, and IN WHICH DIRECTION?

The archive's own `resistant_phenotype` column is the reference. It is not a
perfect ground truth -- it is what the depositing laboratory called the isolate
-- but it is independent of the unit field and of the breakpoint table, which is
what the comparison needs.

THE CONTROL MATTERS AS MUCH AS THE FINDING. A high disagreement rate on disputed
records would mean nothing on its own: it could simply mean the breakpoint table
is wrong, or that depositor phenotypes disagree with recomputed ones in general.
So the identical computation is run on records from genuine MIC methods, which
declare the same unit and are scored against the same breakpoints. If the
breakpoints were the problem, both groups would disagree. If the unit field is
the problem, only the disputed group will, and it will disagree in the specific
direction the inversion predicts: susceptible isolates called resistant.

Writes results/inversion_quantification.json.

Usage: python3 -I scripts/inversion_quantification.py
"""
from __future__ import annotations

import collections
import csv
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

from data.cohort import load_breakpoints          # noqa: E402
from preprocessing.labels import is_mic_method    # noqa: E402

AST = "data/interim/ast_records.csv"
OUT = "results/inversion_quantification.json"
PHENO = {"susceptible": "S", "resistant": "R", "intermediate": "I"}


def mic_label(value: float, s_bp: float, r_bp: float) -> str:
    """Label an uncensored value read as an MIC in mg/L."""
    if value <= s_bp:
        return "S"
    if value >= r_bp:
        return "R"
    return "I"


def main() -> int:
    bps = load_breakpoints()
    # Collapse to (species, drug) -> (S, R), preferring the most common entry.
    # Any (body, year, site) choice would do: the question here is the DIRECTION
    # of disagreement, which no plausible breakpoint choice reverses.
    by_pair: dict[tuple[str, str], list[tuple[float, float]]] = collections.defaultdict(list)
    for (sp, drug, _body, _yr, _site), v in bps.items():
        by_pair[(sp, drug)].append(v)
    pair_bp = {k: collections.Counter(v).most_common(1)[0][0]
               for k, v in by_pair.items()}

    groups = {"disputed": collections.Counter(), "control_true_mic": collections.Counter()}
    confusion = {"disputed": collections.Counter(), "control_true_mic": collections.Counter()}
    per_drug = collections.defaultdict(lambda: collections.Counter())
    n_rows = 0

    with open(AST, encoding="utf-8") as fh:
        for rec in csv.DictReader(fh):
            n_rows += 1
            if rec["measurement_unit"] != "mg/L":
                continue
            raw = (rec["measurement_value"] or "").strip()
            if not raw:
                continue
            # An uncensored value only: a censored one admits an interval and
            # cannot be pinned to a single label without extra assumptions.
            if (rec["measurement_sign"] or "").strip() not in ("", "="):
                continue
            try:
                val = float(raw)
            except ValueError:
                continue
            if val <= 0:
                continue
            dep = PHENO.get((rec["resistant_phenotype"] or "").strip().lower())
            if dep is None:
                continue
            key = (rec["_species_queried"], rec["antibiotic"])
            if key not in pair_bp:
                continue
            s_bp, r_bp = pair_bp[key]
            derived = mic_label(val, s_bp, r_bp)
            grp = "control_true_mic" if is_mic_method(
                rec.get("laboratory_typing_method", "")) else "disputed"
            groups[grp]["n"] += 1
            groups[grp]["agree" if derived == dep else "disagree"] += 1
            confusion[grp][f"{dep}->{derived}"] += 1
            if grp == "disputed":
                per_drug[rec["antibiotic"]][f"{dep}->{derived}"] += 1
                per_drug[rec["antibiotic"]]["n"] += 1

    out = {
        "_description": (
            "Agreement between the depositor's recorded phenotype and the label "
            "obtained by reading the measurement value as an MIC in mg/L, for "
            "records whose unit field says mg/L. 'disputed' are records whose "
            "testing method cannot produce an MIC; 'control_true_mic' are "
            "records from genuine MIC methods, scored identically."),
        "source": AST,
        "n_rows_scanned": n_rows,
        "groups": {},
        "per_drug_disputed": {},
    }
    for g, c in groups.items():
        n = c["n"]
        entry = {"n_records": n,
                 "agree": c["agree"],
                 "disagree": c["disagree"],
                 "disagreement_rate": round(c["disagree"] / n, 6) if n else None,
                 "confusion_deposited_to_derived": dict(confusion[g])}
        if n:
            s_to_r = confusion[g].get("S->R", 0)
            n_s = sum(v for k, v in confusion[g].items() if k.startswith("S->"))
            entry["n_deposited_S"] = n_s
            entry["deposited_S_called_R"] = s_to_r
            entry["rate_S_called_R"] = round(s_to_r / n_s, 6) if n_s else None
        out["groups"][g] = entry

    for drug, c in sorted(per_drug.items()):
        n_s = sum(v for k, v in c.items() if k.startswith("S->"))
        if n_s < 50:
            continue
        out["per_drug_disputed"][drug] = {
            "n_records": c["n"],
            "n_deposited_S": n_s,
            "deposited_S_called_R": c.get("S->R", 0),
            "rate_S_called_R": round(c.get("S->R", 0) / n_s, 6),
        }

    os.makedirs("results", exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)

    print(f"wrote {OUT}\n")
    for g in ("disputed", "control_true_mic"):
        e = out["groups"][g]
        if not e["n_records"]:
            print(f"{g}: no records")
            continue
        print(f"{g}:")
        print(f"  records                        {e['n_records']:,}")
        print(f"  disagree with depositor        {e['disagree']:,} "
              f"({100 * e['disagreement_rate']:.2f}%)")
        print(f"  deposited S                    {e['n_deposited_S']:,}")
        print(f"  deposited S called RESISTANT   {e['deposited_S_called_R']:,} "
              f"({100 * e['rate_S_called_R']:.2f}%)")
        print()
    print("disputed records, by antibiotic (>=50 deposited-S records):")
    print(f"  {'antibiotic':<24}{'dep. S':>8}{'called R':>10}{'rate':>8}")
    for d, v in sorted(out["per_drug_disputed"].items(),
                       key=lambda x: -x[1]["rate_S_called_R"]):
        print(f"  {d:<24}{v['n_deposited_S']:>8,}{v['deposited_S_called_R']:>10,}"
              f"{100 * v['rate_S_called_R']:>7.1f}%")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
