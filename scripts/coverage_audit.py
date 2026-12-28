#!/usr/bin/env python3
"""Measure what the ResistNet pipeline can actually construct.

This is the measurement behind Sections 3.1-3.3 of the Technology and Code
manuscript. It reports the pipeline's COVERAGE -- how many species-antibiotic
cohorts it can build, how large they are, what each validation gate removes, and
how breakpoint resolution distributes across taxonomic ranks.

It deliberately reports no model performance of any kind. Coverage is a property
of the construction layer; performance belongs to the companion study and is not
reproduced here (journal_selection/paper_portfolio.md Section 7).

Usage: python3 -I scripts/coverage_audit.py [--min-records 200]
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))

from data.cohort import (  # noqa: E402
    CohortSpec, build_cohort, fixed_genome_set, load_breakpoints,
)

RECORDS = "data/interim/ast_records.csv"
META = "data/interim/genome_metadata.jsonl"
BREAKPOINTS = "data/reference/breakpoints.csv"
OUT = "results/coverage_audit.json"

CORE_CONVENTIONS = ["deposited", "uniform_clsi", "uniform_eucast"]
ALL_CONVENTIONS = CORE_CONVENTIONS + ["record_own_standard"]

# The grid's own thresholds, restated here rather than imported, so that this
# measurement does not change if the grid's selection policy is retuned.
MIN_GENOMES = 150
MIN_MINORITY = 20


def _load_records() -> list[dict]:
    csv.field_size_limit(10 ** 7)
    with open(RECORDS, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _load_meta() -> dict[str, dict]:
    out: dict[str, dict] = {}
    with open(META, encoding="utf-8") as fh:
        for line in fh:
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            out[d["genome_id"]] = d
    return out


def _dist(labels: list[str]) -> dict[str, int]:
    d: dict[str, int] = {}
    for x in labels:
        d[x] = d.get(x, 0) + 1
    return d


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-records", type=int, default=200,
                    help="skip pairs with fewer raw records than this")
    a = ap.parse_args()

    print("loading inputs ...", flush=True)
    records = _load_records()
    meta = _load_meta()
    bps = load_breakpoints()
    print(f"  {len(records):,} records, {len(meta):,} genomes with metadata, "
          f"{len(bps):,} breakpoint entries", flush=True)

    # ---- breakpoint resolution depth -------------------------------------
    # load_breakpoints() returns (S, R) tuples and does not retain the depth it
    # resolved at, so the depth census is read from the breakpoint table with
    # the SAME admission filters applied, and with the same most-specific-rank
    # rule, so that the census describes the entries actually in use.
    depth_census: dict[str, int] = defaultdict(int)
    depth_by_species: dict[str, dict[str, int]] = defaultdict(
        lambda: defaultdict(int))
    resolved_depth: dict[tuple, int] = {}
    with open(BREAKPOINTS, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["type"] != "human" or r["uti"] == "TRUE":
                continue
            if (r["flag_no_S_category"] == "True"
                    or r["flag_non_systemic"] == "True"):
                continue
            if r["breakpoint_S"] in ("", "NA") or r["breakpoint_R"] in ("", "NA"):
                continue
            key = (r["species"], r["drug"], r["standard_body"],
                   r["standard_year"], r["site"])
            depth = int(r.get("taxonomic_depth") or 0)
            if key in resolved_depth and resolved_depth[key] <= depth:
                continue
            resolved_depth[key] = depth
    if len(resolved_depth) != len(bps):
        print(f"  WARNING: depth census has {len(resolved_depth):,} entries but "
              f"load_breakpoints returned {len(bps):,}; the filters have drifted "
              f"apart and the depth census is NOT describing the entries in use",
              flush=True)
    for key, depth in resolved_depth.items():
        depth_census[str(depth)] += 1
        depth_by_species[key[0]][str(depth)] += 1

    by_pair: dict[tuple[str, str], int] = defaultdict(int)
    for r in records:
        by_pair[(r["_species_queried"], r["antibiotic"])] += 1
    candidates = sorted((p for p, n in by_pair.items() if n >= a.min_records),
                        key=lambda p: -by_pair[p])
    print(f"  {len(candidates):,} candidate pairs with >= {a.min_records} "
          f"records (of {len(by_pair):,} total)", flush=True)

    # ---- per-pair construction -------------------------------------------
    gate_census: dict[str, int] = defaultdict(int)
    pairs_out: list[dict] = []
    qualifying: list[dict] = []

    for i, (sp, drug) in enumerate(candidates, 1):
        if i % 25 == 0:
            print(f"  {i}/{len(candidates)} pairs", flush=True)
        row: dict = {"species": sp, "antibiotic": drug,
                     "n_raw_records": by_pair[(sp, drug)], "conventions": {}}
        cohorts = []
        for conv in ALL_CONVENTIONS:
            c = build_cohort(records,
                             CohortSpec(sp, drug, conv, "has_mic",
                                        "three_class"), bps, meta)
            dist = _dist(c.labels)
            row["conventions"][conv] = {
                "n_genomes": len(c),
                "n_records_seen": c.n_records_seen,
                "n_conflicting_genomes": c.n_conflicting_genomes,
                "n_classes": len(dist),
                "label_distribution": dist,
                "dropped": dict(c.dropped),
            }
            for why, n in c.dropped.items():
                gate_census[why] += n
            if conv in CORE_CONVENTIONS:
                cohorts.append(c)

        core_ok = all(row["conventions"][c]["n_genomes"] >= MIN_GENOMES
                      for c in CORE_CONVENTIONS)
        if core_ok:
            fixed = fixed_genome_set(cohorts)
            row["n_fixed_genome_set"] = len(fixed)
            minorities = []
            for conv in CORE_CONVENTIONS:
                d = row["conventions"][conv]["label_distribution"]
                minorities.append(min(d.values()) if d else 0)
            row["min_minority_across_core"] = min(minorities) if minorities else 0
            row["qualifies"] = (len(fixed) >= MIN_GENOMES
                                and row["min_minority_across_core"] >= MIN_MINORITY)
        else:
            row["n_fixed_genome_set"] = 0
            row["min_minority_across_core"] = 0
            row["qualifies"] = False

        if row["qualifies"]:
            qualifying.append(row)
        pairs_out.append(row)

    sizes = [r["n_fixed_genome_set"] for r in qualifying]
    species = sorted({r["species"] for r in qualifying})
    drugs = sorted({r["antibiotic"] for r in qualifying})

    # record_own_standard is defined only where records name a standard AND a
    # year; report how often that holds among qualifying pairs.
    ros_defined = sum(1 for r in qualifying
                      if r["conventions"]["record_own_standard"]["n_genomes"]
                      >= MIN_GENOMES)

    out = {
        "_description": (
            "Coverage of the ResistNet construction layer: constructible cohorts, "
            "their sizes, the validation-gate exclusion census, and breakpoint "
            "resolution depth. Generated by scripts/coverage_audit.py. Reports no "
            "model performance of any kind."
        ),
        "thresholds": {"min_genomes": MIN_GENOMES,
                       "min_minority_class": MIN_MINORITY,
                       "min_raw_records_to_consider": a.min_records},
        "inputs": {"n_records": len(records), "n_genomes_with_metadata": len(meta),
                   "n_breakpoint_entries": len(bps)},
        "pairs_considered": len(candidates),
        "pairs_in_archive": len(by_pair),
        "coverage": {
            "n_qualifying_pairs": len(qualifying),
            "n_species": len(species), "species": species,
            "n_antibiotics": len(drugs), "antibiotics": drugs,
            "fixed_genome_set_size": {
                "min": min(sizes) if sizes else None,
                "median": statistics.median(sizes) if sizes else None,
                "max": max(sizes) if sizes else None,
                "total": sum(sizes),
            },
            "n_qualifying_pairs_with_record_own_standard": ros_defined,
        },
        "validation_gate_census": dict(sorted(gate_census.items(),
                                             key=lambda kv: -kv[1])),
        "breakpoint_resolution_depth": {
            "by_depth": dict(sorted(depth_census.items())),
            "by_species": {k: dict(sorted(v.items()))
                           for k, v in sorted(depth_by_species.items())},
            "_note": (
                "Depth 0 is the species rank; higher values are progressively "
                "broader taxonomic ranks reached through the resolution chain. "
                "Entries at depth > 0 are precisely those a species-rank-only "
                "lookup would fail to find."
            ),
        },
        "pairs": pairs_out,
    }

    os.makedirs("results", exist_ok=True)
    tmp = OUT + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
        fh.write("\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, OUT)

    c = out["coverage"]
    print(f"\nqualifying pairs: {c['n_qualifying_pairs']} "
          f"across {c['n_species']} species and {c['n_antibiotics']} antibiotics")
    print(f"fixed-genome-set size: min {c['fixed_genome_set_size']['min']}, "
          f"median {c['fixed_genome_set_size']['median']}, "
          f"max {c['fixed_genome_set_size']['max']}, "
          f"total {c['fixed_genome_set_size']['total']:,}")
    print(f"record_own_standard defined for "
          f"{c['n_qualifying_pairs_with_record_own_standard']} of "
          f"{c['n_qualifying_pairs']} qualifying pairs")
    print("\nbreakpoint entries by resolution depth:")
    for d, n in out["breakpoint_resolution_depth"]["by_depth"].items():
        print(f"  depth {d}: {n:,}")
    print("\ntop validation-gate exclusion reasons (summed over all cohorts):")
    for why, n in list(out["validation_gate_census"].items())[:12]:
        print(f"  {why}: {n:,}")
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
