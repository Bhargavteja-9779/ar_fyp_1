#!/usr/bin/env python3
"""
ResistNet -- Phase F driver: enumerate and execute the pre-registered grid.

Runs E2 (label decomposition), E3 (cohort decomposition) and E4 (intermediate
conventions). Every cell is independent and resumable, so this can be stopped
and restarted at any point without losing completed work or recomputing it.

E2 runs on the FIXED GENOME SET -- the intersection on which every label
convention is defined -- so no genome enters or leaves when the labelling rule
changes and any difference is a labelling effect by construction. E3 does the
converse: it holds the labelling rule fixed and varies admission, so any
difference there is a cohort effect. That pairing is the decomposition.

Usage:
    python3 scripts/run_experiments.py --experiment e2 [--pairs 12] [--dry-run]
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from data.cohort import CohortSpec, build_cohort, fixed_genome_set, load_breakpoints  # noqa: E402
from splits.regimes import (  # noqa: E402
    grouped_folds, leave_one_group_out, random_folds, temporal_folds,
)
from training.runner import Cell, run_cell  # noqa: E402

RECORDS = "data/interim/ast_records.csv"
GENES = "data/interim/features_amr_genes.jsonl"
META = "data/interim/genome_metadata.jsonl"

LABEL_CONVENTIONS = ["deposited", "uniform_clsi", "uniform_eucast",
                     "record_own_standard"]
ADMISSION_RULES = ["all_lab", "has_mic", "names_standard", "single_standard",
                   "qc_pass"]
INTERMEDIATE_RULES = ["exclude", "merge_to_r", "merge_to_s", "three_class"]
SPLIT_REGIMES = ["random", "lineage", "study", "temporal"]
MODELS = ["majority", "logreg_elasticnet", "random_forest", "lightgbm"]
SEEDS = [20118, 20119, 20120, 20121, 20122]

#: Models with no stochastic component. Repeating them across seeds produces
#: identical results, so they are run once rather than five times.
DETERMINISTIC_MODELS = {"majority"}


def seeds_for(model: str) -> list[int]:
    return [SEEDS[0]] if model in DETERMINISTIC_MODELS else SEEDS

MIN_GENOMES = 150          # below this a pair cannot support 5-fold evaluation
MIN_MINORITY = 20          # below this the minority class is uninformative


def load_records() -> list[dict]:
    csv.field_size_limit(10 ** 7)
    with open(RECORDS) as fh:
        return list(csv.DictReader(fh))


def load_genes() -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    with open(GENES) as fh:
        for line in fh:
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            out[d["genome_id"]] = d.get("genes", [])
    return out


def load_meta() -> dict[str, dict]:
    out: dict[str, dict] = {}
    with open(META) as fh:
        for line in fh:
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            out[d["genome_id"]] = d
    return out


def make_folds(regime: str, gids: list[str], meta: dict[str, dict],
               seed: int, n_splits: int = 5):
    if regime == "random":
        return list(random_folds(len(gids), n_splits, seed))
    if regime == "lineage":
        groups = [(meta.get(g, {}).get("mlst") or "") for g in gids]
        return list(grouped_folds(groups, n_splits, seed))
    if regime == "study":
        groups = [(meta.get(g, {}).get("bioproject_accession") or "") for g in gids]
        return list(grouped_folds(groups, n_splits, seed))
    if regime == "temporal":
        years = [meta.get(g, {}).get("collection_year") for g in gids]
        return list(temporal_folds(years, n_splits=4, min_test=30))
    if regime == "leave_one_study_out":
        groups = [(meta.get(g, {}).get("bioproject_accession") or "") for g in gids]
        return list(leave_one_group_out(groups))
    raise ValueError(regime)


def select_pairs(records: list[dict], genes: dict, meta: dict, bps: dict,
                 n_pairs: int) -> list[tuple[str, str]]:
    """Pairs that support the full factorial, ranked by fixed-set size.

    Selection uses only cohort SIZE, never any performance figure, so it cannot
    be a post-hoc choice of favourable pairs.
    """
    by_pair: dict[tuple[str, str], int] = defaultdict(int)
    for r in records:
        by_pair[(r["_species_queried"], r["antibiotic"])] += 1

    scored: list[tuple[int, str, str]] = []
    for (sp, drug), _n in by_pair.items():
        cohorts = []
        ok = True
        for conv in LABEL_CONVENTIONS:
            c = build_cohort(records, CohortSpec(sp, drug, conv, "has_mic",
                                                 "three_class"), bps, meta)
            if len(c) < MIN_GENOMES:
                ok = False
                break
            cohorts.append(c)
        if not ok:
            continue
        fixed = fixed_genome_set(cohorts)
        with_feats = {g for g in fixed if g in genes}
        if len(with_feats) < MIN_GENOMES:
            continue
        scored.append((len(with_feats), sp, drug))
    scored.sort(reverse=True)
    return [(sp, drug) for _n, sp, drug in scored[:n_pairs]]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--experiment", choices=["e2", "e3", "e4"], required=True)
    ap.add_argument("--pairs", type=int, default=12)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--max-cells", type=int, default=0)
    a = ap.parse_args()

    print("loading inputs ...", flush=True)
    records, genes, meta = load_records(), load_genes(), load_meta()
    bps = load_breakpoints()
    print(f"  {len(records)} records, {len(genes)} genomes with features, "
          f"{len(meta)} with metadata, {len(bps)} breakpoint entries", flush=True)

    pairs = select_pairs(records, genes, meta, bps, a.pairs)
    print(f"\nselected {len(pairs)} pairs (by cohort size only, never by score):")
    for sp, drug in pairs:
        print(f"  {sp} / {drug}")
    if not pairs:
        print("no pair meets the minimum; nothing to run")
        return 1

    cells: list[tuple] = []
    for sp, drug in pairs:
        if a.experiment == "e2":
            base = dict(admission="has_mic", intermediate="exclude")
            cohorts = {conv: build_cohort(
                records, CohortSpec(sp, drug, conv, "has_mic", "exclude"),
                bps, meta) for conv in LABEL_CONVENTIONS}
            fixed = fixed_genome_set(cohorts.values()) & set(genes)
            if len(fixed) < MIN_GENOMES:
                continue
            for conv, coh in cohorts.items():
                keep = [(g, l) for g, l in zip(coh.genome_ids, coh.labels)
                        if g in fixed]
                gids = [g for g, _ in keep]
                labs = [l for _, l in keep]
                if len(set(labs)) < 2 or min(
                        np.unique(labs, return_counts=True)[1]) < MIN_MINORITY:
                    continue
                for regime in SPLIT_REGIMES:
                    for model in MODELS:
                        for seed in seeds_for(model):
                            cells.append((Cell(sp, drug, conv, "has_mic",
                                               "exclude", regime, model, seed,
                                               True), gids, labs,
                                          {"n_fixed": len(fixed), **base}))
        elif a.experiment == "e3":
            for rule in ADMISSION_RULES:
                coh = build_cohort(records, CohortSpec(sp, drug, "uniform_clsi",
                                                       rule, "exclude"), bps, meta)
                keep = [(g, l) for g, l in zip(coh.genome_ids, coh.labels)
                        if g in genes]
                gids = [g for g, _ in keep]
                labs = [l for _, l in keep]
                if len(gids) < MIN_GENOMES or len(set(labs)) < 2:
                    continue
                if min(np.unique(labs, return_counts=True)[1]) < MIN_MINORITY:
                    continue
                for regime in SPLIT_REGIMES:
                    for model in MODELS:
                        for seed in seeds_for(model):
                            cells.append((Cell(sp, drug, "uniform_clsi", rule,
                                               "exclude", regime, model, seed,
                                               False), gids, labs,
                                          {"n_cohort": len(gids)}))
        else:  # e4
            cohorts = {ir: build_cohort(
                records, CohortSpec(sp, drug, "uniform_clsi", "has_mic", ir),
                bps, meta) for ir in INTERMEDIATE_RULES}
            # Fix the genome set across rules that retain every genome, so the
            # comparison is not confounded by 'exclude' dropping isolates.
            retained = fixed_genome_set(
                [cohorts[ir] for ir in ("merge_to_r", "merge_to_s",
                                        "three_class")]) & set(genes)
            for ir, coh in cohorts.items():
                keep = [(g, l) for g, l in zip(coh.genome_ids, coh.labels)
                        if g in retained]
                gids = [g for g, _ in keep]
                labs = [l for _, l in keep]
                if len(gids) < MIN_GENOMES or len(set(labs)) < 2:
                    continue
                if min(np.unique(labs, return_counts=True)[1]) < MIN_MINORITY:
                    continue
                for regime in SPLIT_REGIMES:
                    for model in MODELS:
                        for seed in seeds_for(model):
                            cells.append((Cell(sp, drug, "uniform_clsi",
                                               "has_mic", ir, regime, model,
                                               seed, True), gids, labs,
                                          {"n_retained": len(retained)}))

    todo = [c for c in cells if not c[0].done()]
    print(f"\n{a.experiment}: {len(cells)} cells, {len(cells) - len(todo)} already "
          f"done, {len(todo)} to run")
    if a.dry_run:
        return 0
    if a.max_cells:
        todo = todo[: a.max_cells]

    t0 = time.time()
    for i, (cell, gids, labs, extra) in enumerate(todo, 1):
        folds = make_folds(cell.split_regime, gids, meta, cell.seed)
        if not folds:
            continue
        run_cell(cell, gids, labs, genes, folds, extra=extra)
        if i % 25 == 0 or i == len(todo):
            el = time.time() - t0
            print(f"  {i}/{len(todo)} cells  {el / 60:.1f} min  "
                  f"ETA {(len(todo) - i) * el / i / 3600:.2f} h", flush=True)
    print(f"\ndone in {(time.time() - t0) / 60:.1f} min")
    return 0


if __name__ == "__main__":
    sys.exit(main())
