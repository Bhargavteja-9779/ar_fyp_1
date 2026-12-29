#!/usr/bin/env python3
"""Can a genome-based model safely rule OUT resistance for part of the caseload?

THE REAL PROBLEM. Phenotypic susceptibility testing takes a day or two. A
genome-based prediction is available as soon as the isolate is sequenced, but
at a very major error of 0.24-0.46 -- a resistant isolate reported susceptible
-- no model in this study may be used to report a result. A diagnostic
laboratory does not actually need a model that is right about every isolate.
It needs to know whether there is a SUBSET it can act on early, and how big
that subset is.

THE RULE EVALUATED. One-sided and clinically motivated, not a generic
abstention: report Susceptible from the genome only when the model's estimated
probability of resistance is at or below a threshold; send every other isolate
for full testing. The quantity of interest is then COVERAGE -- the share of
isolates that can be released early -- at a very major error the laboratory
would accept among those released.

WHY THIS BELONGS IN THIS PAPER. The achievable coverage is itself a function of
how the evaluation was split. Measured on a random split it is an overestimate,
for exactly the reason the rest of the paper documents, and the overstatement
is in the one number a laboratory would use to decide whether to deploy.

This script caches per-cell out-of-fold probabilities so it is resumable and
so the curves can be recomputed without refitting.
"""
from __future__ import annotations

import hashlib
import json
import multiprocessing as mp
import os
import sys
import time
from collections import defaultdict

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from data.cohort import CohortSpec, build_cohort, load_breakpoints  # noqa: E402
from splits.regimes import (grouped_folds, random_folds,  # noqa: E402
                            temporal_folds)
from training.runner import MODEL_CONFIGS, build_matrix  # noqa: E402

CACHE = os.path.join(ROOT, "results", "selective_cache")
OUT = os.path.join(ROOT, "results", "selective_prediction.json")

REGIMES = ["random", "lineage", "study", "temporal"]
MODELS = ["logreg_elasticnet", "random_forest", "lightgbm"]
SEEDS = [20118, 20119, 20120, 20121, 20122]

#: Matches the e3 admission axis at its broadest level, so these cohorts are
#: the ones the paper's own admission analysis uses.
ADMISSION = "all_lab"
CONVENTION = "uniform_clsi"
INTERMEDIATE = "exclude"

MIN_GENOMES = 150
MIN_MINORITY = 20

#: Very major error rates a laboratory might accept among early-released
#: isolates. 0.03 is near the conventional device expectation; 0.01 is
#: stricter; 0.05 is permissive and included to show the shape.
VME_TARGETS = [0.01, 0.03, 0.05]


def cell_id(sp, drug, regime, model, seed):
    key = f"{sp}|{drug}|{CONVENTION}|{ADMISSION}|{INTERMEDIATE}|{regime}|{model}|{seed}"
    return hashlib.sha256(key.encode()).hexdigest()[:20]


def make_folds(regime, gids, meta, seed, n_splits=5):
    if regime == "random":
        return list(random_folds(len(gids), n_splits, seed))
    if regime == "lineage":
        return list(grouped_folds([(meta.get(g, {}).get("mlst") or "")
                                   for g in gids], n_splits, seed))
    if regime == "study":
        return list(grouped_folds(
            [(meta.get(g, {}).get("bioproject_accession") or "")
             for g in gids], n_splits, seed))
    if regime == "temporal":
        return list(temporal_folds(
            [meta.get(g, {}).get("collection_year") for g in gids],
            n_splits=4, min_test=30))
    raise ValueError(regime)


def _proba(model, X_tr, y_tr, X_te, seed):
    """Probability of the RESISTANT class for each test genome."""
    cfg = dict(MODEL_CONFIGS[model])
    if model.startswith("logreg"):
        from sklearn.linear_model import LogisticRegression
        clf = LogisticRegression(**cfg)
    elif model == "random_forest":
        from sklearn.ensemble import RandomForestClassifier
        cfg["random_state"] = seed
        clf = RandomForestClassifier(**cfg)
    elif model.startswith("lightgbm"):
        import lightgbm as lgb
        cfg["random_state"] = seed
        cfg["verbose"] = -1
        clf = lgb.LGBMClassifier(**cfg)
    else:
        raise ValueError(model)
    classes = np.unique(y_tr)
    if len(classes) < 2:
        # Degenerate fold: the only class seen gets probability 1.
        return np.full(len(X_te), 1.0 if classes[0] == "R" else 0.0)
    clf.fit(X_tr, y_tr)
    p = clf.predict_proba(X_te)
    idx = list(clf.classes_).index("R")
    return p[:, idx]


def run_one(task):
    """Fit one cell and cache its out-of-fold probabilities."""
    sp, drug, regime, model, seed = task
    cid = cell_id(sp, drug, regime, model, seed)
    path = os.path.join(CACHE, f"{cid}.json")
    if os.path.exists(path):
        return ("cached", cid)

    recs, genes, meta, bps = _WORKER["recs"], _WORKER["genes"], \
        _WORKER["meta"], _WORKER["bps"]
    coh = build_cohort(recs, CohortSpec(sp, drug, CONVENTION, ADMISSION,
                                        INTERMEDIATE), bps, meta)
    keep = [(g, l) for g, l in zip(coh.genome_ids, coh.labels) if g in genes]
    gids = [g for g, _ in keep]
    labs = [l for _, l in keep]
    if len(gids) < MIN_GENOMES or len(set(labs)) < 2:
        return ("skip_small", cid)
    if min(np.unique(labs, return_counts=True)[1]) < MIN_MINORITY:
        return ("skip_minority", cid)

    folds = make_folds(regime, gids, meta, seed)
    if not folds:
        return ("skip_no_folds", cid)

    y = np.asarray(labs, dtype=object)
    truth, prob, ids = [], [], []
    for tr, te in folds:
        if len(tr) == 0 or len(te) == 0:
            continue
        tr_ids = [gids[i] for i in tr]
        te_ids = [gids[i] for i in te]
        X_tr, vocab = build_matrix(tr_ids, genes)
        if X_tr.shape[1] == 0:
            continue
        X_te, _ = build_matrix(te_ids, genes, vocabulary=vocab)
        p = _proba(model, X_tr, y[tr], X_te, seed)
        truth.extend(y[te].tolist())
        prob.extend([float(x) for x in p])
        ids.extend(te_ids)

    if not truth:
        return ("skip_empty", cid)
    os.makedirs(CACHE, exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump({"species": sp, "drug": drug, "split_regime": regime,
                   "model": model, "seed": seed, "n": len(truth),
                   "truth": truth, "prob_r": prob,
                   "genome_ids": ids}, fh)
    os.replace(tmp, path)
    return ("ran", cid)


_WORKER: dict = {}


def _init():
    """Load the shared read-only inputs once per worker process."""
    import csv
    csv.field_size_limit(10 ** 7)
    with open(os.path.join(ROOT, "data/interim/ast_records.csv")) as fh:
        _WORKER["recs"] = list(csv.DictReader(fh))
    g: dict = {}
    with open(os.path.join(ROOT, "data/interim/features_amr_genes.jsonl")) as fh:
        for line in fh:
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            g[d["genome_id"]] = d.get("genes", [])
    _WORKER["genes"] = g
    m: dict = {}
    with open(os.path.join(ROOT, "data/interim/genome_metadata.jsonl")) as fh:
        for line in fh:
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            m[d["genome_id"]] = d
    _WORKER["meta"] = m
    _WORKER["bps"] = load_breakpoints(
        os.path.join(ROOT, "data/reference/breakpoints.csv"))


def pairs_from_coverage():
    path = os.path.join(ROOT, "results/coverage_audit.json")
    with open(path, encoding="utf-8") as fh:
        cov = json.load(fh)
    #: Only the pairs that qualify for the paper's main analysis. Using the
    #: full considered list would silently widen the cohort set beyond the one
    #: every other result in this paper is computed on.
    return [(p["species"], p["antibiotic"]) for p in cov.get("pairs", [])
            if p.get("qualifies")]


def main():
    pairs = pairs_from_coverage()
    tasks = [(sp, dr, rg, mo, sd) for sp, dr in pairs for rg in REGIMES
             for mo in MODELS for sd in SEEDS]
    todo = [t for t in tasks
            if not os.path.exists(os.path.join(
                CACHE, f"{cell_id(*t)}.json"))]
    print(f"{len(pairs)} pairs, {len(tasks)} cells, {len(todo)} to run")
    if not todo:
        print("all cached")
        return 0
    t0 = time.time()
    done = 0
    with mp.Pool(processes=min(4, os.cpu_count() or 1),
                 initializer=_init) as pool:
        for status, _cid in pool.imap_unordered(run_one, todo, chunksize=1):
            done += 1
            if done % 20 == 0 or done == len(todo):
                el = time.time() - t0
                rate = done / el if el else 0
                eta = (len(todo) - done) / rate / 60 if rate else 0
                print(f"  {done}/{len(todo)}  {el/60:.1f} min elapsed, "
                      f"~{eta:.0f} min left", flush=True)
    print(f"done in {(time.time() - t0) / 60:.1f} min")
    return 0


if __name__ == "__main__":
    sys.exit(main())
