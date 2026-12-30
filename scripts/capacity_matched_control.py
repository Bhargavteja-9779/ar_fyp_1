#!/usr/bin/env python3
"""Is the missing leakage penalty about causality, or just about count?

Section 3.11 reports that 13 QRDR substitutions carry no leakage penalty
where 364 accessory-genome features carry 0.168, and explains it by saying a
feature set of causal resistance determinants has nothing with which to
recognise a lineage.

That explanation has an obvious competitor which the experiment as first run
could not rule out: **13 features cannot memorise what 364 features can.**
A model with thirteen inputs has far less room to encode population
structure whatever those inputs mean, so the absence of a penalty might be a
property of the count and not of the biology.

This script separates the two. It draws feature sets of exactly thirteen
accessory genes at random from the same cohort's vocabulary and measures
their leakage penalty under identical folds, models and seeds. The draws are
capacity-matched to the QRDR set and causally meaningless.

  - If thirteen random genes still show a penalty, count alone does not
    explain the QRDR result and the causal reading survives.
  - If they show none either, the explanation in Section 3.11 is wrong and
    the right one is dimensionality.

Either answer is reportable; the point is that the paper should not assert
the first without having looked.

Only the Escherichia coli / ciprofloxacin cohort is run, because it is the
only one of the three whose class balance lets balanced accuracy mean
anything (see results/qrdr_experiment.json, cohort_class_balance).
"""
import hashlib
import json
import os
import random
import statistics as st
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import selective_prediction as sp  # noqa: E402
import qrdr_experiment as qe  # noqa: E402
from data.cohort import CohortSpec, build_cohort  # noqa: E402
from evaluation.metrics import evaluate  # noqa: E402
from training.runner import build_matrix, _fit_predict  # noqa: E402

#: One directory per cohort. Keying cells by (draw, model, regime) alone
#: pooled every cohort's cells into every cohort's aggregate once a second
#: organism was run; a per-cohort directory makes that impossible rather
#: than merely fixed.
CACHE_ROOT = os.path.join(ROOT, "results", "capmatch_cache")
OUT = os.path.join(ROOT, "results", "capacity_matched_control.json")

#: Settable with --species. The cohort is part of every cell_id, so runs
#: for different organisms share one cache without colliding, and the
#: E. coli cells computed before this was parameterised are still valid.
SPECIES, DRUG = "Escherichia coli", "ciprofloxacin"
if "--species" in sys.argv:
    SPECIES = sys.argv[sys.argv.index("--species") + 1]
CONVENTION, ADMISSION, INTERMEDIATE = qe.CONVENTION, qe.ADMISSION, qe.INTERMEDIATE
REGIMES = ["random", "study"]
MODELS = qe.MODELS
SEEDS = qe.SEEDS
N_DRAWS = 10
#: Matched to the QRDR feature count this cohort actually realises, which
#: is 13 in E. coli but fewer elsewhere: a draw of 13 would not be
#: capacity-matched in an organism whose QRDR set realises 6.
DRAW_SIZE = 13


def _qrdr_feature_count(species, drug):
    path = os.path.join(ROOT, "results", "qrdr_experiment.json")
    if not os.path.exists(path):
        return DRAW_SIZE
    with open(path, encoding="utf-8") as fh:
        qr = json.load(fh)
    if species == "Escherichia coli":
        n = (qr.get("headline", {}).get("escherichia_coli_ciprofloxacin")
             or {}).get("qrdr_n_features")
    else:
        n = ((qr.get("cross_cohort_replication", {}).get("per_cohort", {})
              .get(f"{species}|{drug}") or {}).get("qrdr") or {}
             ).get("n_features")
    return int(round(n)) if n else DRAW_SIZE


DRAW_SIZE = _qrdr_feature_count(SPECIES, DRUG)
CACHE = os.path.join(CACHE_ROOT,
                     SPECIES.lower().replace(" ", "_") + "_" + DRUG)
#: build_matrix drops anything rarer than this, so drawing from rarer genes
#: would silently produce feature sets smaller than DRAW_SIZE.
MIN_COUNT = 5

_DRAWS = {}


def cohort_ids(recs, genes, meta, bps):
    coh = build_cohort(recs, CohortSpec(SPECIES, DRUG, CONVENTION, ADMISSION,
                                        INTERMEDIATE), bps, meta)
    keep = [(g, l) for g, l in zip(coh.genome_ids, coh.labels) if g in genes]
    return [g for g, _ in keep], np.asarray([l for _, l in keep], dtype=object)


def eligible_genes(gids, genes):
    counts = {}
    for g in gids:
        for name in set(genes.get(g, [])):
            counts[name] = counts.get(name, 0) + 1
    return sorted(n for n, c in counts.items() if c >= MIN_COUNT)


def build_draws(pool):
    """Fixed, reproducible gene sets. One set per draw, shared across every
    regime, model and seed, so a draw is a feature set and not a per-fold
    resample."""
    draws = {}
    for k in range(N_DRAWS):
        rng = random.Random(90000 + k)
        draws[k] = sorted(rng.sample(pool, min(DRAW_SIZE, len(pool))))
    return draws


def features_for_draw(k, genes):
    want = set(_DRAWS[k])
    return {gid: [n for n in gl if n in want] for gid, gl in genes.items()}


def cell_id(k, model, regime, seed):
    key = (f"capmatch|{SPECIES}|{DRUG}|n{DRAW_SIZE}|{k}"
           f"|{model}|{regime}|{seed}")
    return hashlib.sha256(key.encode()).hexdigest()[:20]


def _init():
    sp._init()
    global _DRAWS
    recs, genes, meta, bps = (sp._WORKER["recs"], sp._WORKER["genes"],
                              sp._WORKER["meta"], sp._WORKER["bps"])
    gids, _ = cohort_ids(recs, genes, meta, bps)
    pool = eligible_genes(gids, genes)
    if len(pool) < DRAW_SIZE:
        raise SystemExit(
            f"only {len(pool)} genes clear the min_count of {MIN_COUNT}; "
            "a capacity-matched draw is not possible")
    _DRAWS = build_draws(pool)


def run_one(task):
    k, model, regime, seed = task
    path = os.path.join(CACHE, f"{cell_id(*task)}.json")
    if os.path.exists(path):
        return "cached"
    recs, genes, meta, bps = (sp._WORKER["recs"], sp._WORKER["genes"],
                              sp._WORKER["meta"], sp._WORKER["bps"])
    gids, y = cohort_ids(recs, genes, meta, bps)
    folds = sp.make_folds(regime, gids, meta, seed)
    if not folds:
        return "skip"
    feats = features_for_draw(k, genes)
    truth, pred, nfeat = [], [], []
    for tr, te in folds:
        if len(tr) == 0 or len(te) == 0:
            continue
        X, vocab = build_matrix([gids[i] for i in tr], feats)
        if X.shape[1] == 0:
            continue
        Xt, _ = build_matrix([gids[i] for i in te], feats, vocabulary=vocab)
        p = _fit_predict(model, X, y[tr], Xt, seed,
                         ctx={"drug": DRUG, "test_ids": [gids[i] for i in te],
                              "genes_by_genome": feats})
        truth.extend(y[te].tolist())
        pred.extend(np.asarray(p).tolist())
        nfeat.append(int(X.shape[1]))
    if not truth:
        return "skip"
    m = evaluate(truth, pred)
    os.makedirs(CACHE, exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump({"cohort": f"{SPECIES}|{DRUG}",
                   "draw": k, "model": model, "split_regime": regime,
                   "seed": seed, "genes": _DRAWS[k],
                   "n_features": st.mean(nfeat) if nfeat else 0,
                   **{kk: v for kk, v in m.items()
                      if isinstance(v, (int, float))}}, fh)
    os.replace(tmp, path)
    return "ran"


def aggregate():
    cells = []
    want = f"{SPECIES}|{DRUG}"
    if not os.path.isdir(CACHE):
        return [], [], [], [], {}, 0
    for fn in os.listdir(CACHE):
        if fn.endswith(".json"):
            with open(os.path.join(CACHE, fn), encoding="utf-8") as fh:
                c = json.load(fh)
            #: A cell written before the cohort was recorded cannot be
            #: shown to belong here, so it is recomputed rather than
            #: trusted.
            if c.get("cohort") == want:
                cells.append(c)
    by = {}
    for c in cells:
        by.setdefault((c["draw"], c["model"], c["split_regime"]), []).append(c)
    #: One penalty per draw-model, averaged over seeds, so the unit of
    #: analysis matches Section 3.11's (a cohort-model) as closely as a
    #: single cohort allows.
    pens, rands, studies, nf = [], [], [], []
    per_draw = {}
    for k in range(N_DRAWS):
        dp = []
        for model in MODELS:
            r = by.get((k, model, "random"), [])
            s = by.get((k, model, "study"), [])
            if not (r and s):
                continue
            rb = st.mean(x["balanced_accuracy"] for x in r)
            sb = st.mean(x["balanced_accuracy"] for x in s)
            pens.append(rb - sb)
            rands.append(rb)
            studies.append(sb)
            dp.append(rb - sb)
            nf.append(st.mean(x["n_features"] for x in r))
        if dp:
            per_draw[k] = {"mean_penalty": round(st.mean(dp), 6),
                           "genes": _DRAWS.get(k, [])}
    return pens, rands, studies, nf, per_draw, len(cells)


def main():
    os.makedirs(CACHE, exist_ok=True)
    _init()
    tasks = [(k, m, rg, sd) for k in range(N_DRAWS) for m in MODELS
             for rg in REGIMES for sd in SEEDS]
    ran = 0
    for i, t in enumerate(tasks, 1):
        if run_one(t) == "ran":
            ran += 1
        if i % 80 == 0:
            print(f"  {i}/{len(tasks)} cells", flush=True)
    pens, rands, studies, nf, per_draw, ncells = aggregate()
    if not pens:
        raise SystemExit("no cells aggregated")

    qr = json.load(open(os.path.join(ROOT, "results",
                                     "qrdr_experiment.json")))
    if SPECIES == "Escherichia coli":
        h = qr["headline"]["escherichia_coli_ciprofloxacin"]
    else:
        rep = qr["cross_cohort_replication"]["per_cohort"][
            f"{SPECIES}|{DRUG}"]
        h = {
            "qrdr_random_bacc": rep["qrdr"]["random_bacc"],
            "qrdr_study_bacc": rep["qrdr"]["study_bacc"],
            "qrdr_gap": rep["qrdr"]["gap"],
            "qrdr_n_features": rep["qrdr"].get("n_features"),
            "genes_random_bacc": rep["genes"]["random_bacc"],
            "genes_study_bacc": rep["genes"]["study_bacc"],
            "genes_gap": rep["genes"]["gap"],
            "genes_n_features": rep["genes"].get("n_features"),
        }

    try:
        from scipy.stats import wilcoxon
        p = float(wilcoxon(pens).pvalue) if len(pens) >= 6 else None
    except Exception:
        p = None

    mean_pen = st.mean(pens)
    #: The comparison the section turns on: does a capacity-matched but
    #: causally meaningless feature set behave like QRDR, or like the full
    #: gene set?
    CHANCE = 0.52
    if max(st.mean(rands), st.mean(studies)) < CHANCE:
        verdict = "control_degenerate_draws_at_chance"
    elif mean_pen > 0.02:
        verdict = "count_does_not_explain_it"
    else:
        verdict = "capacity_explains_it"
    out = {
        "_question": (
            "Does a feature set of 13 randomly chosen accessory genes show "
            "the leakage penalty that 13 QRDR substitutions do not? If it "
            "does, the absence of a penalty for QRDR is not explained by "
            "having only 13 features."),
        "cohort": f"{SPECIES}|{DRUG}",
        "n_draws": N_DRAWS, "draw_size": DRAW_SIZE,
        "n_cells": ncells,
        "n_draw_models": len(pens),
        "random_13_genes": {
            "mean_random_bacc": round(st.mean(rands), 6),
            "mean_study_bacc": round(st.mean(studies), 6),
            "mean_leakage_penalty": round(mean_pen, 6),
            "min_penalty": round(min(pens), 6),
            "max_penalty": round(max(pens), 6),
            "n_draw_models_with_positive_penalty":
                sum(1 for x in pens if x > 0),
            "wilcoxon_p": p,
            "mean_n_features": round(st.mean(nf), 2),
        },
        "qrdr_13_features": {
            "mean_random_bacc": h["qrdr_random_bacc"],
            "mean_study_bacc": h["qrdr_study_bacc"],
            "leakage_penalty": h["qrdr_gap"],
            "n_features": h["qrdr_n_features"],
        },
        "full_gene_set": {
            "mean_random_bacc": h["genes_random_bacc"],
            "mean_study_bacc": h["genes_study_bacc"],
            "leakage_penalty": h["genes_gap"],
            "n_features": h["genes_n_features"],
        },
        #: The same quantities at the precision the manuscript quotes.
        #: Rounding to four places can carry a digit that does not appear in
        #: the six-place value (0.149158 -> 0.1492), and the number checker
        #: matches text, so without this the manuscript would quote a figure
        #: that is correct but not present in any results file.
        "_as_reported_4dp": {
            "random_13_penalty": round(mean_pen, 4),
            "random_13_random_bacc": round(st.mean(rands), 4),
            "random_13_study_bacc": round(st.mean(studies), 4),
            "random_13_min_penalty": round(min(pens), 4),
            "random_13_max_penalty": round(max(pens), 4),
        },
        "verdict": verdict,
        "_verdict_meanings": {
            "count_does_not_explain_it": (
                "The matched but meaningless draws carry a leakage penalty, "
                "so a feature set of this size can encode the laboratory "
                "and the QRDR set's behaviour is not explained by its "
                "size."),
            "capacity_explains_it": (
                "The draws rise above chance yet carry no penalty, so a "
                "set of this size cannot encode the laboratory and the "
                "QRDR result needs no further explanation."),
            "control_degenerate_draws_at_chance": (
                "The draws sit at chance under both regimes, so they "
                "cannot exhibit a penalty whatever they encode. The "
                "control does not discriminate here and supports neither "
                "reading."),
        }[verdict],
        "mean_random_bacc_vs_chance": round(st.mean(rands) - 0.5, 6),
        "per_draw": per_draw,
        "_what_this_cannot_do": (
            "It cannot show that QRDR features are the only feature set "
            "without a penalty, and it does not test any cohort but this "
            "one. It separates two explanations of one result; it does not "
            "establish that result's generality."),
    }
    #: One file for every cohort. The top-level keys stay as E. coli's, so
    #: the references already written against this file keep resolving, and
    #: by_cohort carries the rest.
    merged = {}
    if os.path.exists(OUT):
        with open(OUT, encoding="utf-8") as fh:
            merged = json.load(fh)
    by = merged.get("by_cohort") or {}
    by[f"{SPECIES}|{DRUG}"] = out
    if SPECIES == "Escherichia coli":
        merged.update(out)
    merged["by_cohort"] = by
    merged["cohorts_run"] = sorted(by)
    cross = {}
    for key, rec in by.items():
        cross[key] = {
            "random_13_penalty": rec["random_13_genes"][
                "mean_leakage_penalty"],
            "qrdr_penalty": rec["qrdr_13_features"]["leakage_penalty"],
            "full_genes_penalty": rec["full_gene_set"]["leakage_penalty"],
            "verdict": rec["verdict"],
        }
    merged["cross_cohort_summary"] = {
        "_description": (
            "Whether a capacity-matched but causally meaningless feature "
            "set carries the leakage penalty, in every cohort the "
            "mutation comparison runs in. Where the random draws and the "
            "mutations both carry it, the organism's resistance is "
            "clonally distributed and no feature set separates mechanism "
            "from population structure."),
        "per_cohort": cross,
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(merged, fh, indent=1, sort_keys=True)
    print(f"wrote {OUT} ({SPECIES})")
    print(f"\n13 random accessory genes, {len(pens)} draw-models:")
    print(f"  random {st.mean(rands):.4f}  study {st.mean(studies):.4f}"
          f"  penalty {mean_pen:+.4f}  (p={p})")
    print(f"  positive in {sum(1 for x in pens if x > 0)}/{len(pens)}"
          f"  range {min(pens):+.4f} to {max(pens):+.4f}")
    print(f"\n13 QRDR substitutions: penalty {h['qrdr_gap']:+.4f}")
    print(f"{h['genes_n_features']:.0f} accessory genes: "
          f"penalty {h['genes_gap']:+.4f}")
    print(f"\nverdict: {verdict}")


if __name__ == "__main__":
    main()
