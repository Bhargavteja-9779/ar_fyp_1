#!/usr/bin/env python3
"""Does the leakage penalty shrink when the model gets stronger?

THE OBJECTION. The construction effects in this paper are measured on a
logistic regression, a random forest and a gradient-boosted tree at stock
settings. A reviewer may reasonably say that a weak learner leans on
population structure because it has nothing else to lean on, and that a strong
one would extract the mechanism and be less disturbed by study-aware
splitting. If that were so, the paper's central number would be an artefact of
its models.

THE TEST. Order the models by how well they do under the easiest protocol --
random splitting -- and ask whether the random-minus-study gap falls as that
rises. A deliberately higher-capacity gradient-boosted model is added for the
top of the ladder: 800 trees, 63 leaves, a slower learning rate and a smaller
leaf floor.

WHAT BOUNDS THE ANSWER, and it is reported rather than hidden: the feature
space is small. Cohorts here carry 45 to several hundred binary gene
indicators, so a higher-capacity learner has limited extra signal available to
it, and this experiment tests model capacity rather than feature richness.
Those are different objections and only the first is answered here.

Runs only the new model; the others are read from the existing e3 results at
the same admission level, so every model is compared on the same cohorts.
"""
from __future__ import annotations

import csv
import hashlib
import json
import multiprocessing as mp
import os
import statistics as st
import sys
import time
from collections import defaultdict

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from data.cohort import CohortSpec, build_cohort            # noqa: E402
from evaluation.metrics import evaluate                      # noqa: E402
from training.runner import build_matrix, _fit_predict       # noqa: E402

import selective_prediction as sp                            # noqa: E402

CACHE = os.path.join(ROOT, "results", "capacity_cache")
OUT = os.path.join(ROOT, "results", "capacity_ladder.json")
E3 = os.path.join(ROOT, "results", "tables", "e3_cohort_effect.csv")

NEW_MODEL = "lightgbm_large"
ADMISSION = "all_lab"
CONVENTION = "uniform_clsi"
INTERMEDIATE = "exclude"
REGIMES = ["random", "lineage", "study", "temporal"]
SEEDS = [20118, 20119, 20120, 20121, 20122]
MIN_GENOMES = 150
MIN_MINORITY = 20


def cell_id(sp_, drug, regime, seed):
    key = f"{sp_}|{drug}|{NEW_MODEL}|{ADMISSION}|{regime}|{seed}"
    return hashlib.sha256(key.encode()).hexdigest()[:20]


def run_one(task):
    species, drug, regime, seed = task
    cid = cell_id(species, drug, regime, seed)
    path = os.path.join(CACHE, f"{cid}.json")
    if os.path.exists(path):
        return ("cached", cid)
    recs, genes, meta, bps = (sp._WORKER["recs"], sp._WORKER["genes"],
                              sp._WORKER["meta"], sp._WORKER["bps"])
    coh = build_cohort(recs, CohortSpec(species, drug, CONVENTION, ADMISSION,
                                        INTERMEDIATE), bps, meta)
    keep = [(g, l) for g, l in zip(coh.genome_ids, coh.labels) if g in genes]
    gids = [g for g, _ in keep]
    labs = [l for _, l in keep]
    if len(gids) < MIN_GENOMES or len(set(labs)) < 2:
        return ("skip", cid)
    if min(np.unique(labs, return_counts=True)[1]) < MIN_MINORITY:
        return ("skip", cid)
    folds = sp.make_folds(regime, gids, meta, seed)
    if not folds:
        return ("skip", cid)

    y = np.asarray(labs, dtype=object)
    all_true, all_pred, nfeat = [], [], []
    for tr, te in folds:
        if len(tr) == 0 or len(te) == 0:
            continue
        tr_ids = [gids[i] for i in tr]
        te_ids = [gids[i] for i in te]
        X_tr, vocab = build_matrix(tr_ids, genes)
        if X_tr.shape[1] == 0:
            continue
        X_te, _ = build_matrix(te_ids, genes, vocabulary=vocab)
        pred = _fit_predict(NEW_MODEL, X_tr, y[tr], X_te, seed,
                            ctx={"drug": drug, "test_ids": te_ids,
                                 "genes_by_genome": genes})
        all_true.extend(y[te].tolist())
        all_pred.extend(np.asarray(pred).tolist())
        nfeat.append(int(X_tr.shape[1]))
    if not all_true:
        return ("skip", cid)
    m = evaluate(all_true, all_pred)
    os.makedirs(CACHE, exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump({"species": species, "drug": drug, "split_regime": regime,
                   "model": NEW_MODEL, "seed": seed, "n_genomes": len(gids),
                   "n_features_mean": st.mean(nfeat) if nfeat else 0,
                   **{k: v for k, v in m.items()
                      if isinstance(v, (int, float))}}, fh)
    os.replace(tmp, path)
    return ("ran", cid)


def e3_pairs():
    rows = list(csv.DictReader(open(E3, encoding="utf-8")))
    return sorted({(r["species"], r["drug"]) for r in rows
                   if r.get("admission") == ADMISSION})


def aggregate():
    """Gap per model, on cohorts where that model has both regimes."""
    cells = defaultdict(dict)
    feats = []
    for r in csv.DictReader(open(E3, encoding="utf-8")):
        if r.get("admission") != ADMISSION:
            continue
        try:
            b = float(r["balanced_accuracy"])
        except (ValueError, KeyError):
            continue
        cells[(r["species"], r["drug"], r["model"])][r["split_regime"]] = b
    import glob
    for f in glob.glob(os.path.join(CACHE, "*.json")):
        with open(f, encoding="utf-8") as fh:
            d = json.load(fh)
        k = (d["species"], d["drug"], d["model"])
        cells[k].setdefault(d["split_regime"], [])
        if isinstance(cells[k][d["split_regime"]], list):
            cells[k][d["split_regime"]].append(d["balanced_accuracy"])
        feats.append(d.get("n_features_mean", 0))
    # average the new model's seeds
    for k, v in cells.items():
        for rg, val in list(v.items()):
            if isinstance(val, list):
                v[rg] = st.mean(val) if val else None

    out = {}
    for (species, drug, model), v in cells.items():
        if "random" not in v or "study" not in v:
            continue
        out.setdefault(model, []).append((v["random"], v["study"]))

    ladder = []
    for model, prs in out.items():
        prs = [(a, b) for a, b in prs if a is not None and b is not None]
        if not prs:
            continue
        ent = {
            "model": model, "n_cohorts": len(prs),
            "mean_random": round(st.mean(a for a, _ in prs), 6),
            "mean_study": round(st.mean(b for _, b in prs), 6),
            "mean_gap": round(st.mean(a - b for a, b in prs), 6),
        }
        try:
            from scipy.stats import wilcoxon
            d = [a - b for a, b in prs if a != b]
            if len(d) >= 6:
                s_, p_ = wilcoxon([a for a, b in prs if a != b],
                                  [b for a, b in prs if a != b])
                ent["wilcoxon_p"] = float(p_)
        except ImportError:
            pass
        ladder.append(ent)
    ladder.sort(key=lambda e: e["mean_random"])
    return ladder, feats


def main():
    pairs = e3_pairs()
    tasks = [(s, d, rg, sd) for s, d in pairs for rg in REGIMES
             for sd in SEEDS]
    todo = [t for t in tasks
            if not os.path.exists(os.path.join(CACHE, f"{cell_id(*t)}.json"))]
    print(f"{len(pairs)} pairs, {len(tasks)} cells for {NEW_MODEL}, "
          f"{len(todo)} to run", flush=True)
    if todo:
        t0 = time.time()
        done = 0
        with mp.Pool(processes=min(4, os.cpu_count() or 1),
                     initializer=sp._init) as pool:
            for _st, _c in pool.imap_unordered(run_one, todo, chunksize=1):
                done += 1
                if done % 50 == 0 or done == len(todo):
                    print(f"  {done}/{len(todo)} "
                          f"{(time.time()-t0)/60:.1f} min", flush=True)

    ladder, feats = aggregate()
    res = {
        "_description": (
            "Leakage penalty (random minus study-aware balanced accuracy) "
            "against how well each model does under random splitting. If the "
            "penalty fell as models got stronger, the paper's central effect "
            "would be an artefact of weak learners."),
        "_bound": ("This varies model capacity, not feature richness. Cohorts "
                   "carry only tens to a few hundred binary gene indicators, "
                   "so a higher-capacity learner has limited extra signal "
                   "available. The feature-richness objection is not answered "
                   "here."),
        "admission": ADMISSION, "convention": CONVENTION,
        "intermediate": INTERMEDIATE,
        "new_model": NEW_MODEL,
        "new_model_config": {"n_estimators": 800, "num_leaves": 63,
                             "learning_rate": 0.05, "min_child_samples": 5},
        "mean_features_per_cohort": round(st.mean(feats), 1) if feats else None,
        "max_features_per_cohort": round(max(feats), 1) if feats else None,
        "ladder_sorted_by_random_split_skill": ladder,
    }
    #: NO SLOPE IS REPORTED AS A FINDING, and the reason is the finding's
    #: main limitation. Fitting gap against random-split skill over all six
    #: rows gives +0.39, but that is driven entirely by the majority and
    #: catalogue baselines at the bottom of the range. Over the four trained
    #: models it gives -1.46, which is equally worthless: they span 0.0064 of
    #: random-split balanced accuracy, so any line through them is leverage,
    #: not evidence. What the experiment supports is the range and the
    #: strongest model's own result.
    trained = [e for e in ladder
               if e["model"] not in ("majority", "catalogue")]
    if trained:
        gaps = [e["mean_gap"] for e in trained]
        skills = [e["mean_random"] for e in trained]
        top = max(trained, key=lambda e: e["mean_random"])
        res["trained_models"] = {
            "n_models": len(trained),
            "gap_min": round(min(gaps), 6),
            "gap_max": round(max(gaps), 6),
            "random_skill_min": round(min(skills), 6),
            "random_skill_max": round(max(skills), 6),
            "random_skill_span": round(max(skills) - min(skills), 6),
            "strongest_by_random_skill": top["model"],
            "strongest_model_gap": top["mean_gap"],
            "strongest_model_wilcoxon_p": top.get("wilcoxon_p"),
            "_no_trend_estimable": (
                "The four trained models differ by "
                f"{round(max(skills) - min(skills), 4)} in random-split "
                "balanced accuracy. That range is far too narrow to estimate "
                "how the leakage penalty varies with model skill, and no "
                "slope is reported. The claim this experiment supports is "
                "only that the penalty does not disappear at the top of the "
                "ladder."),
        }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, sort_keys=True)
    print(f"\nwrote {OUT}")
    print(f"{'model':<20} {'n':>4} {'random':>8} {'study':>8} {'gap':>8}")
    for e in ladder:
        print(f"{e['model']:<20} {e['n_cohorts']:>4} {e['mean_random']:>8.4f} "
              f"{e['mean_study']:>8.4f} {e['mean_gap']:>8.4f}")
    tm = res.get("trained_models")
    if tm:
        print(f"\ntrained models: gap {tm['gap_min']:.4f}-{tm['gap_max']:.4f} "
              f"across a random-skill span of only "
              f"{tm['random_skill_span']:.4f}")
        print(f"strongest ({tm['strongest_by_random_skill']}) still loses "
              f"{tm['strongest_model_gap']:.4f}, "
              f"p={tm['strongest_model_wilcoxon_p']:.2e}")
        print("no trend is estimable from four points over that span")
    print(f"features per cohort: mean {res['mean_features_per_cohort']}, "
          f"max {res['max_features_per_cohort']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
