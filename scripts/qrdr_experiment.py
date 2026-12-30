#!/usr/bin/env python3
"""Does a mutation-aware feature set change the conclusions?

THE OPEN QUESTION. Section 3.10 shows the splitting penalty survives a
higher-capacity model, and says plainly what that does not establish: the
experiment varies model capacity, not feature richness, and with a couple of
hundred binary gene indicators per cohort the representation is the binding
constraint. Fluoroquinolone resistance is the sharpest case, because it is
conferred mainly by point mutations in the QRDR of gyrA and parC that a
gene presence/absence catalogue cannot express at all.

THE TEST. On the three qualifying ciprofloxacin cohorts, run the same models
under the same four splitting protocols with three feature sets:

  genes       the project's standard AMR gene presence/absence
  qrdr        the QRDR substitutions alone (4-10 binary features)
  genes+qrdr  both

Two questions, and they are independent. Does absolute performance rise when
the dominant mechanism becomes representable -- i.e. was the pessimism of the
main results a feature-set artefact? And does the leakage penalty survive the
better representation -- i.e. is the paper's central effect a feature-set
artefact?

A reader should note which answer would embarrass this project. If the
penalty vanished with better features, Section 3.10's caveat would have been
the right one to worry about and the headline claim would need qualifying.
That outcome is reported if it occurs.
"""
from __future__ import annotations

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

CALLS = os.path.join(ROOT, "data", "interim", "qrdr_calls.jsonl")
CACHE = os.path.join(ROOT, "results", "qrdr_cache")
OUT = os.path.join(ROOT, "results", "qrdr_experiment.json")

PAIRS = [("Escherichia coli", "ciprofloxacin"),
         ("Klebsiella pneumoniae", "ciprofloxacin"),
         ("Salmonella enterica", "ciprofloxacin"),
         ("Neisseria gonorrhoeae", "ciprofloxacin"),
         ("Staphylococcus aureus", "ciprofloxacin"),
         ("Pseudomonas aeruginosa", "ciprofloxacin")]
#: Residue calls for the species whose wild-type residues differ from
#: E. coli's live in their own files, written by the same script with
#: --species. The anchor fixes the codon, so each landed on that
#: organism's published QRDR positions: 91/95 and 87/91 in
#: N. gonorrhoeae, 84/88 and 80/84 in S. aureus, 83/87 and 87/91 in
#: P. aeruginosa.
CALLS_EXTRA = os.path.join(ROOT, "data", "interim", "qrdr_multi")
REGIMES = ["random", "lineage", "study", "temporal"]
MODELS = ["logreg_elasticnet", "random_forest", "lightgbm", "lightgbm_large"]
FEATURE_SETS = ["genes", "qrdr", "genes_qrdr"]
SEEDS = [20118, 20119, 20120, 20121, 20122]
ADMISSION, CONVENTION, INTERMEDIATE = "all_lab", "uniform_clsi", "exclude"
MIN_MINORITY = 20

_QRDR: dict[str, list[str]] = {}


def _call_files():
    paths = [CALLS]
    if os.path.isdir(CALLS_EXTRA):
        paths += sorted(os.path.join(CALLS_EXTRA, f)
                        for f in os.listdir(CALLS_EXTRA)
                        if f.endswith("_calls.jsonl"))
    return paths


def load_qrdr():
    out = {}
    lines = []
    for path in _call_files():
        with open(path, encoding="utf-8") as fh:
            lines.extend(fh.readlines())
    if True:
        fh = lines
        for line in fh:
            d = json.loads(line)
            toks = [f"QRDR:{s}" for s in d["subs"]]
            #: An explicit wild-type token, so "called and unmutated" is
            #: distinguishable from "not called at all". Without it a genome
            #: the archive could not resolve looks identical to a fully
            #: susceptible one, which is the same silent-absence trap this
            #: project's second paper is about.
            for gene in ("gyrA", "parC"):
                c = d["called"].get(gene)
                if c is None:
                    toks.append(f"QRDR:{gene}_uncalled")
                elif not any(s.startswith(gene) for s in d["subs"]):
                    toks.append(f"QRDR:{gene}_wildtype")
            out[d["genome_id"]] = toks
    return out


def _init():
    sp._init()
    global _QRDR
    _QRDR = load_qrdr()


def features_for(feature_set, genes_by_genome):
    """Return a genes-like mapping for build_matrix."""
    if feature_set == "genes":
        return genes_by_genome
    merged = {}
    for gid, gl in genes_by_genome.items():
        q = _QRDR.get(gid, [])
        merged[gid] = list(q) if feature_set == "qrdr" else list(gl) + list(q)
    return merged


def cell_id(species, drug, fs, model, regime, seed):
    key = f"{species}|{drug}|{fs}|{model}|{regime}|{seed}"
    return hashlib.sha256(key.encode()).hexdigest()[:20]


def run_one(task):
    species, drug, fs, model, regime, seed = task
    cid = cell_id(*task)
    path = os.path.join(CACHE, f"{cid}.json")
    if os.path.exists(path):
        return "cached"
    recs, genes, meta, bps = (sp._WORKER["recs"], sp._WORKER["genes"],
                              sp._WORKER["meta"], sp._WORKER["bps"])
    coh = build_cohort(recs, CohortSpec(species, drug, CONVENTION, ADMISSION,
                                        INTERMEDIATE), bps, meta)
    keep = [(g, l) for g, l in zip(coh.genome_ids, coh.labels) if g in genes]
    gids = [g for g, _ in keep]
    y = np.asarray([l for _, l in keep], dtype=object)
    if len(gids) < 150 or len(set(y.tolist())) < 2:
        return "skip"
    if min(np.unique(y, return_counts=True)[1]) < MIN_MINORITY:
        return "skip"
    folds = sp.make_folds(regime, gids, meta, seed)
    if not folds:
        return "skip"

    feats = features_for(fs, genes)
    truth, pred, nfeat = [], [], []
    for tr, te in folds:
        if len(tr) == 0 or len(te) == 0:
            continue
        X, vocab = build_matrix([gids[i] for i in tr], feats)
        if X.shape[1] == 0:
            continue
        Xt, _ = build_matrix([gids[i] for i in te], feats, vocabulary=vocab)
        p = _fit_predict(model, X, y[tr], Xt, seed,
                         ctx={"drug": drug, "test_ids": [gids[i] for i in te],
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
        json.dump({"species": species, "drug": drug, "feature_set": fs,
                   "model": model, "split_regime": regime, "seed": seed,
                   "n_genomes": len(gids),
                   "n_features": st.mean(nfeat) if nfeat else 0,
                   **{k: v for k, v in m.items()
                      if isinstance(v, (int, float))}}, fh)
    os.replace(tmp, path)
    return "ran"


def aggregate():
    import glob
    cells = defaultdict(list)
    for f in glob.glob(os.path.join(CACHE, "*.json")):
        with open(f, encoding="utf-8") as fh:
            d = json.load(fh)
        cells[(d["species"], d["drug"], d["feature_set"], d["model"],
               d["split_regime"])].append(d)

    mean = {}
    for k, v in cells.items():
        mean[k] = {
            "balanced_accuracy": st.mean(d["balanced_accuracy"] for d in v),
            "very_major_error": st.mean(d["very_major_error"] for d in v),
            #: Major error is recorded because without it a very major error
            #: near zero is unreadable. In a cohort that is 98.6% resistant a
            #: model calling everything resistant scores VME 0.00 and ME 1.00,
            #: and reporting only the first would be a lie by omission.
            "major_error": st.mean(d["major_error"] for d in v),
            "n_features": st.mean(d["n_features"] for d in v),
            "n_genomes": v[0]["n_genomes"], "n_seeds": len(v),
        }

    def paired(fs_a, fs_b, regime):
        """fs_b minus fs_a, over cohort-models present in both."""
        out = []
        for (sp_, dr, fs, mdl, rg), m in mean.items():
            if fs != fs_a or rg != regime:
                continue
            other = mean.get((sp_, dr, fs_b, mdl, rg))
            if other:
                out.append((f"{sp_}|{dr}|{mdl}",
                            m["balanced_accuracy"],
                            other["balanced_accuracy"]))
        return out

    def wilcox(prs):
        try:
            from scipy.stats import wilcoxon
            d = [(a, b) for a, b in prs if a != b]
            if len(d) >= 6:
                return float(wilcoxon([a for a, _ in d],
                                      [b for _, b in d])[1])
        except ImportError:
            pass
        return None

    res = {}
    for regime in REGIMES:
        prs = paired("genes", "genes_qrdr", regime)
        vals = [(a, b) for _, a, b in prs]
        if not vals:
            continue
        res[regime] = {
            "n_cohort_models": len(vals),
            "mean_genes": round(st.mean(a for a, _ in vals), 6),
            "mean_genes_qrdr": round(st.mean(b for _, b in vals), 6),
            "mean_gain": round(st.mean(b - a for a, b in vals), 6),
            "n_improved": sum(1 for a, b in vals if b > a),
            "wilcoxon_p": wilcox(vals),
        }

    # the leakage gap under each feature set
    gaps = {}
    for fs in FEATURE_SETS:
        prs = []
        for (sp_, dr, f, mdl, rg), m in mean.items():
            if f != fs or rg != "random":
                continue
            other = mean.get((sp_, dr, fs, mdl, "study"))
            if other:
                prs.append((m["balanced_accuracy"],
                            other["balanced_accuracy"]))
        if prs:
            gaps[fs] = {
                "n_cohort_models": len(prs),
                "mean_random": round(st.mean(a for a, _ in prs), 6),
                "mean_study": round(st.mean(b for _, b in prs), 6),
                "mean_gap": round(st.mean(a - b for a, b in prs), 6),
                "wilcoxon_p": wilcox(prs),
            }

    per_cohort = {}
    for (sp_, dr, fs, mdl, rg), m in sorted(mean.items()):
        per_cohort.setdefault(f"{sp_}|{dr}", {}).setdefault(
            rg, {}).setdefault(fs, {})[mdl] = {
                "balanced_accuracy": round(m["balanced_accuracy"], 6),
                "very_major_error": round(m["very_major_error"], 6),
                "major_error": round(m["major_error"], 6),
                "n_features": round(m["n_features"], 1),
                "n_genomes": m["n_genomes"]}
    return res, gaps, per_cohort, len(cells)


def main():
    tasks = [(s, d, fs, mdl, rg, sd)
             for s, d in PAIRS for fs in FEATURE_SETS for mdl in MODELS
             for rg in REGIMES for sd in SEEDS]
    todo = [t for t in tasks
            if not os.path.exists(os.path.join(CACHE, f"{cell_id(*t)}.json"))]
    print(f"{len(tasks)} cells, {len(todo)} to run", flush=True)
    if todo:
        t0, done = time.time(), 0
        with mp.Pool(processes=min(4, os.cpu_count() or 1),
                     initializer=_init) as pool:
            for _ in pool.imap_unordered(run_one, todo, chunksize=1):
                done += 1
                if done % 60 == 0 or done == len(todo):
                    print(f"  {done}/{len(todo)} "
                          f"{(time.time()-t0)/60:.1f} min", flush=True)

    gain, gaps, per_cohort, ncells = aggregate()

    #: Class balance per cohort, so a reader can see at once which of the
    #: three can carry the comparison. Two cannot.
    _init()
    from data.cohort import CohortSpec as _CS, build_cohort as _bc
    recs, genes, meta, bps = (sp._WORKER["recs"], sp._WORKER["genes"],
                              sp._WORKER["meta"], sp._WORKER["bps"])
    balance = {}
    for species, drug in PAIRS:
        coh = _bc(recs, _CS(species, drug, CONVENTION, ADMISSION,
                            INTERMEDIATE), bps, meta)
        labs = [l for g, l in zip(coh.genome_ids, coh.labels) if g in genes]
        n = len(labs)
        nr = sum(1 for l in labs if l == "R")
        balance[f"{species}|{drug}"] = {
            "n": n, "n_resistant": nr,
            "fraction_resistant": round(nr / n, 4) if n else None,
            "usable_for_this_comparison": bool(n and 0.1 <= nr / n <= 0.9),
        }

    def _pick(coh, regime, fs, key):
        return per_cohort[coh][regime][fs]

    ec = "Escherichia coli|ciprofloxacin"
    headline = {
        "_note": ("Every figure the manuscript quotes for this experiment is "
                  "emitted here, so none is computed by hand."),
        "informative_cohorts": [k for k, v in balance.items()
                                if v["usable_for_this_comparison"]],
        "n_cohorts_too_imbalanced": sum(
            1 for v in balance.values()
            if not v["usable_for_this_comparison"]),
    }
    if ec in per_cohort:
        g_r = _pick(ec, "random", "genes", 0)
        g_s = _pick(ec, "study", "genes", 0)
        q_r = _pick(ec, "random", "qrdr", 0)
        q_s = _pick(ec, "study", "qrdr", 0)
        b_s = _pick(ec, "study", "genes_qrdr", 0)
        mean_of = lambda d, k: round(st.mean(v[k] for v in d.values()), 6)
        headline["escherichia_coli_ciprofloxacin"] = {
            "n_genomes": balance[ec]["n"],
            "fraction_resistant": balance[ec]["fraction_resistant"],
            "genes_random_bacc": mean_of(g_r, "balanced_accuracy"),
            "genes_study_bacc": mean_of(g_s, "balanced_accuracy"),
            "genes_gap": round(mean_of(g_r, "balanced_accuracy")
                               - mean_of(g_s, "balanced_accuracy"), 6),
            "qrdr_random_bacc": mean_of(q_r, "balanced_accuracy"),
            "qrdr_study_bacc": mean_of(q_s, "balanced_accuracy"),
            "qrdr_gap": round(mean_of(q_r, "balanced_accuracy")
                              - mean_of(q_s, "balanced_accuracy"), 6),
            "qrdr_n_features": round(st.mean(v["n_features"]
                                             for v in q_r.values()), 1),
            "genes_n_features": round(st.mean(v["n_features"]
                                              for v in g_r.values()), 1),
            "genes_study_vme": mean_of(g_s, "very_major_error"),
            "qrdr_study_vme": mean_of(q_s, "very_major_error"),
            "genes_qrdr_study_vme": mean_of(b_s, "very_major_error"),
            "genes_qrdr_study_bacc": mean_of(b_s, "balanced_accuracy"),
            "genes_qrdr_random_bacc": mean_of(
                _pick(ec, "random", "genes_qrdr", 0), "balanced_accuracy"),
            "genes_qrdr_gap": round(
                mean_of(_pick(ec, "random", "genes_qrdr", 0),
                        "balanced_accuracy")
                - mean_of(b_s, "balanced_accuracy"), 6),
            "genes_qrdr_n_features": round(st.mean(
                v["n_features"]
                for v in _pick(ec, "random", "genes_qrdr", 0).values()), 1),
            "genes_qrdr_study_best_vme": round(
                min(v["very_major_error"] for v in b_s.values()), 6),
            "genes_qrdr_study_best_vme_model": min(
                b_s.items(), key=lambda kv: kv[1]["very_major_error"])[0],
        }
    #: The pooled gap mixes cohorts the paper itself calls uninformative:
    #: at 98.6% and 3.8% resistant, balanced accuracy on K. pneumoniae and
    #: S. enterica says little. This block restricts to the cohorts whose
    #: class balance can carry the comparison, and reports each one, because
    #: the effect turns out not to be uniform across them.
    usable = [k for k, v in balance.items()
              if v.get("usable_for_this_comparison")]
    replication = {}
    deltas = []
    for key in sorted(usable):
        v = per_cohort.get(key, {})
        row = {}
        for fs in FEATURE_SETS:
            r = v.get("random", {}).get(fs, {})
            t = v.get("study", {}).get(fs, {})
            if not (r and t):
                continue
            shared = sorted(set(r) & set(t))
            if not shared:
                continue
            row[fs] = {
                "random_bacc": round(st.mean(
                    r[m]["balanced_accuracy"] for m in shared), 6),
                "study_bacc": round(st.mean(
                    t[m]["balanced_accuracy"] for m in shared), 6),
                "gap": round(st.mean(r[m]["balanced_accuracy"]
                                     - t[m]["balanced_accuracy"]
                                     for m in shared), 6),
                "n_models": len(shared),
                "n_features": round(st.mean(
                    r[m]["n_features"] for m in shared), 1),
                "study_vme": round(st.mean(
                    t[m]["very_major_error"] for m in shared), 6),
                "random_vme": round(st.mean(
                    r[m]["very_major_error"] for m in shared), 6),
            }
        if "genes" in row and "qrdr" in row:
            d = row["genes"]["gap"] - row["qrdr"]["gap"]
            row["gap_reduction_genes_to_qrdr"] = round(d, 6)
            row["penalty_removed"] = bool(row["qrdr"]["gap"] < 0.01)
            deltas.append(d)
        row["n_genomes"] = balance[key]["n"]
        row["fraction_resistant"] = balance[key]["fraction_resistant"]
        row["_as_reported"] = {
            "pct_resistant": round(
                balance[key]["fraction_resistant"] * 100, 1),
            "gap_reduction_4dp": (
                round(row["gap_reduction_genes_to_qrdr"], 4)
                if "gap_reduction_genes_to_qrdr" in row else None),
            "study_vme_4dp": {
                fs: round(row[fs]["study_vme"], 4)
                for fs in ("genes", "qrdr", "genes_qrdr")
                if fs in row and "study_vme" in row[fs]},
        }
        replication[key] = row
    n_removed = sum(1 for v in replication.values()
                    if v.get("penalty_removed"))
    n_reduced = sum(1 for v in replication.values()
                    if v.get("gap_reduction_genes_to_qrdr", 0) > 0)
    cross = {
        "_description": (
            "The mutation-feature result across every cohort whose class "
            "balance can carry it. It does not replicate uniformly, and "
            "the exception is reported with the rest."),
        "n_usable_cohorts": len(replication),
        "n_cohorts_penalty_removed": n_removed,
        "n_cohorts_penalty_reduced": n_reduced,
        "mean_gap_reduction": round(st.mean(deltas), 6) if deltas else None,
        "per_cohort": replication,
    }

    out = {
        "_description": (
            "Do mutation-aware features change the conclusions? Three "
            "feature sets on the six ciprofloxacin cohorts, "
            "where resistance is largely conferred by QRDR point mutations "
            "that gene presence/absence cannot express."),
        "_what_is_not_covered": (
            "gyrB and parE carry their own QRDRs and are not included; nor "
            "are efflux-mediated or plasmid-mediated quinolone resistance. "
            "This is a mutation-aware feature set for the dominant "
            "mechanism, not a complete one."),
        "cohorts": [f"{a}|{b}" for a, b in PAIRS],
        "feature_sets": FEATURE_SETS, "models": MODELS, "seeds": SEEDS,
        "n_cells": ncells,
        "gain_from_adding_qrdr_by_regime": gain,
        "leakage_gap_by_feature_set": gaps,
        "cohort_class_balance": balance,
        "cross_cohort_replication": cross,
        "headline": headline,
        "per_cohort": per_cohort,
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    print(f"\nwrote {OUT}\n")
    print("Adding QRDR features, by split regime:")
    for rg in REGIMES:
        g = gain.get(rg)
        if g:
            print(f"  {rg:<9} {g['mean_genes']:.4f} -> "
                  f"{g['mean_genes_qrdr']:.4f}  "
                  f"gain {g['mean_gain']:+.4f}  "
                  f"({g['n_improved']}/{g['n_cohort_models']} improved, "
                  f"p={g['wilcoxon_p']})")
    print("\nLeakage gap (random minus study) under each feature set:")
    for fs in FEATURE_SETS:
        g = gaps.get(fs)
        if g:
            print(f"  {fs:<11} random {g['mean_random']:.4f}  study "
                  f"{g['mean_study']:.4f}  gap {g['mean_gap']:.4f}  "
                  f"p={g['wilcoxon_p']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
