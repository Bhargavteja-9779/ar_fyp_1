#!/usr/bin/env python3
"""Export real isolates so the dashboard can demonstrate the pipeline live.

Every case is a REAL genome from the public archive, with its real detected
resistance genes, the model's real out-of-fold probability, and the real
laboratory result. Nothing is synthesised.

Cases come from the STUDY-AWARE regime, the leakage-controlled one, so the
demonstration shows the honest operating behaviour rather than the flattering
one.

TWO KINDS OF CASE, AND THE REASON FOR THE SPLIT. An earlier version of this
export took the worst failure from every cohort, which made 14 of its 41
released isolates very major errors -- a 34% error rate, misrepresenting the
system as badly in the pessimistic direction as a success-only reel does in the
optimistic one. The cases are therefore split:

  sampled = true    a uniform random draw from the real pooled out-of-fold
      predictions. The browser's running tally counts only these, so what a
      viewer counts converges on the real released error rate rather than on a
      curated one.

  sampled = false   real very major errors, located deliberately so that a
      viewer can ask to see one. They are flagged, excluded from the tally, and
      the dashboard states that they were sought out rather than encountered.
"""
from __future__ import annotations

import glob
import json
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = os.path.join(ROOT, "results", "selective_cache")
GENES = os.path.join(ROOT, "data/interim/features_amr_genes.jsonl")
META = os.path.join(ROOT, "data/interim/genome_metadata.jsonl")
CURVES = os.path.join(ROOT, "results", "selective_prediction.json")
OUT = os.path.join(ROOT, "results", "demo_cases.json")

REGIME = "study"
MODEL = "logreg_elasticnet"
SEED = 20118
N_SAMPLED = 80
N_FAILURES = 10
MAX_GENES_SHOWN = 14
RNG_SEED = 20118


def load_jsonl(path, key="genome_id"):
    rows = {}
    if not os.path.exists(path):
        return rows
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            rows[d[key]] = d
    return rows


def operating_threshold():
    """The threshold the paper's own analysis arrived at, not one chosen here."""
    if not os.path.exists(CURVES):
        return None
    with open(CURVES, encoding="utf-8") as fh:
        sp = json.load(fh)
    cand = []
    for r in sp.get("per_cohort", []):
        if r.get("split_regime") != REGIME or r.get("model") != MODEL:
            continue
        h = (r.get("operating_points", {}).get("0.03") or {}).get("held_out")
        if h and h.get("median_threshold") is not None:
            cand.append(h["median_threshold"])
    if not cand:
        return None
    cand.sort()
    return cand[len(cand) // 2]


def _shuffled(cases, rng):
    """Random order within the sample; deliberate failures last."""
    samp = [c for c in cases if c["sampled"]]
    fail = [c for c in cases if not c["sampled"]]
    rng.shuffle(samp)
    return samp + fail


def main():
    genes = load_jsonl(GENES)
    meta = load_jsonl(META)

    cells = []
    for f in glob.glob(os.path.join(CACHE, "*.json")):
        try:
            with open(f, encoding="utf-8") as fh:
                c = json.load(fh)
        except (OSError, json.JSONDecodeError):
            continue
        if (c.get("split_regime") == REGIME and c.get("model") == MODEL
                and c.get("seed") == SEED and c.get("genome_ids")):
            cells.append(c)
    if not cells:
        print("no matching cached cells; run selective_prediction.py first")
        return 1

    thr = operating_threshold()

    #: Pool every out-of-fold prediction of this regime and model, then draw at
    #: random. Sampling per cohort would over-represent small cohorts and
    #: quietly change the release rate the tally converges on. Keyed by genome
    #: AND antibiotic, because one genome can be tested against several drugs.
    by_key = {}
    for c in cells:
        for gid, truth, pr in zip(c["genome_ids"], c["truth"], c["prob_r"]):
            by_key.setdefault((gid, c["drug"]),
                              (gid, c["species"], c["drug"], truth, float(pr)))
    uniq = sorted(by_key.values())

    rng = random.Random(RNG_SEED)
    sampled = rng.sample(uniq, min(N_SAMPLED, len(uniq)))
    chosen = {(r[0], r[2]) for r in sampled}

    failures = []
    if thr is not None:
        cand = [r for r in uniq if r[3] == "R" and r[4] <= thr
                and (r[0], r[2]) not in chosen]
        cand.sort(key=lambda r: r[4])
        failures = cand[:N_FAILURES]

    def make(rec, is_sampled):
        gid, sp, drug, truth, pr = rec
        g = sorted(set((genes.get(gid) or {}).get("genes", [])))
        m = meta.get(gid, {})
        return {
            "genome_id": gid, "species": sp, "drug": drug,
            "prob_r": round(pr, 4), "truth": truth, "sampled": is_sampled,
            "n_genes": len(g), "genes": g[:MAX_GENES_SHOWN],
            "genes_truncated": max(0, len(g) - MAX_GENES_SHOWN),
            "year": m.get("collection_year"),
            "country": m.get("isolation_country"),
            "strain": m.get("strain") or m.get("genome_name"),
        }

    cases = ([make(r, True) for r in sampled]
             + [make(r, False) for r in failures])

    rel = [c for c in cases if c["sampled"] and thr is not None
           and c["prob_r"] <= thr]
    bad = [c for c in rel if c["truth"] == "R"]

    out = {
        "_description": ("Real isolates for the dashboard demonstration. Real "
                         "genomes, real detected genes, real out-of-fold model "
                         "probabilities, real laboratory results."),
        "_sampling_note": (
            "sampled=true cases are a uniform random draw from the pooled "
            "out-of-fold predictions of this regime and model, one record per "
            "genome and antibiotic. sampled=false cases are real very major "
            "errors located deliberately so a viewer can see one; they are "
            "excluded from any running tally."),
        "regime": REGIME, "model": MODEL, "seed": SEED,
        "operating_threshold": thr,
        "_threshold_note": ("Median held-out threshold for a 3% released-error "
                            "target across cohorts of this regime and model, "
                            "read from selective_prediction.json."),
        "pool_size": len(uniq),
        "n_cases": len(cases),
        "n_sampled": len(sampled),
        "n_deliberate_failures": len(failures),
        "sampled_released": len(rel),
        "sampled_released_errors": len(bad),
        #: Sampled cases are SHUFFLED, not sorted by probability. Sorted, the
        #: browser walked from the safest isolate to the riskiest, so the first
        #: several were always released and always correct -- the tally was
        #: accurate for what had been seen, but the first impression was not.
        #: Failures stay at the end, reachable only by asking for one.
        "cases": _shuffled(cases, rng),
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    print(f"wrote {OUT}: {len(sampled)} sampled + {len(failures)} deliberate "
          f"failures, drawn from {len(uniq)} predictions; threshold {thr}")
    print(f"  of the sampled cases {len(rel)} would be released early and "
          f"{len(bad)} of those are very major errors")
    return 0


if __name__ == "__main__":
    sys.exit(main())
