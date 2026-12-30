#!/usr/bin/env python3
"""Do the called QRDR substitutions track the laboratory phenotype?

This is a check on the calling, not a result about prediction, and it is
deliberately independent of any model. If the anchor-based residue calls are
right, the known fluoroquinolone resistance substitutions should be strongly
enriched in isolates the laboratory called resistant to ciprofloxacin, and
the classic stepwise pattern should appear: a single gyrA substitution raises
the MIC modestly, and a second gyrA plus a parC substitution gives high-level
resistance.

If that pattern is absent, the calls are wrong and nothing downstream of them
means anything. Reported whichever way it comes out.
"""
from __future__ import annotations

import json
import os
import sys
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

CALLS = os.path.join(ROOT, "data", "interim", "qrdr_calls.jsonl")
OUT = os.path.join(ROOT, "results", "qrdr_validation.json")

PAIRS = [("Escherichia coli", "ciprofloxacin"),
         ("Klebsiella pneumoniae", "ciprofloxacin"),
         ("Salmonella enterica", "ciprofloxacin"),
         ("Neisseria gonorrhoeae", "ciprofloxacin"),
         ("Staphylococcus aureus", "ciprofloxacin"),
         ("Pseudomonas aeruginosa", "ciprofloxacin")]
CALLS_EXTRA = os.path.join(ROOT, "data", "interim", "qrdr_multi")


def main() -> int:
    import selective_prediction as sp
    sp._init()
    from data.cohort import CohortSpec, build_cohort
    recs, genes, meta, bps = (sp._WORKER["recs"], sp._WORKER["genes"],
                              sp._WORKER["meta"], sp._WORKER["bps"])

    qrdr = {}
    paths = [CALLS]
    if os.path.isdir(CALLS_EXTRA):
        paths += sorted(os.path.join(CALLS_EXTRA, f)
                        for f in os.listdir(CALLS_EXTRA)
                        if f.endswith("_calls.jsonl"))
    for path in paths:
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                d = json.loads(line)
                qrdr[d["genome_id"]] = d

    report = {
        "_description": ("Association between called QRDR substitutions and "
                         "the laboratory ciprofloxacin phenotype. A check on "
                         "the residue calling, independent of any model."),
        "cohorts": {},
    }
    for species, drug in PAIRS:
        coh = build_cohort(recs, CohortSpec(species, drug, "uniform_clsi",
                                            "all_lab", "exclude"), bps, meta)
        rows = [(g, l) for g, l in zip(coh.genome_ids, coh.labels)
                if g in genes and g in qrdr]
        if not rows:
            continue

        by_count = defaultdict(Counter)
        by_sub = defaultdict(Counter)
        gyra_parc = defaultdict(Counter)
        for gid, lab in rows:
            d = qrdr[gid]
            subs = d["subs"]
            uncalled = any(v is None for v in d["called"].values())
            key = "uncalled" if uncalled else str(len(subs))
            by_count[key][lab] += 1
            for s in subs:
                by_sub[s][lab] += 1
            if not uncalled:
                ng = sum(1 for s in subs if s.startswith("gyrA"))
                npc = sum(1 for s in subs if s.startswith("parC"))
                gyra_parc[f"gyrA={ng},parC={npc}"][lab] += 1

        def frac_r(c):
            tot = sum(c.values())
            return round(c.get("R", 0) / tot, 4) if tot else None

        report["cohorts"][f"{species}|{drug}"] = {
            "n_genomes": len(rows),
            "label_distribution": dict(Counter(l for _, l in rows)),
            "by_substitution_count": {
                k: {"n": sum(v.values()), "fraction_resistant": frac_r(v),
                    "labels": dict(v)}
                for k, v in sorted(by_count.items())},
            "by_gyrA_parC_pattern": {
                k: {"n": sum(v.values()), "fraction_resistant": frac_r(v)}
                for k, v in sorted(gyra_parc.items(),
                                   key=lambda kv: -sum(kv[1].values()))},
            "by_substitution": {
                k: {"n": sum(v.values()), "fraction_resistant": frac_r(v)}
                for k, v in sorted(by_sub.items(),
                                   key=lambda kv: -sum(kv[1].values()))[:12]},
        }

    for _k, _c in report.get("cohorts", {}).items():
        pat = _c.get("by_gyrA_parC_pattern") or {}
        _c["_as_reported_pct"] = {
            k: round(v["fraction_resistant"] * 100, 1)
            for k, v in pat.items()}

    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1, sort_keys=True)
    print(f"wrote {OUT}\n")
    for name, c in report["cohorts"].items():
        print(f"{name}  (n={c['n_genomes']}, "
              f"{c['label_distribution']})")
        print("  substitutions  n      fraction resistant")
        for k, v in c["by_substitution_count"].items():
            if v["fraction_resistant"] is not None:
                print(f"    {k:<11} {v['n']:>5}   "
                      f"{v['fraction_resistant']:.3f}")
        print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
