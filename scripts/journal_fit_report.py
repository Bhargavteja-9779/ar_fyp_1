#!/usr/bin/env python3
"""How do these two manuscripts compare, in form, with what the venue prints?

This answers a narrow question and refuses a wider one. It can compare
measurable features of this work against recently published articles in the
same journals: reference count, author count, length. It CANNOT estimate a
probability of acceptance. CrossRef lists what was published and says nothing
about what was rejected, so no base rate exists here to condition on, and any
percentage offered as an acceptance chance would be invented.

What a comparison of form is good for is spotting a manuscript that will read
as out of place before a reviewer reads a word of its argument.
"""
from __future__ import annotations

import json
import os
import re
import statistics as st
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CORPUS = os.path.join(ROOT, "results", "benchmark", "journal_corpus.json")
OUT = os.path.join(ROOT, "results", "benchmark", "journal_fit.json")

PAPERS = {
    "Frontiers in Microbiology":
        "manuscripts/paper1_frontiers_microbiology/manuscript.md",
    "Frontiers in Bioinformatics":
        "manuscripts/paper2_frontiers_bioinformatics/manuscript.md",
}


def quantiles(xs):
    xs = sorted(xs)
    n = len(xs)
    if not n:
        return {}
    def q(p):
        return xs[min(n - 1, int(p * n))]
    return {"n": n, "min": xs[0], "q1": q(.25), "median": st.median(xs),
            "q3": q(.75), "max": xs[-1]}


def percentile_of(xs, v):
    xs = sorted(xs)
    return round(100 * sum(1 for x in xs if x < v) / len(xs), 1) if xs else None


def measure(path):
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    body = re.sub(r"<!--.*?-->", "", text, flags=re.S)
    refs = re.findall(r"^\d+\.\s", body[body.find("## References"):],
                      flags=re.M) if "## References" in body else []
    figs = set(re.findall(r"\*\*Figure (\d+)\.", body))
    tables = len(re.findall(r"^\|\s*---", body, flags=re.M))
    return {
        "words": len(body.split()),
        "references": len(refs),
        "figures": len(figs),
        "tables": tables,
    }


def main() -> int:
    with open(CORPUS, encoding="utf-8") as fh:
        corpus = json.load(fh)["corpus"]

    report = {
        "_description": ("Form comparison of each manuscript against recently "
                         "published articles in its target journal."),
        "_what_this_cannot_do": (
            "This does not and cannot estimate a probability of acceptance. "
            "CrossRef lists published articles only; the denominator of "
            "submissions is not public for these journals, so there is no "
            "base rate to condition on. Any acceptance percentage would be "
            "fabricated. What is reported is whether each manuscript looks "
            "typical of the venue on measurable features."),
        "journals": {},
    }

    for journal, rel in PAPERS.items():
        rows = corpus.get(journal, [])
        rc = [r["reference_count"] for r in rows if r.get("reference_count")]
        au = [r["n_authors"] for r in rows if r.get("n_authors")]
        mine = measure(os.path.join(ROOT, rel))
        report["journals"][journal] = {
            "n_recent_articles": len(rows),
            "published_reference_count": quantiles(rc),
            "published_author_count": quantiles(au),
            "manuscript": mine,
            "manuscript_reference_percentile": percentile_of(
                rc, mine["references"]),
            "reference_gap_to_median": (
                round(st.median(rc) - mine["references"], 1) if rc else None),
            "verdict_references": (
                "typical" if rc and mine["references"] >= quantiles(rc)["q1"]
                else "FAR BELOW the venue's range"),
        }

    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1, sort_keys=True)
    print(f"wrote {OUT}\n")
    for j, d in report["journals"].items():
        q = d["published_reference_count"]
        print(f"{j}")
        print(f"  venue references : median {q['median']:.0f} "
              f"(IQR {q['q1']}-{q['q3']}, n={q['n']})")
        print(f"  this manuscript  : {d['manuscript']['references']} "
              f"references, {d['manuscript']['words']:,} words, "
              f"{d['manuscript']['figures']} figures, "
              f"{d['manuscript']['tables']} tables")
        print(f"  percentile       : {d['manuscript_reference_percentile']} "
              f"-> {d['verdict_references']}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
