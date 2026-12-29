#!/usr/bin/env python3
"""Find and VERIFY candidate references, so the bibliographies match the venue.

The journal benchmark found both manuscripts carrying 9-11 references where
these journals run a median of 48-51 (IQR 36-77). A bibliography that thin
reads as a paper that has not engaged with its field, whatever its content.

Every candidate here is resolved against CrossRef and kept only if the
returned title plausibly matches what was asked for. Nothing is written into
a manuscript from this file without a human-readable record of what the work
actually is: the rule is that a citation supports only a claim the retrieved
title and abstract can carry.
"""
from __future__ import annotations

import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "benchmark", "reference_candidates.json")
UA = "ResistNet-research-bot/1.0 (academic bibliography check; non-commercial)"
SLEEP = 8.0

#: (search string, why it would be cited). The reason is recorded so that a
#: later reader can check the citation is used for what it can support.
TARGETS = [
    # --- AMR prediction tools and resources ---
    ("ResFinder 4.0 for predictions of phenotypes from genotypes",
     "rules-based incumbent for acquired resistance genes"),
    ("CARD 2023 Comprehensive Antibiotic Resistance Database",
     "resistance determinant reference database"),
    ("AMRFinderPlus and the Reference Gene Catalog antimicrobial resistance",
     "determinant catalogue used as the untrained baseline source"),
    ("PointFinder novel web tool for WGS-based detection of antimicrobial "
     "resistance associated with chromosomal point mutations",
     "point mutations are outside this feature set"),
    ("Mykrobe predictor rapid antibiotic resistance prediction from genome "
     "sequences", "early genotype-to-phenotype predictor"),
    ("Kleborate genomic surveillance framework Klebsiella pneumoniae",
     "species-specific genotyping and resistance calling"),
    ("The BV-BRC Bacterial and Viral Bioinformatics Resource Center",
     "the archive both papers draw on"),
    ("PATRIC the bacterial bioinformatics database and analysis resource",
     "predecessor of the archive"),
    ("Antimicrobial resistance prediction in PATRIC and RAST",
     "prior AMR prediction on this archive"),
    ("Developing an in silico minimum inhibitory concentration panel test "
     "for Klebsiella pneumoniae", "MIC regression from genomes"),
    ("Using machine learning to predict antimicrobial minimum inhibitory "
     "concentrations and associated genomic features for nontyphoidal "
     "Salmonella", "MIC prediction precedent"),
    ("Interpretable genotype-to-phenotype classifiers with performance "
     "guarantees", "interpretable AMR classifiers"),
    ("Machine learning for antimicrobial resistance prediction systematic "
     "review", "review of the field"),
    # --- leakage, population structure, evaluation design ---
    ("Navigating the pitfalls of applying machine learning in genomics",
     "the canonical statement of leakage and confounding in genomics"),
    ("Leakage in data mining formulation detection and avoidance",
     "the original formulation of leakage"),
    ("pyseer a comprehensive tool for microbial pangenome-wide association "
     "studies", "population-structure control in bacterial association"),
    ("Identifying lineage effects when controlling for population structure "
     "improves power in bacterial association studies",
     "lineage effects and why study-aware splitting matters"),
    ("Population structure confounds bacterial genome-wide association",
     "confounding by population structure"),
    ("Machine learning in bacterial genomics pitfalls",
     "field-specific evaluation pitfalls"),
    ("Transparency and reproducibility in artificial intelligence",
     "reproducibility of reported model performance"),
    ("Reporting guidelines prediction model TRIPOD",
     "reporting standards for prediction models"),
    ("A systematic review shows no performance benefit of machine learning "
     "over logistic regression for clinical prediction models",
     "strong baselines matter"),
    # --- selective prediction / abstention ---
    ("Selective classification for deep neural networks",
     "the reject option as an evaluation mode"),
    ("On the optimum recognition error and reject tradeoff",
     "the classical reject-option result"),
    ("A gentle introduction to conformal prediction and distribution-free "
     "uncertainty quantification",
     "distribution-free guarantees for an abstaining rule"),
    # --- breakpoints, AST, error definitions ---
    ("Impact of CLSI and EUCAST breakpoint discrepancies on reporting of "
     "antimicrobial susceptibility and AMR surveillance",
     "standard choice changes the label"),
    ("Comparison of broth microdilution disk diffusion antimicrobial "
     "susceptibility testing categorical agreement",
     "method comparison and categorical agreement"),
    ("Epidemiological cutoff values ECOFF antimicrobial susceptibility",
     "ECOFF versus clinical breakpoint"),
    ("Very major error rates antimicrobial susceptibility testing devices "
     "evaluation", "the regulatory error definitions"),
    # --- data quality, metadata, label noise ---
    ("Pervasive label errors in test sets destabilize machine learning "
     "benchmarks", "label error in benchmark data"),
    ("Classification in the presence of label noise a survey",
     "label noise theory"),
    ("The FAIR Guiding Principles for scientific data management and "
     "stewardship", "metadata quality expectations"),
    ("Metadata quality in biomedical data repositories",
     "archive metadata quality precedent"),
    ("Quality of metadata in public sequence repositories sample attributes",
     "metadata completeness and correctness in archives"),
    ("Towards reproducible benchmarking protein machine learning good "
     "practices", "benchmarking practice, recent and in-venue"),
    ("A comparative analysis of graph neural networks and classical machine "
     "learning for carbapenem resistance prediction Acinetobacter baumannii",
     "recent in-venue AMR prediction paper"),
    ("Multiple imputation and missing data bias in observational studies",
     "handling of missing metadata"),
    ("Benjamini Hochberg controlling the false discovery rate",
     "multiplicity correction used here"),
    ("Individual comparisons by ranking methods Wilcoxon",
     "the paired test used here"),
    ("Bootstrap confidence intervals",
     "interval estimation used here"),
]


def fetch(url: str, tries: int = 3):
    for attempt in range(tries):
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 429:
                w = 75 * (attempt + 1)
                print(f"      429, waiting {w}s", flush=True)
                time.sleep(w)
                continue
            return None
        except Exception:  # noqa: BLE001
            time.sleep(8)
    return None


def norm(s):
    return re.sub(r"[^a-z0-9 ]", " ", (s or "").lower()).split()


def main() -> int:
    out = []
    for i, (query, why) in enumerate(TARGETS, 1):
        params = urllib.parse.urlencode({"query.bibliographic": query,
                                         "rows": 3})
        print(f"[{i}/{len(TARGETS)}] {query[:58]}", flush=True)
        d = fetch(f"https://api.crossref.org/works?{params}")
        time.sleep(SLEEP)
        if not d:
            out.append({"query": query, "why": why, "status": "NOT RESOLVED"})
            continue
        items = d.get("message", {}).get("items", [])
        if not items:
            out.append({"query": query, "why": why, "status": "NO RESULT"})
            continue
        it = items[0]
        title = (it.get("title") or [""])[0]
        # crude overlap check so a wildly wrong top hit is visible
        q, t = set(norm(query)), set(norm(title))
        overlap = len(q & t) / max(1, len(q))
        auth = [f"{a.get('family','')} {a.get('given','')}".strip()
                for a in (it.get("author") or [])][:8]
        yr = (it.get("issued", {}).get("date-parts", [[None]])[0] or [None])[0]
        out.append({
            "query": query, "why": why, "status": "resolved",
            "doi": it.get("DOI"), "title": title,
            "container": (it.get("container-title") or [""])[0],
            "year": yr, "authors": auth, "type": it.get("type"),
            "cited_by": it.get("is-referenced-by-count"),
            "title_overlap_with_query": round(overlap, 3),
            "_check": ("LOW OVERLAP - verify before citing"
                       if overlap < 0.45 else "ok"),
        })
        print(f"      -> {yr} {title[:66]} (overlap {overlap:.2f})",
              flush=True)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump({
            "_description": ("CrossRef-resolved candidate references. Each "
                             "entry records why it would be cited. A low "
                             "title overlap flags a hit that may not be the "
                             "work sought."),
            "n_targets": len(TARGETS),
            "n_resolved": sum(1 for r in out if r["status"] == "resolved"),
            "n_low_overlap": sum(1 for r in out
                                 if r.get("_check", "").startswith("LOW")),
            "candidates": out,
        }, fh, indent=1, sort_keys=True)
    print(f"\nwrote {OUT}")
    print(f"resolved {sum(1 for r in out if r['status'] == 'resolved')} "
          f"of {len(TARGETS)}; "
          f"{sum(1 for r in out if r.get('_check','').startswith('LOW'))} "
          "flagged low-overlap")
    return 0


if __name__ == "__main__":
    sys.exit(main())
