#!/usr/bin/env python3
"""Resolve candidate references against Europe PMC.

CrossRef throttled this environment to the point of uselessness and its top
hit for a title was often the wrong KIND of record -- a peer-review report on
the paper, a preprint of it, a supplementary file. Europe PMC indexes the
biomedical literature these manuscripts actually cite, answers an exact-title
query, and returns the article itself.

Each target is tried as an exact title phrase first, then as free text. A hit
is kept only if it is a journal article with a DOI, and the exact/loose route
is recorded so a loose match can be checked by hand before it is cited.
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
OUT = os.path.join(ROOT, "results", "benchmark", "references_resolved.json")
API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
UA = "ResistNet-research-bot/1.0 (academic bibliography check; non-commercial)"
SLEEP = 1.2

#: (exact title if known else "", free-text fallback, why it would be cited)
TARGETS = [
    ("ResFinder 4.0 for predictions of phenotypes from genotypes", "",
     "rules-based incumbent for acquired resistance genes"),
    ("CARD 2020: antibiotic resistome surveillance with the comprehensive "
     "antibiotic resistance database", "",
     "the determinant database the features are called against"),
    ("AMRFinderPlus and the Reference Gene Catalog facilitate examination of "
     "the genomic links among antimicrobial resistance, stress response, and "
     "virulence", "", "the catalogue behind the untrained baseline"),
    ("PointFinder: a novel web tool for WGS-based detection of antimicrobial "
     "resistance associated with chromosomal point mutations", "",
     "point-mutation resistance lies outside this feature set"),
    ("Rapid antibiotic-resistance predictions from genome sequence data for "
     "Staphylococcus aureus and Mycobacterium tuberculosis", "",
     "early genotype-to-phenotype predictor"),
    ("Antibiotic resistance prediction for Mycobacterium tuberculosis from "
     "genome sequence data with Mykrobe", "", "resistance prediction tool"),
    ("A genomic surveillance framework and genotyping tool for Klebsiella "
     "pneumoniae and its related species complex", "",
     "species-specific resistance genotyping"),
    ("Introducing the Bacterial and Viral Bioinformatics Resource Center "
     "(BV-BRC): a resource combining PATRIC, IRD and ViPR", "",
     "the archive both papers draw on"),
    ("Antimicrobial Resistance Prediction in PATRIC and RAST", "",
     "prior AMR prediction on this archive"),
    ("A genomic data resource for predicting antimicrobial resistance from "
     "laboratory-derived antimicrobial susceptibility phenotypes", "",
     "the curated AST resource this work re-examines"),
    ("Developing an in silico minimum inhibitory concentration panel test "
     "for Klebsiella pneumoniae", "", "MIC regression from genomes"),
    ("Using Machine Learning To Predict Antimicrobial MICs and Associated "
     "Genomic Features for Nontyphoidal Salmonella", "",
     "MIC prediction precedent"),
    ("Interpretable genotype-to-phenotype classifiers with performance "
     "guarantees", "", "interpretable AMR classifiers"),
    ("Evaluation of machine learning and rules-based approaches for "
     "predicting antimicrobial resistance profiles in gram-negative bacilli "
     "from whole genome sequence data", "",
     "rules versus learning, the comparison this paper controls"),
    ("Predicting antimicrobial susceptibilities for Escherichia coli and "
     "Klebsiella pneumoniae isolates using whole genomic sequence data", "",
     "species-matched prior result"),
    ("Machine learning and structural analysis of Mycobacterium tuberculosis "
     "pan-genome identifies genetic signatures of antibiotic resistance", "",
     "pan-genome machine learning"),
    ("Systematic review of using machine learning to predict antimicrobial "
     "resistance phenotype from genotype", "",
     "systematic review of exactly this task"),
    ("Discordant bioinformatic predictions of antimicrobial resistance from "
     "whole-genome sequencing data of bacterial isolates: an inter-laboratory "
     "study", "", "disagreement between prediction pipelines"),
    ("Predicting bacterial resistance from whole-genome sequences using "
     "k-mers and stability selection", "", "k-mer based prediction"),
    # --- leakage, population structure, evaluation design ---
    ("Navigating the pitfalls of applying machine learning in genomics", "",
     "the canonical statement of leakage and confounding in genomics"),
    ("pyseer: a comprehensive tool for microbial pangenome-wide association "
     "studies", "", "population-structure control in bacterial association"),
    ("Identifying lineage effects when controlling for population structure "
     "improves power in bacterial association studies", "",
     "lineage effects, and why study-aware splitting matters"),
    ("Rapid phylogenetic analysis of large samples of recombinant bacterial "
     "whole genome sequences using Gubbins", "", "lineage structure"),
    ("Open-access bacterial population genomics: BIGSdb software, the "
     "PubMLST.org website and their applications", "",
     "the typing scheme behind the lineage split"),
    ("Cross-validation pitfalls when selecting and assessing regression and "
     "classification models", "", "cross-validation design"),
    ("Bias in error estimation when using cross-validation for model "
     "selection", "", "optimism from selecting on the evaluation set"),
    ("A systematic review shows no performance benefit of machine learning "
     "over logistic regression for clinical prediction models", "",
     "why a strong simple baseline is not a weak baseline"),
    ("Transparent reporting of a multivariable prediction model for "
     "individual prognosis or diagnosis (TRIPOD): the TRIPOD statement", "",
     "reporting standard for prediction models"),
    ("The balanced accuracy and its posterior distribution", "",
     "the primary metric and its behaviour"),
    # --- selective prediction ---
    ("Selective classification for deep neural networks", "",
     "selective prediction with a risk target"),
    ("A gentle introduction to conformal prediction and distribution-free "
     "uncertainty quantification", "",
     "distribution-free alternative to the abstention rule used here"),
    # --- breakpoints, AST, error definitions ---
    ("Impact of CLSI and EUCAST breakpoint discrepancies on reporting of "
     "antimicrobial susceptibility and AMR surveillance", "",
     "standard choice changes the label"),
    ("", "EUCAST epidemiological cutoff values ECOFF definition wild type "
     "distributions antimicrobial", "ECOFF versus clinical breakpoint"),
    ("", "comparison disk diffusion broth microdilution categorical "
     "agreement very major error antimicrobial susceptibility",
     "method comparison and the regulatory error definitions"),
    ("", "whole genome sequencing prediction Mycobacterium tuberculosis drug "
     "susceptibility retrospective cohort validation",
     "clinical-scale genotype-to-phenotype evaluation"),
    # --- data quality, metadata, label noise ---
    ("The variable quality of metadata about biological samples used in "
     "biomedical experiments", "",
     "direct precedent for auditing archive metadata"),
    ("The FAIR Guiding Principles for scientific data management and "
     "stewardship", "", "metadata quality expectations for archives"),
    ("", "pervasive label errors test sets machine learning benchmarks",
     "label error in widely used benchmarks"),
    ("Classification in the presence of label noise: a survey", "",
     "label noise theory"),
    ("", "metadata quality completeness public sequence repositories "
     "sequence read archive curation", "archive metadata completeness"),
]


def fetch(url, tries=3):
    for attempt in range(tries):
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:  # noqa: BLE001
            print(f"      {type(e).__name__}", flush=True)
            time.sleep(5 * (attempt + 1))
    return None


def search(query):
    q = urllib.parse.urlencode({"query": query, "format": "json",
                                "pageSize": 5, "resultType": "core"})
    return (fetch(f"{API}?{q}") or {}).get(
        "resultList", {}).get("result", []) or []


def norm(s):
    return re.sub(r"[^a-z0-9 ]", " ", (s or "").lower()).split()


def usable(r):
    if not r.get("doi"):
        return False
    src = (r.get("source") or "").upper()
    if src == "PPR":          # Europe PMC preprint
        return False
    t = (r.get("title") or "")
    if re.match(r"^(correction|erratum|author correction)", t, re.I):
        return False
    return True


def main():
    out = []
    for i, (exact, loose, why) in enumerate(TARGETS, 1):
        label = (exact or loose)[:56]
        print(f"[{i}/{len(TARGETS)}] {label}", flush=True)
        hit, route = None, None
        if exact:
            esc = exact.replace('"', '')
            for r in search(f'TITLE:"{esc}"'):
                if usable(r):
                    hit, route = r, "exact title"
                    break
            time.sleep(SLEEP)
        if hit is None:
            for r in search(exact or loose):
                if usable(r):
                    hit, route = r, "free text"
                    break
            time.sleep(SLEEP)
        if hit is None:
            out.append({"target": exact or loose, "why": why,
                        "status": "NOT RESOLVED"})
            print("      -> not resolved", flush=True)
            continue
        title = hit.get("title", "").rstrip(".")
        ov = (len(set(norm(exact or loose)) & set(norm(title)))
              / max(1, len(set(norm(exact or loose)))))
        auth = [a.get("fullName", "") for a in
                (hit.get("authorList", {}) or {}).get("author", [])][:12]
        jrnl = (hit.get("journalInfo", {}) or {}).get("journal", {}) or {}
        out.append({
            "target": exact or loose, "why": why, "status": "resolved",
            "route": route, "doi": hit.get("doi"), "title": title,
            "journal": jrnl.get("title") or jrnl.get("medlineAbbreviation"),
            "year": hit.get("pubYear"),
            "volume": (hit.get("journalInfo", {}) or {}).get("volume"),
            "pages": hit.get("pageInfo"),
            "pmid": hit.get("pmid"), "authors": auth,
            "cited_by": hit.get("citedByCount"),
            "title_overlap": round(ov, 3),
            "_check": ("VERIFY BY HAND" if route == "free text" or ov < 0.5
                       else "ok"),
        })
        print(f"      -> {hit.get('pubYear')} {title[:58]} "
              f"[{route}, {ov:.2f}]", flush=True)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump({"_description": ("References resolved against Europe PMC. "
                                    "'route' records whether the hit came "
                                    "from an exact-title match or a free-text "
                                    "search; free-text hits are flagged for "
                                    "checking before citation."),
                   "n_targets": len(TARGETS),
                   "n_resolved": sum(1 for r in out
                                     if r["status"] == "resolved"),
                   "n_need_check": sum(1 for r in out
                                       if r.get("_check") == "VERIFY BY HAND"),
                   "references": out}, fh, indent=1, sort_keys=True)
    nres = sum(1 for r in out if r["status"] == "resolved")
    print(f"\nwrote {OUT}")
    print(f"resolved {nres}/{len(TARGETS)}, "
          f"{sum(1 for r in out if r.get('_check') == 'VERIFY BY HAND')} "
          "need checking")
    return 0


if __name__ == "__main__":
    sys.exit(main())
