#!/usr/bin/env python3
"""Second reference pass, with the filter the first pass needed.

Round one resolved 40 of 40 queries and perhaps half were unusable: CrossRef's
top hit for a title is often a peer-review report on the paper, a preprint of
it, a supplementary file, a thesis, or a Faculty Opinions recommendation. The
word-overlap check caught only the three that were wrong in their words; the
rest were wrong in kind.

This pass looks at the top five hits and takes the first that is a real
article, rejecting record types and containers that cannot be cited as the
work itself. Anything still unresolved is reported as unresolved rather than
replaced with a near-miss.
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
OUT = os.path.join(ROOT, "results", "benchmark", "reference_candidates2.json")
UA = "ResistNet-research-bot/1.0 (academic bibliography check; non-commercial)"
SLEEP = 9.0

GOOD_TYPES = {"journal-article", "proceedings-article", "book-chapter",
              "standard", "report"}
BAD_TYPES = {"posted-content", "component", "peer-review", "dissertation",
             "grant", "dataset", "other"}
BAD_CONTAINER = re.compile(
    r"faculty opinions|peer review|morressier|research square|biorxiv|"
    r"medrxiv|preprint", re.I)
BAD_TITLE = re.compile(
    r"^(peer review report|review for|faculty opinions|supplemental|"
    r"supplementary|correction|erratum|comment on)", re.I)

TARGETS = [
    ("Bortolaia ResFinder 4.0 for predictions of phenotypes from genotypes",
     "rules-based incumbent for acquired resistance genes"),
    ("Alcock CARD 2020 antibiotic resistome surveillance with the "
     "comprehensive antibiotic resistance database",
     "resistance determinant reference database"),
    ("Lam a genomic surveillance framework and genotyping tool for Klebsiella "
     "pneumoniae and its related species complex",
     "species-specific resistance genotyping"),
    ("Bradley rapid antibiotic-resistance predictions from genome sequence "
     "data for Staphylococcus aureus and Mycobacterium tuberculosis",
     "early genotype-to-phenotype predictor"),
    ("Hunt antibiotic resistance prediction for Mycobacterium tuberculosis "
     "from genome sequence data with Mykrobe",
     "tool paper for resistance prediction"),
    ("Walker whole-genome sequencing for prediction of Mycobacterium "
     "tuberculosis drug susceptibility and resistance retrospective cohort",
     "clinical-scale genotype-to-phenotype evaluation"),
    ("prediction of susceptibility to first-line tuberculosis drugs by DNA "
     "sequencing CRyPTIC", "large consortium prediction study"),
    ("Wilkinson The FAIR Guiding Principles for scientific data management "
     "and stewardship", "metadata quality expectations for archives"),
    ("Goncalves Musen the variable quality of metadata about biological "
     "samples used in biomedical experiments",
     "direct precedent for auditing archive metadata"),
    ("Benjamini Hochberg controlling the false discovery rate a practical and "
     "powerful approach to multiple testing",
     "the multiplicity correction used here"),
    ("Clopper Pearson the use of confidence or fiducial limits illustrated in "
     "the case of the binomial", "the interval used for the released-error "
     "bound"),
    ("Geifman El-Yaniv selective classification for deep neural networks",
     "selective prediction with a risk target"),
    ("Angelopoulos Bates conformal prediction a gentle introduction",
     "distribution-free alternative to the abstention rule used here"),
    ("Collins TRIPOD transparent reporting of a multivariable prediction "
     "model for individual prognosis or diagnosis",
     "reporting standard for prediction models"),
    ("Northcutt pervasive label errors in test sets destabilize machine "
     "learning benchmarks", "label error in widely used benchmarks"),
    ("Brodersen the balanced accuracy and its posterior distribution",
     "the primary metric and its behaviour"),
    ("Krstajic cross-validation pitfalls when selecting and assessing "
     "regression and classification models", "cross-validation design"),
    ("Macesic machine learning novel bioinformatic approaches for combating "
     "antimicrobial resistance", "clinical perspective on AMR machine "
     "learning"),
    ("Kahlmeter EUCAST breakpoints epidemiological cutoff values "
     "antimicrobial susceptibility testing",
     "ECOFF versus clinical breakpoint"),
    ("Humphries overview of changes to the clinical and laboratory standards "
     "institute performance standards for antimicrobial susceptibility "
     "testing M100", "the standard whose revisions move labels"),
    ("Kohavi a study of cross-validation and bootstrap for accuracy "
     "estimation and model selection", "resampling for accuracy estimation"),
    ("Varma Simon bias in error estimation when using cross-validation for "
     "model selection", "optimism from selecting on the evaluation set"),
    ("Quionero-Candela dataset shift in machine learning",
     "distribution shift between development and deployment"),
    ("Feldgarden validating the AMRFinder tool and resistance gene database "
     "by using antimicrobial resistance genotype-phenotype correlations",
     "genotype-phenotype correlation of the catalogue"),
    ("Nguyen using machine learning to predict antimicrobial minimum "
     "inhibitory concentrations and associated genomic features for "
     "nontyphoidal Salmonella", "MIC prediction precedent"),
    ("Chowdhury antimicrobial resistance prediction machine learning review "
     "clinical microbiology", "review of the field"),
    ("Didelot Wilson population genomics of bacterial pathogens transmission "
     "clonal", "clonal structure of bacterial populations"),
    ("Croucher rapid phylogenetic analysis of large samples of recombinant "
     "bacterial whole genome sequences", "lineage assignment in practice"),
    ("Jolley Maiden multilocus sequence typing MLST open access bacterial "
     "population genomics", "the typing scheme used for lineage splits"),
    ("Stoesser predicting antimicrobial susceptibilities for Escherichia coli "
     "and Klebsiella pneumoniae isolates using whole genomic sequence data",
     "species-matched prior result"),
    ("Pesesky evaluation of machine learning and rules-based approaches for "
     "predicting antimicrobial resistance profiles in gram-negative bacilli",
     "rules versus learning comparison"),
    ("Kavvas machine learning and structural analysis of Mycobacterium "
     "tuberculosis pan-genome identifies genetic signatures of antibiotic "
     "resistance", "pan-genome machine learning"),
    ("Aytan-Aktug systematic review of using machine learning to predict "
     "antimicrobial resistance phenotype from genotype",
     "systematic review of exactly this task"),
    ("Hendriksen using genomics to track global antimicrobial resistance",
     "surveillance context"),
    ("Doyle discordant bioinformatic predictions of antimicrobial resistance "
     "from whole-genome sequencing data of bacterial isolates",
     "disagreement between prediction pipelines"),
    ("Mahe Tournoud predicting bacterial resistance from whole-genome "
     "sequences using k-mers and stability selection",
     "k-mer based prediction"),
    ("Jeukens genomics of antibiotic resistance prediction challenges "
     "Pseudomonas aeruginosa", "harder species for prediction"),
    ("ISO 20776-2 susceptibility testing of infectious agents evaluation of "
     "performance of antimicrobial susceptibility test devices",
     "the regulatory error definitions"),
]


def fetch(url, tries=3):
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


def acceptable(it):
    t = it.get("type", "")
    title = (it.get("title") or [""])[0]
    cont = (it.get("container-title") or [""])[0]
    if t in BAD_TYPES or t not in GOOD_TYPES:
        return False, f"type {t}"
    if BAD_TITLE.search(title):
        return False, "title is a review/supplement record"
    if BAD_CONTAINER.search(cont) or BAD_CONTAINER.search(title):
        return False, f"container {cont[:30]}"
    if not title:
        return False, "no title"
    return True, ""


def main():
    out = []
    for i, (query, why) in enumerate(TARGETS, 1):
        print(f"[{i}/{len(TARGETS)}] {query[:56]}", flush=True)
        params = urllib.parse.urlencode({"query.bibliographic": query,
                                         "rows": 5})
        d = fetch(f"https://api.crossref.org/works?{params}")
        time.sleep(SLEEP)
        items = (d or {}).get("message", {}).get("items", [])
        chosen, rejected = None, []
        for it in items:
            ok, why_not = acceptable(it)
            if ok:
                chosen = it
                break
            rejected.append(f"{(it.get('title') or [''])[0][:38]} [{why_not}]")
        if chosen is None:
            out.append({"query": query, "why": why, "status": "NOT RESOLVED",
                        "rejected": rejected})
            print("      -> none acceptable", flush=True)
            continue
        title = (chosen.get("title") or [""])[0]
        q, t = set(norm(query)), set(norm(title))
        overlap = len(q & t) / max(1, len(q))
        yr = (chosen.get("issued", {}).get("date-parts", [[None]])[0]
              or [None])[0]
        out.append({
            "query": query, "why": why, "status": "resolved",
            "doi": chosen.get("DOI"), "title": title,
            "container": (chosen.get("container-title") or [""])[0],
            "year": yr, "type": chosen.get("type"),
            "authors": [f"{a.get('family','')} {a.get('given','')}".strip()
                        for a in (chosen.get("author") or [])][:10],
            "cited_by": chosen.get("is-referenced-by-count"),
            "title_overlap_with_query": round(overlap, 3),
            "rejected_above_it": rejected,
            "_check": ("LOW OVERLAP - verify before citing"
                       if overlap < 0.4 else "ok"),
        })
        print(f"      -> {yr} {title[:62]} ({overlap:.2f})", flush=True)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump({"_description": ("Second reference pass with record-type "
                                    "filtering. Rejected hits are kept so the "
                                    "filter's decisions can be checked."),
                   "n_targets": len(TARGETS),
                   "n_resolved": sum(1 for r in out
                                     if r["status"] == "resolved"),
                   "candidates": out}, fh, indent=1, sort_keys=True)
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
