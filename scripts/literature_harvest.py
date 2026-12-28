#!/usr/bin/env python3
"""
ResistNet -- Phase A2 / Phase B1 evidence generator.

Harvests candidate prior-art records for "predict antimicrobial susceptibility
phenotype from bacterial genome data with machine learning" from Europe PMC.

This script produces a CANDIDATE POOL ONLY. It does not decide relevance and it
does not extract performance numbers: every row it emits must afterwards be
opened and verified by hand before it may enter results/literature_matrix.csv
or be cited. The purpose is to make the search reproducible and to make it hard
to miss a near neighbour, not to automate the reading.

Usage:
    python3 scripts/literature_harvest.py out_dir/
"""
from __future__ import annotations

import csv
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
UA = {"User-Agent": "resistnet-literature-harvest/1.0"}

# Each query targets one line of work named in the project protocol. Queries are
# deliberately overlapping; de-duplication happens on PMID/DOI afterwards.
QUERIES: dict[str, str] = {
    "ml_amr_phenotype_from_genome": (
        '(TITLE_ABS:"antimicrobial resistance" OR TITLE_ABS:"antibiotic resistance" '
        'OR TITLE_ABS:"antimicrobial susceptibility") AND '
        '(TITLE_ABS:"machine learning" OR TITLE_ABS:"deep learning" OR TITLE_ABS:"neural network" '
        'OR TITLE_ABS:"random forest" OR TITLE_ABS:"gradient boosting" OR TITLE_ABS:"XGBoost") AND '
        '(TITLE_ABS:"whole genome" OR TITLE_ABS:"whole-genome" OR TITLE_ABS:"genome sequencing" '
        'OR TITLE_ABS:"genomic" OR TITLE_ABS:"k-mer" OR TITLE_ABS:"kmer" OR TITLE_ABS:"pangenome")'
    ),
    "mic_prediction": (
        '(TITLE_ABS:"minimum inhibitory concentration" OR TITLE_ABS:"MIC prediction") AND '
        '(TITLE_ABS:"machine learning" OR TITLE_ABS:"prediction" OR TITLE_ABS:"model") AND '
        '(TITLE_ABS:"genome" OR TITLE_ABS:"genomic" OR TITLE_ABS:"sequencing")'
    ),
    "catalogue_tools": (
        '(TITLE_ABS:"ResFinder" OR TITLE_ABS:"AMRFinderPlus" OR TITLE_ABS:"CARD" '
        'OR TITLE_ABS:"Resistance Gene Identifier" OR TITLE_ABS:"Mykrobe" '
        'OR TITLE_ABS:"TB-Profiler" OR TITLE_ABS:"MEGARes" OR TITLE_ABS:"PointFinder")'
    ),
    "genomic_language_models": (
        '(TITLE_ABS:"DNABERT" OR TITLE_ABS:"Nucleotide Transformer" OR TITLE_ABS:"HyenaDNA" '
        'OR TITLE_ABS:"genomic language model" OR TITLE_ABS:"DNA language model" '
        'OR TITLE_ABS:"Evo" ) AND (TITLE_ABS:"genome" OR TITLE_ABS:"DNA" OR TITLE_ABS:"bacterial")'
    ),
    "glm_for_amr": (
        '(TITLE_ABS:"language model" OR TITLE_ABS:"transformer" OR TITLE_ABS:"foundation model" '
        'OR TITLE_ABS:"protein language model" OR TITLE_ABS:"ESM") AND '
        '(TITLE_ABS:"antimicrobial resistance" OR TITLE_ABS:"antibiotic resistance")'
    ),
    "population_structure_leakage": (
        '(TITLE_ABS:"population structure" OR TITLE_ABS:"phylogenetic" OR TITLE_ABS:"lineage" '
        'OR TITLE_ABS:"clonal" OR TITLE_ABS:"data leakage" OR TITLE_ABS:"cross-validation") AND '
        '(TITLE_ABS:"antimicrobial resistance" OR TITLE_ABS:"antibiotic resistance") AND '
        '(TITLE_ABS:"machine learning" OR TITLE_ABS:"prediction" OR TITLE_ABS:"genome-wide")'
    ),
    "deep_arg_models": (
        '(TITLE_ABS:"DeepARG" OR TITLE_ABS:"HMD-ARG" OR TITLE_ABS:"PLM-ARG" '
        'OR TITLE_ABS:"resistance gene" ) AND '
        '(TITLE_ABS:"deep learning" OR TITLE_ABS:"neural network" OR TITLE_ABS:"classifier")'
    ),
    "cryptic_tb": (
        '(TITLE_ABS:"CRyPTIC" OR (TITLE_ABS:"tuberculosis" AND TITLE_ABS:"MIC")) AND '
        '(TITLE_ABS:"genome" OR TITLE_ABS:"catalogue" OR TITLE_ABS:"prediction")'
    ),
    "bvbrc_patric_datasets": (
        '(TITLE_ABS:"BV-BRC" OR TITLE_ABS:"PATRIC" OR TITLE_ABS:"Pathogen Detection" '
        'OR TITLE_ABS:"NDARO") AND (TITLE_ABS:"resistance" OR TITLE_ABS:"antimicrobial")'
    ),
    "kover_rule_models": (
        '(TITLE_ABS:"set covering machine" OR TITLE_ABS:"Kover" OR TITLE_ABS:"rule-based" '
        'OR TITLE_ABS:"interpretable") AND (TITLE_ABS:"antibiotic resistance" '
        'OR TITLE_ABS:"antimicrobial resistance" OR TITLE_ABS:"genomic prediction")'
    ),
    "explainability_genomics": (
        '(TITLE_ABS:"SHAP" OR TITLE_ABS:"integrated gradients" OR TITLE_ABS:"attention" '
        'OR TITLE_ABS:"explainable" OR TITLE_ABS:"interpretability") AND '
        '(TITLE_ABS:"antimicrobial resistance" OR TITLE_ABS:"antibiotic resistance" '
        'OR TITLE_ABS:"bacterial genome")'
    ),
    "calibration_clinical_ast": (
        '(TITLE_ABS:"very major error" OR TITLE_ABS:"major error rate" OR TITLE_ABS:"essential agreement" '
        'OR TITLE_ABS:"categorical agreement") AND (TITLE_ABS:"genom" OR TITLE_ABS:"prediction" '
        'OR TITLE_ABS:"sequencing")'
    ),
}

DATE_FILTER = "(FIRST_PDATE:[2018-01-01 TO 2026-12-31])"
FIELDS = [
    "query_key", "pmid", "pmcid", "doi", "title", "authorString", "journalTitle",
    "pubYear", "firstPublicationDate", "isOpenAccess", "citedByCount", "source",
]


def run_query(session: requests.Session, key: str, q: str, max_pages: int = 6,
              page_size: int = 100) -> list[dict]:
    out, cursor = [], "*"
    for _ in range(max_pages):
        params = {"query": f"({q}) AND {DATE_FILTER}", "format": "json",
                  "pageSize": page_size, "cursorMark": cursor,
                  "resultType": "core", "sort": "CITED desc"}
        r = session.get(EPMC, params=params, timeout=90)
        r.raise_for_status()
        js = r.json()
        for res in js.get("resultList", {}).get("result", []):
            out.append({
                "query_key": key,
                "pmid": res.get("pmid"),
                "pmcid": res.get("pmcid"),
                "doi": res.get("doi"),
                "title": (res.get("title") or "").strip(),
                "authorString": res.get("authorString"),
                "journalTitle": (res.get("journalInfo", {}) or {}).get("journal", {}).get("title")
                                or res.get("journalTitle"),
                "pubYear": res.get("pubYear"),
                "firstPublicationDate": res.get("firstPublicationDate"),
                "isOpenAccess": res.get("isOpenAccess"),
                "citedByCount": res.get("citedByCount"),
                "source": res.get("source"),
            })
        nxt = js.get("nextCursorMark")
        if not nxt or nxt == cursor:
            break
        cursor = nxt
        time.sleep(0.3)
    return out


def main() -> int:
    outdir = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
    outdir.mkdir(parents=True, exist_ok=True)
    s = requests.Session()
    s.headers.update(UA)

    all_rows, per_query_counts = [], {}
    for key, q in QUERIES.items():
        try:
            rows = run_query(s, key, q)
        except Exception as e:  # noqa: BLE001
            print(f"{key:35s} ERROR {type(e).__name__}: {e}", flush=True)
            per_query_counts[key] = {"error": repr(e)}
            continue
        per_query_counts[key] = {"n": len(rows)}
        print(f"{key:35s} n={len(rows)}", flush=True)
        all_rows.extend(rows)
        time.sleep(0.4)

    # de-duplicate on DOI, else PMID, else title
    seen, dedup = {}, []
    for r in all_rows:
        k = (r["doi"] or "").lower() or (r["pmid"] or "") or r["title"].lower()[:120]
        if k in seen:
            seen[k]["query_key"] += ";" + r["query_key"]
        else:
            seen[k] = dict(r)
            dedup.append(seen[k])

    dedup.sort(key=lambda r: (-(int(r["citedByCount"] or 0)), r["pubYear"] or ""))

    csv_path = outdir / "literature_candidates.csv"
    with csv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(dedup)

    (outdir / "literature_harvest_manifest.json").write_text(json.dumps({
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source": "Europe PMC REST search API",
        "date_filter": DATE_FILTER,
        "queries": QUERIES,
        "per_query_counts": per_query_counts,
        "n_raw_hits": len(all_rows),
        "n_deduplicated": len(dedup),
        "status": ("CANDIDATE POOL ONLY -- every row must be opened and verified by hand "
                   "before entering results/literature_matrix.csv or being cited."),
    }, indent=1))

    print(f"\nraw={len(all_rows)} dedup={len(dedup)} -> {csv_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
