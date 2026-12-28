#!/usr/bin/env python3
"""
ResistNet -- Phase A evidence correction.

PROBLEM FOUND DURING PHASE A
    scripts/epmc_timeline_audit.py recovers received/accepted dates from the
    JATS <history> block of PMC full text. ASM deposits carry no JATS
    `article-type` attribute, so the article-type filter in that script is a
    no-op for ASM titles. The raw result for mBio was a median of 29 days with
    28/182 articles "accepted" within 7 days of receipt -- not plausible for
    peer-reviewed research articles, and a clear sign that commissioned content
    (commentary, editorial, author reply) is contaminating the sample.

FIX
    Join the PMC history dates to the PubMed record by DOI, and keep only
    records whose PubMed PublicationType list contains "Journal Article" and
    contains none of the excluded commissioned/non-research types. The PubMed
    publication-type vocabulary is curated by NLM and is available for these
    journals even though their History dates are not.

RESIDUAL LIMITATION (still reported)
    "Journal Article" in PubMed does not distinguish an original research
    report from, e.g., a short observation, and ASM's editorial transfers may
    reset the received date. These figures therefore remain PARTIAL confidence
    and are not used as the deciding evidence for journal selection.

Usage:
    python3 scripts/asm_timeline_fix.py \
        --pmc journal_selection/evidence/pmc_timelines.json \
        --out journal_selection/evidence/pmc_timelines_filtered.json
"""
from __future__ import annotations

import argparse
import json
import statistics
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "resistnet-journal-audit"

EXCLUDE_PT = {
    "editorial", "comment", "published erratum", "retraction of publication",
    "retracted publication", "letter", "news", "biography", "congress",
    "historical article", "portrait", "autobiography", "introductory journal article",
    "review", "systematic review", "meta-analysis", "address", "lecture",
}


def _get(s, url, **kw):
    last = None
    for attempt in range(5):
        try:
            r = s.get(url, timeout=120, **kw)
            if r.status_code in (429, 500, 502, 503):
                last = requests.HTTPError(str(r.status_code))
                time.sleep(2 ** attempt + 1)
                continue
            r.raise_for_status()
            return r
        except (requests.Timeout, requests.ConnectionError, requests.HTTPError) as e:
            last = e
            time.sleep(2 ** attempt + 1)
    raise last


def doi_to_ptypes(s: requests.Session, dois: list[str]) -> dict[str, list[str]]:
    """Resolve DOIs to PubMed publication types, in batches, via esearch+efetch."""
    out: dict[str, list[str]] = {}
    # esearch per batch using the [AID] field is unreliable for long OR chains,
    # so query DOIs in modest groups.
    for i in range(0, len(dois), 20):
        chunk = [d for d in dois[i:i + 20] if d]
        if not chunk:
            continue
        term = " OR ".join(f'"{d}"[AID]' for d in chunk)
        try:
            r = _get(s, f"{EUTILS}/esearch.fcgi",
                     params={"db": "pubmed", "term": term, "retmax": 100,
                             "retmode": "json", "tool": TOOL})
            ids = r.json()["esearchresult"].get("idlist", [])
        except Exception:  # noqa: BLE001
            time.sleep(1)
            continue
        if not ids:
            time.sleep(0.35)
            continue
        try:
            r2 = _get(s, f"{EUTILS}/efetch.fcgi",
                      params={"db": "pubmed", "id": ",".join(ids),
                              "retmode": "xml", "tool": TOOL})
            root = ET.fromstring(r2.text)
        except Exception:  # noqa: BLE001
            time.sleep(1)
            continue
        for art in root.findall(".//PubmedArticle"):
            doi = next((a.text for a in art.findall(".//ArticleIdList/ArticleId")
                        if a.get("IdType") == "doi"), None)
            if not doi:
                continue
            pts = [(x.text or "").lower()
                   for x in art.findall(".//PublicationTypeList/PublicationType")]
            out[doi.lower()] = pts
        time.sleep(0.4)
    return out


def describe(v):
    if not v:
        return None
    v = sorted(v)
    q = statistics.quantiles(v, n=4, method="inclusive") if len(v) >= 4 else [None, None, None]
    return {"n": len(v), "median": statistics.median(v), "mean": round(statistics.fmean(v), 1),
            "q1": q[0], "q3": q[2], "min": v[0], "max": v[-1],
            "pct_le_45": round(100 * sum(x <= 45 for x in v) / len(v), 1),
            "pct_le_72": round(100 * sum(x <= 72 for x in v) / len(v), 1),
            "pct_le_120": round(100 * sum(x <= 120 for x in v) / len(v), 1)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pmc", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    doc = json.loads(open(a.pmc).read())
    s = requests.Session()
    s.headers.update({"User-Agent": f"{TOOL}/1.0"})

    results = []
    for res in doc["results"]:
        arts = res.get("articles") or []
        if not arts:
            results.append(res)
            continue
        dois = [a_["doi"] for a_ in arts if a_.get("doi")]
        pt_map = doi_to_ptypes(s, dois)
        kept, dropped, unresolved = [], [], 0
        for a_ in arts:
            doi = (a_.get("doi") or "").lower()
            pts = pt_map.get(doi)
            if pts is None:
                unresolved += 1
                continue
            if any(p in EXCLUDE_PT for p in pts):
                dropped.append({**a_, "ptypes": pts})
                continue
            if "journal article" not in pts:
                dropped.append({**a_, "ptypes": pts})
                continue
            kept.append({**a_, "ptypes": pts})
        st = describe([k["sub_to_acc_days"] for k in kept])
        msg = (f"n={st['n']:4d} median={st['median']:6.1f} IQR=[{st['q1']},{st['q3']}] "
               f"<=72d:{st['pct_le_72']}%") if st else "no usable records"
        print(f"{res['journal']:45s} {msg}   (dropped={len(dropped)} unresolved={unresolved})",
              flush=True)
        results.append({**{k: v for k, v in res.items() if k != "articles"},
                        "submission_to_acceptance": st,
                        "n_kept": len(kept), "n_dropped_by_pubtype": len(dropped),
                        "n_doi_unresolved": unresolved,
                        "articles": kept})

    json.dump({
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source": ("PMC JATS <history> dates joined to PubMed PublicationType by DOI; "
                   "commissioned and non-research publication types excluded"),
        "excluded_publication_types": sorted(EXCLUDE_PT),
        "limitations": [
            "PubMed 'Journal Article' does not separate original research from short reports.",
            "Editorial transfer between sibling journals may reset the received date.",
            "PMC-deposited subset only; for hybrid journals this is not a random sample.",
            "Confidence: PARTIAL. Not used as deciding evidence for journal selection.",
        ],
        "results": results,
    }, open(a.out, "w"), indent=1)
    print(f"\nwrote {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
