#!/usr/bin/env python3
"""
ResistNet -- Phase A evidence generator (gap filler).

Several candidate publishers (ASM, IEEE, Microbiology Society) do not deposit
<History> dates into the PubMed record, so scripts/journal_timeline_audit.py
returns null for them. This script recovers the same two dates from the JATS
<history> block of the PubMed Central full text, fetched through NCBI
E-utilities (db=pmc).

  submission_to_acceptance = date-type="accepted" - date-type="received"  [days]

IMPORTANT SELECTION-BIAS CAVEAT, repeated in the output file:
  PMC holds only the deposited (largely open-access or NIH-funded) subset of a
  hybrid journal's output. For a hybrid journal such as Journal of Clinical
  Microbiology this subset is NOT a random sample of submissions, so the median
  computed here describes the deposited subset, not the journal. It is reported
  as PARTIAL-confidence evidence and is never presented as the journal's own
  published metric.

Usage:
    python3 scripts/epmc_timeline_audit.py out.json [--max-per-journal 160]
"""
from __future__ import annotations

import argparse
import json
import statistics
import time
import xml.etree.ElementTree as ET
from datetime import date, datetime, timezone

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "resistnet-journal-audit"

JOURNALS = [
    ("Microbiology Spectrum", "ASM", "Microbiol Spectr"),
    ("mSystems", "ASM", "mSystems"),
    ("mSphere", "ASM", "mSphere"),
    ("mBio", "ASM", "mBio"),
    ("Journal of Clinical Microbiology", "ASM", "J Clin Microbiol"),
    ("Antimicrobial Agents and Chemotherapy", "ASM", "Antimicrob Agents Chemother"),
    ("Microbial Genomics", "Microbiology Society", "Microb Genom"),
    ("Journal of Medical Microbiology", "Microbiology Society", "J Med Microbiol"),
    ("Scientific Data", "Springer Nature", "Sci Data"),
]


def _get(s: requests.Session, url: str, **kw) -> requests.Response:
    last = None
    for attempt in range(5):
        try:
            r = s.get(url, timeout=120, **kw)
            if r.status_code in (429, 500, 502, 503):
                last = requests.HTTPError(f"{r.status_code}")
                time.sleep(2 ** attempt + 1)
                continue
            r.raise_for_status()
            return r
        except (requests.Timeout, requests.ConnectionError, requests.HTTPError) as e:
            last = e
            time.sleep(2 ** attempt + 1)
    raise last  # type: ignore[misc]


def esearch_pmc(s, abbrev, window, retmax) -> tuple[list[str], int]:
    lo, hi = window.split(":")
    term = f'"{abbrev}"[Journal] AND ("{lo}"[PDAT] : "{hi}"[PDAT])'
    r = _get(s, f"{EUTILS}/esearch.fcgi",
             params={"db": "pmc", "term": term, "retmax": retmax,
                     "retmode": "json", "sort": "pub_date", "tool": TOOL})
    js = r.json()["esearchresult"]
    return js.get("idlist", []), int(js.get("count", 0))


def efetch_pmc(s, pmcids: list[str]) -> list[str]:
    out = []
    for i in range(0, len(pmcids), 40):
        chunk = pmcids[i:i + 40]
        r = _get(s, f"{EUTILS}/efetch.fcgi",
                 params={"db": "pmc", "id": ",".join(chunk),
                         "retmode": "xml", "tool": TOOL})
        out.append(r.text)
        time.sleep(0.5)
    return out


#: JATS article-type values kept. Everything else (editorial, commentary,
#: correction, retraction, review-article, letter, ...) is dropped, because
#: commissioned and non-research content has a very short received->accepted
#: interval and would badly understate the figure for journals such as mBio
#: that publish a lot of it.
KEEP_ARTICLE_TYPES = {"research-article", "brief-report"}


def parse_jats_history(xml_texts: list[str]) -> list[dict]:
    recs = []
    for txt in xml_texts:
        try:
            root = ET.fromstring(txt.encode())
        except ET.ParseError:
            continue
        for art in root.iter():
            tag = art.tag.split("}")[-1]
            if tag != "article":
                continue
            atype = (art.get("article-type") or "").lower()
            if atype and atype not in KEEP_ARTICLE_TYPES:
                continue
            hist: dict[str, date] = {}
            for dt in art.iter():
                if not dt.tag.endswith("date"):
                    continue
                typ = dt.get("date-type")
                if typ not in ("received", "accepted", "rev-recd", "revised"):
                    continue
                try:
                    y = m = d = None
                    for ch in dt:
                        tag = ch.tag.split("}")[-1]
                        if tag == "year":
                            y = int(ch.text)
                        elif tag == "month":
                            m = int(ch.text)
                        elif tag == "day":
                            d = int(ch.text)
                    if y and m and d:
                        hist[typ] = date(y, m, d)
                except (TypeError, ValueError):
                    continue
            doi = None
            pmcid = None
            for aid in art.iter():
                if aid.tag.endswith("article-id"):
                    if aid.get("pub-id-type") == "doi":
                        doi = aid.text
                    elif aid.get("pub-id-type") == "pmc":
                        pmcid = aid.text
            if hist:
                recs.append({"doi": doi, "pmcid": pmcid, "article_type": atype,
                             "received": hist.get("received"),
                             "accepted": hist.get("accepted")})
    return recs


def describe(v: list[int]) -> dict | None:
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
    ap.add_argument("out")
    ap.add_argument("--window", default="2025/06/01:2026/12/31")
    ap.add_argument("--max-per-journal", type=int, default=200)
    a = ap.parse_args()

    s = requests.Session()
    s.headers.update({"User-Agent": f"{TOOL}/1.0"})
    results = []
    for name, publisher, abbrev in JOURNALS:
        try:
            ids, total = esearch_pmc(s, abbrev, a.window, a.max_per_journal)
            recs = parse_jats_history(efetch_pmc(s, ids)) if ids else []
            s2a, arts = [], []
            for rc in recs:
                if rc["received"] and rc["accepted"]:
                    d = (rc["accepted"] - rc["received"]).days
                    if 0 < d < 1500:
                        s2a.append(d)
                        arts.append({"pmcid": rc["pmcid"], "doi": rc["doi"],
                                     "received": rc["received"].isoformat(),
                                     "accepted": rc["accepted"].isoformat(),
                                     "sub_to_acc_days": d})
            st = describe(s2a)
            msg = (f"n={st['n']:4d} median={st['median']:6.1f} IQR=[{st['q1']},{st['q3']}] "
                   f"<=45d:{st['pct_le_45']}% <=72d:{st['pct_le_72']}%") if st else \
                  f"no history dates (pmc hits={total})"
            print(f"{name:45s} {msg}", flush=True)
            results.append({"journal": name, "publisher": publisher, "pmc_abbrev": abbrev,
                            "pmc_total_in_window": total, "n_fetched": len(recs),
                            "submission_to_acceptance": st, "articles": arts})
        except Exception as e:  # noqa: BLE001
            print(f"{name:45s} ERROR {type(e).__name__}: {e}", flush=True)
            results.append({"journal": name, "publisher": publisher, "error": repr(e)})
        time.sleep(0.6)

    with open(a.out, "w") as fh:
        json.dump({
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "source": "NCBI E-utilities db=pmc; JATS <history> dates in PMC full text",
            "pmc_date_window": a.window,
            "metric_definitions": {
                "submission_to_acceptance": "date-type=accepted minus date-type=received (days)"},
            "limitations": [
                "Restricted to JATS article-type research-article / brief-report; "
                "editorials, commentaries, reviews and corrections are excluded.",
                "PMC holds only the deposited subset of a hybrid journal's output; for hybrid "
                "journals this is NOT a random sample of submissions. Figures describe the "
                "deposited subset, not the journal. Confidence: PARTIAL.",
                "Accepted papers only; says nothing about rejection or acceptance rate.",
            ],
            "results": results,
        }, fh, indent=1)
    print(f"\nwrote {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
