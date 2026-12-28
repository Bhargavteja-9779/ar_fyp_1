#!/usr/bin/env python3
"""
ResistNet -- Phase A evidence generator.

Computes submission-to-acceptance timelines for candidate target journals from
publisher-deposited article history dates in NCBI PubMed. This is the tier-3
evidence source defined in the project protocol (journal's own metrics page ->
publisher insights page -> per-article Received/Accepted dates -> aggregators),
used because most publishers in this field do not publish a median
submission-to-acceptance figure at all.

METRIC DEFINITIONS (PubMed <PubmedData><History><PubMedPubDate> pubstatus):
  received  : date the manuscript was received by the journal (first submission)
  revised   : date the (last) revised manuscript was received
  accepted  : date of acceptance

  submission_to_acceptance   = accepted - received   [days]  <- GOVERNING METRIC
  received_to_revised_proxy  = revised  - received   [days]
      This is NOT time-to-first-decision. It is an UPPER BOUND on it for papers
      that were revised, because it also contains the authors' own revision
      time. It is reported only as an explicitly labelled proxy.

KNOWN LIMITATIONS (stated in the output file and in journal_verification.md):
  * Only journals that deposit History dates into PubMed can be measured this
    way. ASM, IEEE and Microbiology Society titles do not; they are measured
    separately from Europe PMC full-text XML (scripts/epmc_timeline_audit.py).
  * Dates are publisher-deposited and are not independently audited.
  * Desk-rejected and rejected manuscripts are invisible, so these figures
    describe accepted papers only. They are therefore a lower bound on the
    time an author should budget, and they say nothing about acceptance rate.
  * Articles whose "received" date is reset at a revision stage by the
    publisher would be understated. No correction is applied.

Usage:
    python3 scripts/journal_timeline_audit.py out.json [--window "2025/06/01:2026/12/31"]
"""
from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
import xml.etree.ElementTree as ET
from datetime import date, datetime, timezone

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "resistnet-journal-audit"

# (display name, publisher, PubMed [Journal] field value)
JOURNALS: list[tuple[str, str, str]] = [
    ("Briefings in Bioinformatics", "Oxford University Press", "Brief Bioinform"),
    ("Bioinformatics", "Oxford University Press", "Bioinformatics"),
    ("NAR Genomics and Bioinformatics", "Oxford University Press", "NAR Genom Bioinform"),
    ("Bioinformatics Advances", "Oxford University Press", "Bioinform Adv"),
    ("Journal of Antimicrobial Chemotherapy", "Oxford University Press", "J Antimicrob Chemother"),
    ("JAC-Antimicrobial Resistance", "Oxford University Press", "JAC Antimicrob Resist"),
    ("GigaScience", "Oxford University Press", "Gigascience"),
    ("Nucleic Acids Research", "Oxford University Press", "Nucleic Acids Res"),
    ("Computers in Biology and Medicine", "Elsevier", "Comput Biol Med"),
    ("Artificial Intelligence in Medicine", "Elsevier", "Artif Intell Med"),
    ("Journal of Biomedical Informatics", "Elsevier", "J Biomed Inform"),
    ("Computer Methods and Programs in Biomedicine", "Elsevier", "Comput Methods Programs Biomed"),
    ("Computational and Structural Biotechnology Journal", "Elsevier", "Comput Struct Biotechnol J"),
    ("International Journal of Antimicrobial Agents", "Elsevier", "Int J Antimicrob Agents"),
    ("Journal of Global Antimicrobial Resistance", "Elsevier", "J Glob Antimicrob Resist"),
    ("Clinical Microbiology and Infection", "Elsevier", "Clin Microbiol Infect"),
    ("Patterns", "Cell Press (Elsevier)", "Patterns (N Y)"),
    ("Scientific Reports", "Springer Nature", "Sci Rep"),
    ("Communications Biology", "Springer Nature", "Commun Biol"),
    ("npj Antimicrobials and Resistance", "Springer Nature", "NPJ Antimicrob Resist"),
    ("npj Digital Medicine", "Springer Nature", "NPJ Digit Med"),
    ("Genome Medicine", "Springer Nature (BMC)", "Genome Med"),
    ("BMC Bioinformatics", "Springer Nature (BMC)", "BMC Bioinformatics"),
    ("BMC Genomics", "Springer Nature (BMC)", "BMC Genomics"),
    ("BMC Medical Informatics and Decision Making", "Springer Nature (BMC)", "BMC Med Inform Decis Mak"),
    ("Microbiology Spectrum", "ASM", "Microbiol Spectr"),
    ("mSystems", "ASM", "mSystems"),
    ("Journal of Clinical Microbiology", "ASM", "J Clin Microbiol"),
    ("Antimicrobial Agents and Chemotherapy", "ASM", "Antimicrob Agents Chemother"),
    ("IEEE Journal of Biomedical and Health Informatics", "IEEE", "IEEE J Biomed Health Inform"),
    ("Frontiers in Microbiology", "Frontiers", "Front Microbiol"),
    ("Frontiers in Cellular and Infection Microbiology", "Frontiers", "Front Cell Infect Microbiol"),
    ("Frontiers in Bioinformatics", "Frontiers", "Front Bioinform"),
    ("Frontiers in Antibiotics", "Frontiers", "Front Antibiot"),
    ("Frontiers in Medicine", "Frontiers", "Front Med (Lausanne)"),
    ("Frontiers in Public Health", "Frontiers", "Front Public Health"),
    ("Microbial Genomics", "Microbiology Society", "Microb Genom"),
    ("PLOS Computational Biology", "PLOS", "PLoS Comput Biol"),
    ("Journal of Medical Internet Research", "JMIR", "J Med Internet Res"),
    ("Bioinformatics and Biology Insights", "SAGE", "Bioinform Biol Insights"),
    # Included ONLY as a documented reference point for why the speed
    # constraint pulls towards publishers the project rules exclude.
    ("Antibiotics (Basel) [MDPI - EXCLUDED BY PROJECT RULE]", "MDPI", "Antibiotics (Basel)"),
]

EXCLUDE_PTYPES = {
    "editorial", "comment", "published erratum", "retraction of publication",
    "retracted publication", "letter", "correction", "expression of concern",
    "news", "biography", "congress", "introductory journal article",
}


def _session() -> requests.Session:
    s = requests.Session()
    s.headers.update({"User-Agent": f"{TOOL}/1.0"})
    return s


def esearch(s: requests.Session, journal: str, window: str, retmax: int) -> tuple[list[str], int]:
    lo, hi = window.split(":")
    term = f'"{journal}"[Journal] AND ("{lo}"[PDAT] : "{hi}"[PDAT])'
    params = {"db": "pubmed", "term": term, "retmax": retmax,
              "retmode": "json", "sort": "pub_date", "tool": TOOL}
    r = s.get(f"{EUTILS}/esearch.fcgi", params=params, timeout=60)
    r.raise_for_status()
    js = r.json()["esearchresult"]
    return js.get("idlist", []), int(js.get("count", 0))


def efetch(s: requests.Session, pmids: list[str]) -> list[str]:
    out = []
    for i in range(0, len(pmids), 150):
        chunk = pmids[i:i + 150]
        for attempt in range(4):
            try:
                r = s.post(f"{EUTILS}/efetch.fcgi",
                           data={"db": "pubmed", "id": ",".join(chunk),
                                 "retmode": "xml", "tool": TOOL},
                           timeout=120)
                r.raise_for_status()
                out.append(r.text)
                break
            except requests.HTTPError:
                time.sleep(2 ** attempt)
        time.sleep(0.5)
    return out


def parse_history(xml_texts: list[str]) -> list[dict]:
    recs = []
    for txt in xml_texts:
        try:
            root = ET.fromstring(txt)
        except ET.ParseError:
            continue
        for art in root.findall(".//PubmedArticle"):
            pt = [(x.text or "").lower() for x in art.findall(".//PublicationTypeList/PublicationType")]
            doi = next((a.text for a in art.findall(".//ArticleIdList/ArticleId")
                        if a.get("IdType") == "doi"), None)
            pmid_el = art.find(".//PMID")
            hist: dict[str, date] = {}
            for pd in art.findall(".//PubmedData/History/PubMedPubDate"):
                try:
                    hist[pd.get("PubStatus")] = date(int(pd.findtext("Year")),
                                                    int(pd.findtext("Month")),
                                                    int(pd.findtext("Day")))
                except (TypeError, ValueError):
                    continue
            recs.append({"pmid": pmid_el.text if pmid_el is not None else None,
                         "doi": doi, "ptypes": pt,
                         "received": hist.get("received"),
                         "revised": hist.get("revised"),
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


def audit_journal(s, name, publisher, abbrev, window, retmax) -> dict:
    pmids, total = esearch(s, abbrev, window, retmax)
    recs = parse_history(efetch(s, pmids)) if pmids else []
    s2a, s2r, kept = [], [], []
    for rc in recs:
        if any(p in EXCLUDE_PTYPES for p in rc["ptypes"]):
            continue
        if rc["received"] and rc["accepted"]:
            d = (rc["accepted"] - rc["received"]).days
            if 0 < d < 1500:
                s2a.append(d)
                kept.append({"pmid": rc["pmid"], "doi": rc["doi"],
                             "received": rc["received"].isoformat(),
                             "revised": rc["revised"].isoformat() if rc["revised"] else None,
                             "accepted": rc["accepted"].isoformat(),
                             "sub_to_acc_days": d})
        if rc["received"] and rc["revised"]:
            d2 = (rc["revised"] - rc["received"]).days
            if 0 < d2 < 1500:
                s2r.append(d2)
    return {"journal": name, "publisher": publisher, "pubmed_abbrev": abbrev,
            "pubmed_total_in_window": total, "n_records_fetched": len(recs),
            "submission_to_acceptance": describe(s2a),
            "received_to_revised_proxy": describe(s2r),
            "articles": kept}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--window", default="2025/06/01:2026/12/31")
    ap.add_argument("--retmax", type=int, default=400)
    a = ap.parse_args()

    s = _session()
    results = []
    for name, publisher, abbrev in JOURNALS:
        try:
            res = audit_journal(s, name, publisher, abbrev, a.window, a.retmax)
            st = res["submission_to_acceptance"]
            msg = (f"n={st['n']:4d} median={st['median']:6.1f} IQR=[{st['q1']},{st['q3']}] "
                   f"<=45d:{st['pct_le_45']}% <=72d:{st['pct_le_72']}%") if st else \
                  "NO publisher-deposited received/accepted dates in PubMed"
            print(f"{name:58s} {msg}", flush=True)
        except Exception as e:  # noqa: BLE001
            print(f"{name:58s} ERROR {type(e).__name__}: {e}", flush=True)
            res = {"journal": name, "publisher": publisher, "pubmed_abbrev": abbrev, "error": repr(e)}
        results.append(res)
        time.sleep(0.5)

    with open(a.out, "w") as fh:
        json.dump({
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "source": "NCBI PubMed E-utilities; publisher-deposited <History> dates",
            "pubmed_date_window": a.window,
            "metric_definitions": {
                "submission_to_acceptance": "accepted - received (days). GOVERNING METRIC.",
                "received_to_revised_proxy": ("revised - received (days). UPPER BOUND on "
                                              "time-to-first-decision; includes author revision time. "
                                              "NOT a first-decision time."),
            },
            "limitations": [
                "Accepted papers only; rejected and desk-rejected manuscripts are invisible.",
                "Says nothing about acceptance rate.",
                "Publisher-deposited dates are not independently audited.",
                "Journals that do not deposit History dates to PubMed return null.",
            ],
            "results": results,
        }, fh, indent=1)
    print(f"\nwrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
