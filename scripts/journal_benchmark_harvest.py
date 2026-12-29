#!/usr/bin/env python3
"""What do these two journals actually publish on this topic, recently?

The brief requires benchmarking against recently accepted papers in the chosen
venues rather than against an impression of them. This harvests real records
from CrossRef for both target journals, restricted to the subject area of each
manuscript, and keeps title, DOI, type, dates and page/reference counts.

Nothing here is an acceptance rate. CrossRef lists what was published; it says
nothing about what was rejected, and no inference about acceptance probability
can be drawn from it. What it does support is a comparison of form: how long
these papers are, how many references they carry, and how fast they moved from
submission to publication where the record states it.
"""
from __future__ import annotations

import json
import os
import sys
import time
import urllib.parse
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "benchmark", "journal_corpus.json")

UA = "ResistNet-research-bot/1.0 (academic benchmarking; non-commercial)"
JOURNALS = {
    "Frontiers in Microbiology": "1664-302X",
    "Frontiers in Bioinformatics": "2673-7647",
}
QUERIES = {
    "Frontiers in Microbiology": [
        "antimicrobial resistance machine learning prediction genome",
        "antimicrobial susceptibility prediction genome sequencing",
    ],
    "Frontiers in Bioinformatics": [
        "machine learning genomics benchmark",
        "antimicrobial resistance prediction",
    ],
}
FROM_DATE = "2024-01-01"
ROWS = 50
#: CrossRef rate-limits hard from this environment. Long sleeps are cheaper
#: than the 70-140s backoffs a 429 costs.
SLEEP = 20.0


def fetch(url: str, tries: int = 4):
    """CrossRef rate-limits with HTTP 429; back off rather than hammer it."""
    for attempt in range(tries):
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 429:
                wait = 70 * (attempt + 1)
                print(f"    429; waiting {wait}s", flush=True)
                time.sleep(wait)
                continue
            print(f"    HTTP {e.code}")
            return None
        except Exception as e:  # noqa: BLE001
            print(f"    {type(e).__name__}: {e}")
            time.sleep(10)
    return None


def main() -> int:
    corpus: dict[str, list[dict]] = {}
    for journal, issn in JOURNALS.items():
        seen: dict[str, dict] = {}
        for q in QUERIES[journal]:
            params = urllib.parse.urlencode({
                "query.bibliographic": q,
                "filter": f"from-pub-date:{FROM_DATE},type:journal-article",
                "rows": ROWS,
                #: `select` returned HTTP 400 for this field list, so full
                #: records are fetched and trimmed locally instead.
                "sort": "published", "order": "desc",
            })
            url = f"https://api.crossref.org/journals/{issn}/works?{params}"
            print(f"  [{journal}] {q[:46]}", flush=True)
            d = fetch(url)
            time.sleep(SLEEP)
            if not d:
                continue
            for it in d.get("message", {}).get("items", []):
                doi = it.get("DOI")
                if not doi or doi in seen:
                    continue
                pub = it.get("published", {}).get("date-parts", [[None]])[0]
                seen[doi] = {
                    "doi": doi,
                    "title": (it.get("title") or [""])[0],
                    "published": "-".join(str(x) for x in pub if x),
                    "n_authors": len(it.get("author") or []),
                    "reference_count": it.get("reference-count"),
                    "cited_by": it.get("is-referenced-by-count"),
                    "abstract_chars": len(it.get("abstract") or ""),
                    "matched_query": q,
                }
        corpus[journal] = sorted(seen.values(),
                                 key=lambda r: r["published"], reverse=True)
        print(f"  -> {len(corpus[journal])} unique records\n", flush=True)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump({
            "_description": ("Recently published articles in the two target "
                             "journals, matched on this work's subject area. "
                             "Published records only: this says nothing about "
                             "rejection or acceptance rates."),
            "_source": "CrossRef REST API",
            "from_publication_date": FROM_DATE,
            "queries": QUERIES,
            "n_by_journal": {k: len(v) for k, v in corpus.items()},
            "corpus": corpus,
        }, fh, indent=1, sort_keys=True)
    print(f"wrote {OUT}")
    for k, v in corpus.items():
        print(f"  {k}: {len(v)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
