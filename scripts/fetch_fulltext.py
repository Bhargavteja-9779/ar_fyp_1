#!/usr/bin/env python3
"""
ResistNet -- Phase B helper.

Fetches open-access full text for a list of PMCIDs from NCBI E-utilities and
writes one plain-text file per paper, so that prior-art claims and reported
performance numbers are read from the paper itself rather than from a search
snippet.

Usage:
    python3 scripts/fetch_fulltext.py OUTDIR PMC11070729 PMC6743791 ...
"""
from __future__ import annotations

import re
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "resistnet-fulltext"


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


def xml_to_text(xml: str) -> str:
    try:
        root = ET.fromstring(xml.encode())
    except ET.ParseError:
        return ""
    chunks: list[str] = []

    def walk(el, depth=0):
        tag = el.tag.split("}")[-1]
        if tag in ("ref-list", "journal-meta", "funding-group"):
            return
        if tag == "title" and el.text:
            chunks.append("\n\n### " + "".join(el.itertext()).strip())
            return
        if tag in ("p", "abstract", "caption", "td", "th"):
            txt = " ".join("".join(el.itertext()).split())
            if txt:
                chunks.append(txt)
            return
        for ch in el:
            walk(ch, depth + 1)

    walk(root)
    out = "\n\n".join(chunks)
    return re.sub(r"\n{3,}", "\n\n", out)


def main() -> int:
    outdir = Path(sys.argv[1])
    outdir.mkdir(parents=True, exist_ok=True)
    ids = sys.argv[2:]
    s = requests.Session()
    s.headers.update({"User-Agent": f"{TOOL}/1.0"})
    for pmcid in ids:
        try:
            r = _get(s, f"{EUTILS}/efetch.fcgi",
                     params={"db": "pmc", "id": pmcid.replace("PMC", ""),
                             "retmode": "xml", "tool": TOOL})
            txt = xml_to_text(r.text)
            if len(txt) < 500:
                print(f"{pmcid}: only {len(txt)} chars extracted "
                      f"(likely abstract-only / not OA full text)", flush=True)
            (outdir / f"{pmcid}.txt").write_text(txt)
            print(f"{pmcid}: {len(txt):,} chars -> {outdir / (pmcid + '.txt')}", flush=True)
        except Exception as e:  # noqa: BLE001
            print(f"{pmcid}: ERROR {type(e).__name__}: {e}", flush=True)
        time.sleep(0.6)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
