#!/usr/bin/env python3
"""
ResistNet -- Phase C: cohort scoping.

Determines which species-antibiotic pairs can actually support the
pre-registered design, given that the core experiment (E2) requires a FIXED
GENOME SET on which every labelling convention is defined. A pair is only usable
if it has enough genomes that carry BOTH:
  * a deposited categorical phenotype, and
  * a usable quantitative MIC that can be re-interpreted under a chosen standard.

For each species-antibiotic pair this reports:
  n_lab                 laboratory-evidence records
  n_with_mic            records with a non-empty measurement_value
  n_mic_mgL             records with measurement_unit = mg/L (re-interpretable)
  n_with_category       records with a non-empty resistant_phenotype
  n_both                records with BOTH a category and an mg/L MIC  <-- the
                        quantity that governs feasibility of E2
  standards             testing_standard distribution
  phenotypes            resistant_phenotype distribution

Counts are records, not genomes; a genome may contribute more than one record,
so these are upper bounds on genome counts. Genome-level de-duplication happens
in the cohort builder, not here.

Read-only. Uses the public BV-BRC Data API.

Usage:
    python3 scripts/bvbrc_cohort_scope.py results/cohort_scope.json
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.parse
from datetime import datetime, timezone

import requests

API = "https://www.bv-brc.org/api/genome_amr/"
UA = {"User-Agent": "resistnet-cohort-scope/1.0"}
LAB = 'eq(evidence,"Laboratory Method")'


def q(value: str) -> str:
    """URL-encode an RQL string value.

    BV-BRC RQL treats '/' as a path separator, so an unencoded value such as
    'mg/L' or 'trimethoprim/sulfamethoxazole' silently matches NOTHING rather
    than erroring. That produced a run in which every mg/L filter and every
    antibiotic containing a slash returned zero. Always pass values through
    this function.
    """
    return urllib.parse.quote(str(value), safe="")

SPECIES = {
    "562": "Escherichia coli",
    "573": "Klebsiella pneumoniae",
    "28901": "Salmonella enterica",
    "1280": "Staphylococcus aureus",
    "287": "Pseudomonas aeruginosa",
    "470": "Acinetobacter baumannii",
    "485": "Neisseria gonorrhoeae",
    "1773": "Mycobacterium tuberculosis",
    "1313": "Streptococcus pneumoniae",
    "197": "Campylobacter jejuni",
    "1352": "Enterococcus faecium",
}

#: minimum records with BOTH a category and a re-interpretable MIC for a pair to
#: be considered for the core experiment. Fixed before any result is seen.
MIN_BOTH = 200


def _get(s, url, headers=None):
    last = None
    for attempt in range(5):
        try:
            r = s.get(url, headers=headers or {}, timeout=180)
            if r.status_code in (429, 500, 502, 503, 504):
                last = requests.HTTPError(str(r.status_code))
                time.sleep(2 ** attempt + 1)
                continue
            r.raise_for_status()
            return r
        except (requests.Timeout, requests.ConnectionError, requests.HTTPError) as e:
            last = e
            time.sleep(2 ** attempt + 1)
    raise last


def count(s, rql):
    r = _get(s, f"{API}?{rql}&limit(1)",
             {"Accept": "application/json", "Range": "items=0-0"})
    cr = r.headers.get("content-range", "")
    return int(cr.rsplit("/", 1)[-1]) if "/" in cr else -1


def facet(s, rql, field, limit=200):
    url = (f"{API}?{rql}&limit(1)"
           f"&facet((field,{field}),(mincount,1),(limit,{limit}))&json(nl,map)")
    r = _get(s, url, {"Accept": "application/solr+json"})
    return r.json().get("facet_counts", {}).get("facet_fields", {}).get(field, {})


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--top-antibiotics", type=int, default=14,
                    help="how many of the most-represented antibiotics to profile per species")
    a = ap.parse_args()

    s = requests.Session()
    s.headers.update(UA)
    results: dict = {}
    usable: list[dict] = []

    for taxon, name in SPECIES.items():
        base = f'and({LAB},eq(taxon_id,{taxon}))'
        try:
            abx = facet(s, base, "antibiotic", 200)
        except Exception as e:  # noqa: BLE001
            results[name] = {"error": repr(e)}
            print(f"{name}: ERROR {e}", flush=True)
            continue
        top = sorted(abx.items(), key=lambda kv: -kv[1])[: a.top_antibiotics]
        per_abx: dict = {}
        print(f"\n=== {name} (taxon {taxon}) — {len(abx)} antibiotics", flush=True)
        for drug, n_lab in top:
            dq = q(drug)
            dbase = f'and({LAB},eq(taxon_id,{taxon}),eq(antibiotic,"{dq}"))'
            try:
                n_mic = count(s, f'and({dbase[4:-1]},ne(measurement_value,""))')
                n_mgl = count(s, f'and({dbase[4:-1]},eq(measurement_unit,"{q("mg/L")}"))')
                n_cat = count(s, f'and({dbase[4:-1]},ne(resistant_phenotype,""))')
                n_both = count(s, f'and({dbase[4:-1]},eq(measurement_unit,"{q("mg/L")}"),'
                                  f'ne(resistant_phenotype,""))')
                std = facet(s, dbase, "testing_standard", 60)
                phen = facet(s, dbase, "resistant_phenotype", 20)
                rec = {"n_lab": n_lab, "n_with_mic": n_mic, "n_mic_mgL": n_mgl,
                       "n_with_category": n_cat, "n_both": n_both,
                       "standards": std, "phenotypes": phen}
                per_abx[drug] = rec
                flag = "USABLE" if n_both >= MIN_BOTH else ""
                print(f"  {drug:34s} lab={n_lab:6d} mic={n_mic:6d} mgL={n_mgl:6d} "
                      f"cat={n_cat:6d} both={n_both:6d} {flag}", flush=True)
                if n_both >= MIN_BOTH:
                    usable.append({"species": name, "taxon_id": taxon, "antibiotic": drug,
                                   "n_both": n_both, "n_lab": n_lab,
                                   "n_intermediate": phen.get("Intermediate", 0),
                                   "n_standards": len(std)})
            except Exception as e:  # noqa: BLE001
                per_abx[drug] = {"n_lab": n_lab, "error": repr(e)}
                print(f"  {drug:34s} ERROR {e}", flush=True)
            time.sleep(0.25)
        results[name] = {"taxon_id": taxon, "n_antibiotics": len(abx),
                         "antibiotic_record_counts": abx, "profiled": per_abx}

    usable.sort(key=lambda r: -r["n_both"])
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source": "BV-BRC Data API, genome_amr collection (public, read-only)",
        "evidence_filter": 'evidence = "Laboratory Method" (non-laboratory records excluded)',
        "min_both_threshold": MIN_BOTH,
        "threshold_note": ("MIN_BOTH was fixed before any count was seen. It is the minimum "
                           "number of records carrying BOTH a deposited category AND an mg/L "
                           "MIC, which is what the fixed-genome paired decomposition (E2) "
                           "requires."),
        "caveats": [
            "Counts are RECORDS, not genomes; one genome may contribute several records.",
            "These are upper bounds on genome counts; genome-level de-duplication happens in "
            "the cohort builder.",
            "BV-BRC is a live database; counts move over time. The timestamp is part of the "
            "result.",
            "measurement_unit='mg/L' is used as the re-interpretability filter; records in "
            "other units or with no unit are not counted as re-interpretable.",
        ],
        "usable_pairs": usable,
        "per_species": results,
    }
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)

    print(f"\n{len(usable)} species-antibiotic pairs with >= {MIN_BOTH} dual-labelled records")
    for u in usable[:25]:
        print(f"  {u['species']:28s} {u['antibiotic']:28s} both={u['n_both']:6d} "
              f"I={u['n_intermediate']:5d} standards={u['n_standards']}")
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
