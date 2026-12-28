#!/usr/bin/env python3
"""
ResistNet -- Phase B/C evidence generator: BV-BRC AST label-provenance audit.

WHY THIS EXISTS
    Essentially every published model in the genome -> AST-phenotype literature is
    trained on the BV-BRC (formerly PATRIC) `genome_amr` table. This script
    characterises what is actually in that table, because two properties of it
    materially affect every such model and are not routinely reported:

    1. CIRCULARITY RISK. `genome_amr` mixes laboratory results with predictions
       already made by a machine learning model. Records carry
       evidence = "Laboratory Method" or "Computational Method", and the latter
       additionally carry `computational_method` (e.g. "AdaBoost Classifier")
       and `computational_method_performance`. A cohort built without filtering
       on `evidence` is partly a set of model outputs, so a model trained on it
       is partly learning to reproduce another model.

    2. LABEL PROVENANCE HETEROGENEITY. Laboratory records differ in breakpoint
       standard (`testing_standard`), standard year (`testing_standard_year`),
       AST method (`laboratory_typing_method`), and whether a raw measurement
       (`measurement`, `measurement_value`, `measurement_sign`,
       `measurement_unit`) is present at all. `testing_standard` is free text
       and contains case variants, multi-standard strings, and at least one
       value that is not a standard.

    The audit is read-only, uses the public BV-BRC Data API, and uses Solr facet
    counts rather than bulk download, so it is cheap and exactly reproducible.

OUTPUT
    A JSON file with every count, plus the exact API queries used, so each number
    in the manuscript can be traced to a query a reader can re-issue.

Usage:
    python3 scripts/bvbrc_ast_audit.py results/bvbrc_ast_audit.json
    python3 scripts/bvbrc_ast_audit.py out.json --species 573 562 28901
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
UA = {"User-Agent": "resistnet-ast-audit/1.0"}

LAB = 'eq(evidence,"Laboratory Method")'
COMP = 'eq(evidence,"Computational Method")'

#: Taxon ids for the WHO priority pathogens most represented in this literature.
DEFAULT_SPECIES = {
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


def _get(s: requests.Session, url: str, headers: dict | None = None) -> requests.Response:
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
    raise last  # type: ignore[misc]


def count(s: requests.Session, rql: str) -> tuple[int, str]:
    """Return (total matching records, the URL used)."""
    url = f"{API}?{rql}&limit(1)" if rql else f"{API}?limit(1)"
    r = _get(s, url, {"Accept": "application/json", "Range": "items=0-0"})
    cr = r.headers.get("content-range", "")
    total = int(cr.rsplit("/", 1)[-1]) if "/" in cr else -1
    return total, url


def facet(s: requests.Session, rql: str, field: str, limit: int = 300) -> tuple[dict, str]:
    """Return (facet counts for `field`, the URL used)."""
    parts = [p for p in (rql, f"limit(1)",
                         f"facet((field,{field}),(mincount,1),(limit,{limit}))",
                         "json(nl,map)") if p]
    url = f"{API}?" + "&".join(parts)
    r = _get(s, url, {"Accept": "application/solr+json"})
    js = r.json()
    return js.get("facet_counts", {}).get("facet_fields", {}).get(field, {}), url


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--species", nargs="*", default=None,
                    help="taxon ids; default = the 11 pathogens in DEFAULT_SPECIES")
    a = ap.parse_args()

    s = requests.Session()
    s.headers.update(UA)
    queries: dict[str, str] = {}
    out: dict = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source": "BV-BRC Data API, genome_amr collection (public, read-only)",
        "api_base": API,
        "note": ("All counts are Solr totals or facet counts returned by the public API. "
                 "Every figure can be re-derived by re-issuing the URL recorded alongside it. "
                 "BV-BRC is a live database: counts will change over time, so the "
                 "generated_utc timestamp is part of the result."),
    }

    # --- 1. Evidence-type split: the circularity hazard -----------------------
    total, queries["total"] = count(s, "")
    n_lab, queries["laboratory"] = count(s, LAB)
    n_comp, queries["computational"] = count(s, COMP)
    out["evidence_split"] = {
        "total_records": total,
        "laboratory_method": n_lab,
        "computational_method": n_comp,
        "other_or_unset": total - n_lab - n_comp,
        "pct_computational": round(100 * n_comp / total, 2) if total > 0 else None,
        "interpretation": (
            "Records with evidence='Computational Method' are predictions produced by a "
            "model (see the computational_method field, e.g. 'AdaBoost Classifier'), not "
            "laboratory AST results. A cohort assembled from genome_amr without filtering "
            "on evidence is therefore substantially composed of model output, and a model "
            "trained on it is in part learning to reproduce another model's predictions."),
    }
    ev_facet, queries["evidence_facet"] = facet(s, "", "evidence")
    out["evidence_facet"] = ev_facet

    comp_methods, queries["computational_method_facet"] = facet(s, COMP, "computational_method")
    out["computational_method_facet"] = comp_methods

    # --- 2. Label provenance heterogeneity, laboratory records only -----------
    prov: dict = {}
    for field in ("testing_standard", "testing_standard_year",
                  "laboratory_typing_method", "laboratory_typing_platform",
                  "measurement_unit", "resistant_phenotype", "antibiotic"):
        try:
            f, q = facet(s, LAB, field)
            prov[field] = f
            queries[f"facet_{field}"] = q
        except Exception as e:  # noqa: BLE001
            prov[field] = {"error": repr(e)}
        time.sleep(0.3)
    out["laboratory_provenance_facets"] = prov

    # --- 3. Raw measurement availability -------------------------------------
    n_meas, queries["lab_with_measurement"] = count(
        s, f'and({LAB},ne(measurement_value,""))')
    out["raw_measurement_availability"] = {
        "laboratory_records": n_lab,
        "with_nonempty_measurement_value": n_meas,
        "pct_with_measurement": round(100 * n_meas / n_lab, 2) if n_lab else None,
        "interpretation": (
            "Records without a raw measurement cannot be re-interpreted under a single "
            "chosen breakpoint standard and version; their categorical label can only be "
            "taken as deposited, whatever standard produced it."),
    }

    # --- 4. Per-species laboratory counts ------------------------------------
    species = {t: DEFAULT_SPECIES.get(t, t) for t in (a.species or DEFAULT_SPECIES)}
    per_sp: dict = {}
    for taxon, name in species.items():
        try:
            n, q = count(s, f'and({LAB},eq(taxon_id,{taxon}))')
            n_m, _ = count(s, f'and({LAB},eq(taxon_id,{taxon}),ne(measurement_value,""))')
            std, _ = facet(s, f'and({LAB},eq(taxon_id,{taxon}))', "testing_standard", 60)
            abx, _ = facet(s, f'and({LAB},eq(taxon_id,{taxon}))', "antibiotic", 120)
            per_sp[name] = {
                "taxon_id": taxon,
                "laboratory_records": n,
                "with_measurement_value": n_m,
                "pct_with_measurement": round(100 * n_m / n, 2) if n else None,
                "n_distinct_antibiotics": len(abx),
                "testing_standard_counts": std,
                "query": q,
            }
            print(f"{name:32s} lab={n:7d} with_MIC={n_m:7d} "
                  f"({per_sp[name]['pct_with_measurement']}%) abx={len(abx)}", flush=True)
        except Exception as e:  # noqa: BLE001
            per_sp[name] = {"taxon_id": taxon, "error": repr(e)}
            print(f"{name:32s} ERROR {e}", flush=True)
        time.sleep(0.4)
    out["per_species_laboratory"] = per_sp

    out["api_queries"] = queries
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)

    es = out["evidence_split"]
    print(f"\ntotal={es['total_records']:,}  laboratory={es['laboratory_method']:,}  "
          f"computational={es['computational_method']:,} "
          f"({es['pct_computational']}% of all records)")
    print(f"raw measurement present on {out['raw_measurement_availability']['pct_with_measurement']}% "
          f"of laboratory records")
    print(f"distinct testing_standard values (laboratory): "
          f"{len(out['laboratory_provenance_facets'].get('testing_standard', {}))}")
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
