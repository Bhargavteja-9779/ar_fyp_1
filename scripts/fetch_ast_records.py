#!/usr/bin/env python3
"""
ResistNet -- Phase C: fetch the raw AST record table.

Downloads every laboratory-evidence AMR record for the pre-registered
species-antibiotic pairs, exactly as deposited. No filtering, no label
derivation, no de-duplication happens here -- this is the raw substrate, and
every later decision is applied downstream so that each one can be varied and
audited independently.

That separation is the point. The pre-registered design compares labelling
conventions on a fixed genome set, so the conventions must be applied to a
single stored copy of the records rather than baked into the download.

Writes:
    data/interim/ast_records.csv       one row per deposited record
    data/interim/ast_records_manifest.json

Usage:
    python3 scripts/fetch_ast_records.py
"""
from __future__ import annotations

import csv
import json
import os
import sys
from datetime import datetime, timezone

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from data.bvbrc_api import BVBRC, and_, eq, ne  # noqa: E402

OUT_DIR = "data/interim"

#: Pre-registered pairs. Chosen from results/cohort_scope.json on the criteria
#: fixed in the pre-registration: >=200 records carrying both a deposited
#: category and an mg/L MIC, >=3 distinct testing standards, and >=100
#: intermediate records -- so that the label-derivation, cohort-membership and
#: intermediate-convention axes are all measurable on the same data.
#:
#: M. tuberculosis pairs are deliberately EXCLUDED despite large counts: TB
#: susceptibility uses critical concentrations rather than S/I/R breakpoints,
#: the scoping run found 0 intermediate records and frequently 0 testing
#: standards, so the intermediate-convention axis does not exist there. That
#: exclusion is a scope decision, recorded here and in the dataset card.
PAIRS: list[tuple[str, str, list[str]]] = [
    ("562", "Escherichia coli", [
        "ciprofloxacin", "ceftazidime", "piperacillin/tazobactam", "gentamicin",
        "cefepime", "meropenem", "cefotaxime", "ampicillin", "trimethoprim/sulfamethoxazole",
    ]),
    ("573", "Klebsiella pneumoniae", [
        "meropenem", "ciprofloxacin", "gentamicin", "ceftazidime", "amikacin",
        "cefepime", "cefoxitin",
    ]),
    ("1313", "Streptococcus pneumoniae", [
        "penicillin", "tetracycline", "trimethoprim/sulfamethoxazole",
        "erythromycin", "ceftriaxone",
    ]),
    ("485", "Neisseria gonorrhoeae", [
        "penicillin", "tetracycline", "azithromycin", "ciprofloxacin",
    ]),
    ("470", "Acinetobacter baumannii", [
        "meropenem", "ciprofloxacin", "gentamicin", "amikacin",
    ]),
    ("1280", "Staphylococcus aureus", [
        "erythromycin", "ciprofloxacin", "gentamicin", "tetracycline",
    ]),
    ("287", "Pseudomonas aeruginosa", [
        "meropenem", "ciprofloxacin", "gentamicin", "ceftazidime",
    ]),
    ("28901", "Salmonella enterica", [
        "ciprofloxacin", "ampicillin", "tetracycline", "trimethoprim/sulfamethoxazole",
    ]),
]

FIELDS = [
    "genome_id", "genome_name", "taxon_id", "antibiotic", "resistant_phenotype",
    "measurement", "measurement_sign", "measurement_value", "measurement_unit",
    "testing_standard", "testing_standard_year", "laboratory_typing_method",
    "laboratory_typing_platform", "evidence", "pmid", "source",
]


def main() -> int:
    os.makedirs(OUT_DIR, exist_ok=True)
    api = BVBRC()
    lab = eq("evidence", "Laboratory Method")

    all_rows: list[dict] = []
    per_pair: dict[str, dict] = {}

    for taxon, species, drugs in PAIRS:
        for drug in drugs:
            rql = and_(lab, f"eq(taxon_id,{taxon})", eq("antibiotic", drug))
            key = f"{species}|{drug}"
            try:
                rows = api.paginate("genome_amr", rql, FIELDS)
            except Exception as e:  # noqa: BLE001
                per_pair[key] = {"error": repr(e)}
                print(f"  {species:26s} {drug:30s} ERROR {e}", flush=True)
                continue
            for r in rows:
                r.setdefault("taxon_id", taxon)
                r["_species_queried"] = species
            all_rows.extend(rows)
            n_g = len({r.get("genome_id") for r in rows})
            per_pair[key] = {"n_records": len(rows), "n_genomes": n_g}
            print(f"  {species:26s} {drug:30s} records={len(rows):6d} genomes={n_g:6d}",
                  flush=True)

    cols = FIELDS + ["_species_queried"]
    path = os.path.join(OUT_DIR, "ast_records.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in all_rows:
            w.writerow(r)

    # Accession list and manifest go to data/accessions/, which is version
    # controlled; the 56 MB record table stays in data/interim/, which is not.
    # A reader reproduces the table from the accession list plus the script.
    os.makedirs("data/accessions", exist_ok=True)
    genomes = sorted({r["genome_id"] for r in all_rows if r.get("genome_id")})
    with open(os.path.join("data/accessions", "genome_ids.txt"), "w") as fh:
        fh.write("\n".join(genomes) + "\n")

    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source": "BV-BRC Data API, genome_amr collection (public, read-only)",
        "evidence_filter": 'evidence = "Laboratory Method"',
        "note": ("Raw deposited records. No label derivation, no de-duplication, "
                 "no QC filtering applied here -- all of that is downstream, so "
                 "each decision can be varied and audited independently."),
        "tb_exclusion": ("M. tuberculosis excluded: critical concentrations rather "
                         "than S/I/R breakpoints; scoping found 0 intermediate "
                         "records and often 0 testing standards."),
        "n_records": len(all_rows),
        "n_unique_genomes": len(genomes),
        "per_pair": per_pair,
    }
    with open(os.path.join("data/accessions", "ast_records_manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=1)

    print(f"\n{len(all_rows)} records, {len(genomes)} unique genomes")
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
