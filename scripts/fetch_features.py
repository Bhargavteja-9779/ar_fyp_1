#!/usr/bin/env python3
"""
ResistNet -- Phase C: fetch genome features and metadata.

Pulls, for every genome in the cohort:
  * AMR specialty-gene calls (BV-BRC sp_gene, property = Antibiotic Resistance)
  * genome metadata: collection year, MLST, country, host, and the assembly QC
    fields needed for quality filtering and for leakage-controlled splitting

RESUMABLE BY DESIGN. The container this runs in is ephemeral and is reclaimed
after a period of inactivity, so the fetch writes each batch to disk as it
completes and skips genomes already on disk when restarted. A reclaimed
container costs only the batch in flight.

Features are presence/absence of AMR gene calls. This is a deliberately modest
feature set, and its limits are stated in the dataset card: it cannot represent
resistance that arises from point mutations (gyrA/parC for fluoroquinolones,
for instance), because a gene-presence call does not carry variant information.
For the pre-registered measurement that limitation is acceptable, because the
features are held IDENTICAL across every labelling convention, so they cannot
be the source of a difference between conventions. It does mean absolute
performance understates what a mutation-aware feature set would reach, and the
manuscript says so rather than implying these are ceiling numbers.

Writes:
    data/interim/features_amr_genes.jsonl   one line per genome
    data/interim/genome_metadata.jsonl      one line per genome
    data/interim/fetch_features_state.json

Usage:
    python3 scripts/fetch_features.py [--limit N]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from datetime import datetime, timezone

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from data.bvbrc_api import BVBRC, eq  # noqa: E402

OUT = "data/interim"
GENE_FILE = os.path.join(OUT, "features_amr_genes.jsonl")
META_FILE = os.path.join(OUT, "genome_metadata.jsonl")
STATE = os.path.join(OUT, "fetch_features_state.json")

META_FIELDS = [
    "genome_id", "genome_name", "species", "strain", "taxon_id",
    "collection_year", "collection_date", "isolation_country",
    "geographic_group", "host_name", "genome_status", "genome_length",
    "contigs", "contig_n50", "checkm_completeness", "checkm_contamination",
    "mlst", "sequencing_platform", "bioproject_accession", "assembly_accession",
    "sra_accession", "biosample_accession", "public",
]

BATCH = 60


def done_ids(path: str) -> set[str]:
    if not os.path.exists(path):
        return set()
    seen = set()
    with open(path) as fh:
        for line in fh:
            try:
                seen.add(json.loads(line)["genome_id"])
            except Exception:  # noqa: BLE001
                continue
    return seen


def cohort_genomes() -> list[str]:
    """Genomes carrying BOTH a deposited category and a re-interpretable MIC.

    This is the substrate the fixed-genome experiment needs. Genomes outside it
    cannot contribute to the paired comparison, so they are not fetched.
    """
    import csv
    csv.field_size_limit(10 ** 7)
    ids: set[str] = set()
    with open(os.path.join(OUT, "ast_records.csv")) as fh:
        for r in csv.DictReader(fh):
            if (r["resistant_phenotype"].strip()
                    and r["measurement_unit"] == "mg/L"
                    and r["measurement_value"].strip()):
                ids.add(r["genome_id"])
    return sorted(ids)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    targets = cohort_genomes()
    if a.limit:
        targets = targets[: a.limit]
    print(f"cohort: {len(targets)} genomes with both a category and an mg/L MIC")

    api = BVBRC()
    t0 = time.time()

    for label, path, coll, fields, extra in (
        ("metadata", META_FILE, "genome", META_FIELDS, ""),
        ("amr_genes", GENE_FILE, "sp_gene",
         ["genome_id", "gene", "product", "source", "antibiotics", "property"],
         eq("property", "Antibiotic Resistance")),
    ):
        have = done_ids(path)
        todo = [g for g in targets if g not in have]
        print(f"\n[{label}] {len(have)} already on disk, {len(todo)} to fetch")
        if not todo:
            continue
        with open(path, "a") as out:
            for i in range(0, len(todo), BATCH):
                chunk = todo[i:i + BATCH]
                grouped: dict[str, list] = {g: [] for g in chunk}
                try:
                    for row in api.by_genome_ids(coll, chunk, fields,
                                                 extra=extra, batch=BATCH):
                        gid = row.get("genome_id")
                        if gid in grouped:
                            grouped[gid].append(row)
                except Exception as e:  # noqa: BLE001
                    print(f"  batch {i // BATCH} ERROR {e}", flush=True)
                    continue
                for gid, rows in grouped.items():
                    if label == "amr_genes":
                        genes = sorted({r["gene"] for r in rows
                                        if r.get("gene")})
                        rec = {"genome_id": gid, "n_rows": len(rows),
                               "genes": genes,
                               "sources": sorted({r.get("source", "")
                                                  for r in rows})}
                    else:
                        rec = rows[0] if rows else {"genome_id": gid,
                                                    "_missing": True}
                    out.write(json.dumps(rec) + "\n")
                out.flush()
                os.fsync(out.fileno())
                n = min(i + BATCH, len(todo))
                el = time.time() - t0
                rate = n / el if el else 0
                eta = (len(todo) - n) / rate / 3600 if rate else 0
                print(f"  {label} {n}/{len(todo)}  {el / 60:.1f} min elapsed, "
                      f"ETA {eta:.2f} h", flush=True)

    with open(STATE, "w") as fh:
        json.dump({"generated_utc": datetime.now(timezone.utc).isoformat(),
                   "cohort_size": len(targets),
                   "metadata_on_disk": len(done_ids(META_FILE)),
                   "amr_genes_on_disk": len(done_ids(GENE_FILE))}, fh, indent=1)
    print(f"\ndone in {(time.time() - t0) / 60:.1f} min")
    return 0


if __name__ == "__main__":
    sys.exit(main())
