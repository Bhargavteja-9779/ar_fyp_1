#!/usr/bin/env python3
"""Recover the gene -> antibiotics mapping needed for the catalogue baseline.

The catalogue-based baseline is pre-registered as baseline 2, the clinical
incumbent, and it is the comparator a reviewer in this field will look for
first. Implementing it needs a mapping from each called resistance gene to the
antibiotics that gene is held to affect.

That mapping was already retrieved from the archive's specialty-gene collection
during feature extraction -- `antibiotics` was among the selected fields -- but
the aggregation step kept only the gene symbol per genome and discarded it. This
script recovers it WITHOUT re-fetching everything, by walking genomes in batches
and stopping as soon as every gene in the local feature set has been resolved.
Coverage is tracked explicitly and any gene that is never resolved is reported
rather than silently treated as affecting nothing.

The mapping is a property of the reference catalogue, not of any genome, so
reading it from a subset of genomes is sound; what would not be sound is
assuming the subset covers every gene, which is why this script verifies
coverage instead of sampling.

Usage: python3 -I scripts/fetch_gene_drug_map.py [--max-genomes 4000]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))

from data.bvbrc_api import BVBRC, eq  # noqa: E402

GENE_FILE = "data/interim/features_amr_genes.jsonl"
OUT = "data/reference/gene_drug_map.json"
BATCH = 60


def local_genes() -> tuple[set[str], list[str]]:
    genes: set[str] = set()
    gids: list[str] = []
    with open(GENE_FILE, encoding="utf-8") as fh:
        for line in fh:
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            g = d.get("genes") or []
            if g:
                gids.append(d["genome_id"])
                genes.update(g)
    # Round-robin across species, not file order. The gene catalogue is
    # strongly species-specific, and this file is ordered by genome_id, so the
    # leading genomes are nearly all one organism: walking it in order resolved
    # 171 of 1,307 genes and then plateaued. The prefix of a genome_id before
    # the dot is its species taxon id, which is enough to interleave.
    by_taxon: dict[str, list[str]] = {}
    for g in gids:
        by_taxon.setdefault(g.split(".")[0], []).append(g)
    order: list[str] = []
    streams = list(by_taxon.values())
    i = 0
    while any(i < len(s) for s in streams):
        for s in streams:
            if i < len(s):
                order.append(s[i])
        i += 1
    print(f"  interleaving {len(streams)} species taxa: "
          + ", ".join(f"{k}={len(v)}" for k, v in sorted(by_taxon.items())))
    return genes, order


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-genomes", type=int, default=4000)
    a = ap.parse_args()

    want, gids = local_genes()
    print(f"{len(want):,} distinct genes to resolve, "
          f"{len(gids):,} genomes carry at least one", flush=True)

    api = BVBRC()
    mapping: dict[str, set[str]] = {}
    seen_rows = 0
    t0 = time.time()

    todo = gids[: a.max_genomes]
    for i in range(0, len(todo), BATCH):
        chunk = todo[i:i + BATCH]
        try:
            for row in api.by_genome_ids(
                    "sp_gene", chunk, ["gene", "antibiotics"],
                    extra=eq("property", "Antibiotic Resistance"), batch=BATCH):
                seen_rows += 1
                g = row.get("gene")
                if not g:
                    continue
                abx = row.get("antibiotics") or []
                if isinstance(abx, str):
                    abx = [abx]
                mapping.setdefault(g, set()).update(
                    x.strip().lower() for x in abx if x and x.strip())
        except Exception as e:  # noqa: BLE001
            print(f"  batch {i // BATCH} ERROR {e}", flush=True)
            continue

        resolved = len(want & set(mapping))
        print(f"  genomes {min(i + BATCH, len(todo))}/{len(todo)}  "
              f"rows {seen_rows:,}  genes resolved {resolved}/{len(want)}  "
              f"{time.time() - t0:.0f}s", flush=True)
        if resolved >= len(want):
            print("  every local gene resolved; stopping early", flush=True)
            break

    unresolved = sorted(want - set(mapping))
    # A gene present in the mapping but with an EMPTY antibiotic list is a
    # different case from an unresolved one: the archive knows the gene and
    # attributes no antibiotic to it. The baseline must treat it as affecting
    # nothing, and that must be visible rather than conflated with a miss.
    empty = sorted(g for g in want
                   if g in mapping and not mapping[g])

    out = {
        "_description": (
            "Gene -> antibiotics mapping for the catalogue baseline, read from "
            "the archive's specialty-gene collection. Generated by "
            "scripts/fetch_gene_drug_map.py."
        ),
        "n_genes_in_local_features": len(want),
        "n_genes_resolved": len(want & set(mapping)),
        "n_genes_unresolved": len(unresolved),
        "n_genes_resolved_but_no_antibiotic_attributed": len(empty),
        "genes_unresolved": unresolved,
        "genes_with_no_antibiotic_attributed": empty,
        "n_sp_gene_rows_read": seen_rows,
        "map": {g: sorted(v) for g, v in sorted(mapping.items()) if g in want},
    }

    os.makedirs("data/reference", exist_ok=True)
    tmp = OUT + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
        fh.write("\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, OUT)

    print(f"\nresolved {out['n_genes_resolved']:,}/{len(want):,} genes")
    print(f"  unresolved: {len(unresolved)}")
    print(f"  resolved but no antibiotic attributed: {len(empty)}")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
