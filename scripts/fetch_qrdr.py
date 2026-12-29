#!/usr/bin/env python3
"""Fetch gyrA and parC proteins and call the QRDR substitutions.

WHY THIS EXISTS. The gene presence/absence features used elsewhere in this
project cannot represent point-mutation resistance, and fluoroquinolone
resistance is largely conferred by point mutations in the
quinolone-resistance-determining region (QRDR) of gyrA and parC. Every
fluoroquinolone result in the main analysis is therefore measured with a
representation that is blind to the dominant mechanism. This closes that gap
for the three qualifying ciprofloxacin cohorts.

WHY NOT RGI. Calling mutations the usual way means downloading ~6,300
assemblies and running a resistance-gene identifier over them: tens of
gigabytes and on the order of a hundred CPU-hours here. Instead this asks the
archive for the two proteins directly, deduplicates them by sequence hash
(many genomes share an allele), and reads the residues off.

HOW THE POSITIONS ARE FOUND, which is the part that could silently go wrong.
Indexing by absolute position would break on any allele with an indel or a
different start codon. Instead each sequence is anchored on the motif HPHGD,
which is highly conserved in both proteins and sits immediately before the
QRDR. In the E. coli K-12 reference the anchor ends at residue 82 of gyrA and
residue 79 of parC, so the two codons of interest are at anchor+5 and anchor+9
in both. A sequence without exactly one anchor occurrence is recorded as
uncallable rather than guessed at.

NOT COVERED, and stated because it bounds the result: gyrB and parE carry
their own QRDRs, lack this anchor, and contribute far less to fluoroquinolone
resistance. Efflux and plasmid-mediated quinolone resistance are also outside
this feature set.
"""
from __future__ import annotations

import json
import os
import sys
import time
import urllib.parse
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IDS = os.path.join(ROOT, "data", "interim", "qrdr_genome_ids.txt")
FEAT = os.path.join(ROOT, "data", "interim", "qrdr_features.jsonl")
SEQS = os.path.join(ROOT, "data", "interim", "qrdr_sequences.json")
OUT = os.path.join(ROOT, "data", "interim", "qrdr_calls.jsonl")

API = "https://www.bv-brc.org/api"
UA = "ResistNet-research-bot/1.0 (academic; non-commercial)"
GENES = ["gyrA", "parC"]
#: Most genomes in these cohorts are RAST-annotated and carry NO gene symbol
#: at all -- only a product string. Querying `gene` returned data for 211 of
#: the first 2,460 genomes and nothing for the rest, which looks exactly like
#: "the archive has no gyrA" and is not. Matching the product with a wildcard
#: reaches both annotation styles. The patterns were checked against genomes
#: of all three species and do not pick up subunit B.
PRODUCT_PATTERN = {
    "gyrA": "*gyrase*subunit*A*",
    "parC": "*opoisomerase*IV*subunit*A*",
}
#: A sanity bound on what the pattern returned, in residues. gyrA runs ~875
#: and parC ~752 in these species; anything far outside is not the protein
#: wanted and is dropped rather than called.
LENGTH_RANGE = {"gyrA": (780, 960), "parC": (660, 840)}
BATCH = 60
ANCHOR = "HPHGD"
#: offsets from the start of the anchor to the two QRDR codons
OFFSETS = {"gyrA": (5, 9), "parC": (5, 9)}
#: reference (wild-type, susceptible) residues, E. coli K-12 numbering
WILDTYPE = {"gyrA": ("S", "D"), "parC": ("S", "E")}
POSITIONS = {"gyrA": (83, 87), "parC": (80, 84)}


def get(path, query, tries=4):
    url = f"{API}/{path}/?{query}"
    for attempt in range(tries):
        req = urllib.request.Request(
            url, headers={"Accept": "application/json", "User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:  # noqa: BLE001
            if attempt == tries - 1:
                print(f"    give up: {type(e).__name__}", flush=True)
                return None
            time.sleep(5 * (attempt + 1))
    return None


def load_done(path, key):
    done = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                try:
                    d = json.loads(line)
                except json.JSONDecodeError:
                    continue
                done[d[key]] = d
    return done


_seen_any_rows = [False]


def step_features(gids):
    """genome_id -> {gene: md5}. Resumable."""
    done = load_done(FEAT, "genome_id")
    todo = [g for g in gids if g not in done]
    print(f"features: {len(done)} cached, {len(todo)} to fetch", flush=True)
    with open(FEAT, "a", encoding="utf-8") as fh:
        for i in range(0, len(todo), BATCH):
            chunk = todo[i:i + BATCH]
            #: RQL must go through raw. urlencode percent-encodes the
            #: parentheses and commas that ARE the query language, and the
            #: archive answers such a request with an empty result set and
            #: no error -- which is exactly the silent-failure mode this
            #: project's second paper is about. Genome ids and the patterns
            #: are bare characters, so nothing here needs escaping; a value
            #: containing a solidus would.
            by = {g: {} for g in chunk}
            for gene in GENES:
                q = ("in(genome_id,(%s))&eq(product,%s)"
                     "&eq(feature_type,CDS)"
                     "&select(genome_id,product,aa_sequence_md5,aa_length)"
                     "&limit(5000)" % (",".join(chunk),
                                       PRODUCT_PATTERN[gene]))
                rows = get("genome_feature", q) or []
                if rows:
                    _seen_any_rows[0] = True
                lo, hi = LENGTH_RANGE[gene]
                for r in rows:
                    gid, md5 = r.get("genome_id"), r.get("aa_sequence_md5")
                    try:
                        ln = int(r.get("aa_length") or 0)
                    except (TypeError, ValueError):
                        continue
                    if gid in by and md5 and lo <= ln <= hi:
                        by[gid].setdefault(gene, set()).add(md5)
                time.sleep(0.3)
            if not _seen_any_rows[0]:
                raise SystemExit(
                    "the first batch returned no rows at all. That is a "
                    "broken query, not an archive without gyrA -- check the "
                    "RQL before trusting an empty result.")
            by = {g: {k: sorted(v) for k, v in d.items()}
                  for g, d in by.items()}
            for gid in chunk:
                fh.write(json.dumps({"genome_id": gid,
                                     "md5": by.get(gid, {})}) + "\n")
            fh.flush()
            if (i // BATCH) % 10 == 0:
                print(f"  {i + len(chunk)}/{len(todo)}", flush=True)
            time.sleep(0.4)
    return load_done(FEAT, "genome_id")


def step_sequences(feats):
    need = set()
    for d in feats.values():
        for v in d["md5"].values():
            need.update([v] if isinstance(v, str) else v)
    cache = {}
    if os.path.exists(SEQS):
        with open(SEQS, encoding="utf-8") as fh:
            cache = json.load(fh)
    todo = sorted(need - set(cache))
    print(f"sequences: {len(cache)} cached, {len(todo)} unique to fetch",
          flush=True)
    for i in range(0, len(todo), 40):
        chunk = todo[i:i + 40]
        q = ("in(md5,(%s))&select(md5,sequence)&limit(500)"
             % ",".join(chunk))
        for r in (get("feature_sequence", q) or []):
            if r.get("md5") and r.get("sequence"):
                cache[r["md5"]] = r["sequence"]
        if (i // 40) % 10 == 0:
            print(f"  {i + len(chunk)}/{len(todo)}", flush=True)
            with open(SEQS, "w", encoding="utf-8") as fh:
                json.dump(cache, fh)
        time.sleep(0.4)
    with open(SEQS, "w", encoding="utf-8") as fh:
        json.dump(cache, fh)
    return cache


def call_residues(gene, seq):
    """Return (res1, res2) or None if the sequence cannot be called."""
    if not seq or seq.count(ANCHOR) != 1:
        return None
    a = seq.index(ANCHOR)
    o1, o2 = OFFSETS[gene]
    if a + o2 >= len(seq):
        return None
    return seq[a + o1], seq[a + o2]


def main() -> int:
    with open(IDS, encoding="utf-8") as fh:
        gids = [x.strip() for x in fh if x.strip()]
    print(f"{len(gids)} genomes")

    feats = step_features(gids)
    seqs = step_sequences(feats)

    stats = {"n": 0, "uncallable": 0, "missing_gene": 0, "ambiguous": 0}
    with open(OUT, "w", encoding="utf-8") as fh:
        for gid in gids:
            rec = feats.get(gid, {"md5": {}})
            out = {"genome_id": gid, "subs": [], "called": {}}
            for gene in GENES:
                md5s = rec["md5"].get(gene) or []
                if isinstance(md5s, str):
                    md5s = [md5s]
                if not md5s:
                    stats["missing_gene"] += 1
                    out["called"][gene] = None
                    continue
                #: Several genomes carry the same protein under two product
                #: strings. Call each copy and require them to agree; a
                #: genome whose copies disagree is a genuine ambiguity and
                #: is left uncalled rather than resolved by picking one.
                calls = {call_residues(gene, seqs.get(m)) for m in md5s}
                calls.discard(None)
                if len(calls) != 1:
                    stats["ambiguous" if len(calls) > 1
                          else "uncallable"] += 1
                    out["called"][gene] = None
                    continue
                res = calls.pop()
                wt, pos = WILDTYPE[gene], POSITIONS[gene]
                out["called"][gene] = "".join(res)
                for k in (0, 1):
                    if res[k] != wt[k]:
                        out["subs"].append(
                            f"{gene}_{wt[k]}{pos[k]}{res[k]}")
            stats["n"] += 1
            fh.write(json.dumps(out) + "\n")
    print(f"\nwrote {OUT}")
    print(f"  genomes {stats['n']}, uncallable {stats['uncallable']}, "
          f"gene absent {stats['missing_gene']}, "
          f"copies disagree {stats['ambiguous']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
