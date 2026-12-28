#!/usr/bin/env python3
"""Build the catalogue baseline's gene set for each antibiotic.

Baseline 2 of the pre-registration is the catalogue lookup -- the clinical
incumbent -- which predicts Resistant where the genome carries a known
determinant for the drug under test. This script resolves, for each antibiotic
in the AST records, the set of called genes that count as such a determinant.

ONLY ACQUIRED DETERMINANTS COUNT, AND THAT IS THE WHOLE DIFFICULTY.
A first version of this script attributed every gene the archive associates with
a drug, and the result was a baseline that called 99% of genomes resistant to
ciprofloxacin. The reason is that the archive's gene calls include
point-mutation targets (gyrA, gyrB, parC, 16S, 23S) and intrinsic efflux pumps
and regulators (acrA, acrR, marR, soxS, emrAB, tolC). Those are associated with
resistance because a MUTATION in them, or their overexpression, confers it --
not because they are present. Every wild-type isolate carries them. Counting
presence as a determinant produces a baseline that is not the clinical
incumbent but a straw man, and the protocol forbids a weakened baseline.

Within-genome prevalence does not separate the two either: gyrA is called in
only 60% of this study's E. coli because annotation coverage is incomplete, not
because 40% of E. coli lack a DNA gyrase. A prevalence threshold would
therefore cut on annotation coverage rather than on biology.

The separation is instead taken from the authority that makes it: NCBI's
AMRFinderPlus Reference Gene Catalog, which is the catalogue the incumbent tool
actually uses. It labels every entry with a `subtype`, distinguishing acquired
resistance genes (`AMR`) from point mutations (`POINT`, `POINT_DISRUPT`), and
carries a controlled `class`/`subclass` drug attribution. Only `type = AMR` and
`subtype = AMR` entries are admitted here.

INPUTS, both passed as PATH ARGUMENTS because they are downloaded third-party
data kept outside the source tree:
  1. ReferenceGeneCatalog.txt -- https://ftp.ncbi.nlm.nih.gov/pathogen/
     Antimicrobial_resistance/AMRFinderPlus/database/latest/ReferenceGeneCatalog.txt
  2. antimicrobials.txt (AMR R package), for drug -> synonym and class terms --
     https://raw.githubusercontent.com/msberends/AMR/main/data-raw/datasets/antimicrobials.txt

Usage:
    python3 -I scripts/build_catalogue_rule.py REFGENECATALOG ANTIMICROBIALS
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
from collections import defaultdict

RECORDS = "data/interim/ast_records.csv"
GENE_FILE = "data/interim/features_amr_genes.jsonl"
OUT = "data/reference/catalogue_rule.json"

#: Archive drug names absent verbatim from the drug table, mapped to the table's
#: own name. Each is a naming difference, not a substitution of one agent for
#: another, and each is listed individually so no silent aliasing can occur.
#:
#: penicillin -> benzylpenicillin: reports name the agent "penicillin"; for the
#: organisms tested here that agent is penicillin G, whose systematic name in
#: the drug table is benzylpenicillin. Without this the S. pneumoniae penicillin
#: cohort, one of the largest in the study, would silently have no baseline.
ALIASES = {"penicillin": "benzylpenicillin"}

#: Carriage ceiling, in percent of annotated genomes, above which a gene matched
#: ONLY through beta-lactamase prefix-stripping is rejected as an intrinsic gene
#: rather than an acquired determinant. See the carriage guard in acq_terms.
MAX_CARRIAGE_PCT_FOR_AMBIGUOUS = 20.0

#: Drug-class terms too coarse to attribute a gene to a specific agent. A gene
#: whose subclass is only the generic parent class is "active against this class,
#: agent unspecified".
GENERIC_CLASS_TERMS = {"beta lactam", "cephalosporin", "aminoglycoside",
                       "macrolide", "quinolone", "tetracycline"}

#: THE ONE DOCUMENTED EXCEPTION, and the reason for it.
#: Carbapenemase activity is specifically annotated in the catalogue (subclass
#: CARBAPENEM, 1,772 entries). A gene annotated only as generic BETA-LACTAM is
#: therefore a beta-lactamase that the curators did NOT judge to be a
#: carbapenemase -- TEM-1, for instance, hydrolyses ampicillin and not
#: meropenem. Attributing generic beta-lactam genes to carbapenems would call
#: almost every Enterobacterales isolate meropenem-resistant. So for carbapenems
#: alone, the generic parent term does not count; only a specific carbapenem
#: attribution does.
NO_GENERIC_PARENT_FOR = {"carbapenem"}


def norm(s: str) -> str:
    """Normalise a drug, class or gene term for comparison."""
    s = (s or "").strip().strip('"').lower()
    s = re.sub(r"[-/_,]+", " ", s)
    s = re.sub(r"\s+", " ", s).strip()
    if len(s) > 4 and s.endswith("s"):
        s = s[:-1]
    return s


def gene_key(s: str) -> str:
    """Normalise a gene symbol: case and separators only, structure preserved."""
    return re.sub(r"[\s_]+", "", (s or "").strip().strip('"').lower())


def gene_keys(s: str) -> set[str]:
    """Every form under which one gene symbol may be written.

    The archive mixes two naming conventions for the same determinant. It
    carries both `blaCTX-M` (the NDARO/PATRIC style, which matches the NCBI
    catalogue directly) and `CTX-M-15` and `CTX-M family` (the CARD style, which
    does not). Matching on the literal string alone found the first and missed
    the second, so the dominant ESBL family in Enterobacterales was invisible to
    the beta-lactam baseline while a handful of other beta-lactamases were not.

    This returns the literal key, the key with a trailing "family" dropped, and
    the key with a leading beta-lactamase prefix dropped, so that the two
    conventions meet.
    """
    out = _literal_keys(s) | _stripped_keys(s)
    out.discard("")
    return out


def _literal_keys(s: str) -> set[str]:
    """Keys that identify the gene without guessing: the symbol, and the symbol
    with a trailing "family" dropped."""
    base = gene_key(s)
    out = {base}
    if base.endswith("family"):
        out.add(base[: -len("family")])
    out.discard("")
    return out


def _stripped_keys(s: str) -> set[str]:
    """Keys obtained by dropping a leading beta-lactamase `bla` prefix.

    These are AMBIGUOUS and are guarded downstream. Short gene symbols collide:
    the catalogue contains a genuine carbapenemase named blaCRP, so the
    archive's intrinsic cAMP receptor protein regulator `CRP` matches it once
    the prefix is dropped. Names alone cannot separate the two.
    """
    out: set[str] = set()
    for k in _literal_keys(s):
        if k.startswith("bla") and len(k) > 4:
            out.add(k[3:])
    out.discard("")
    return out


def load_catalogue(path: str) -> tuple[dict[str, set[str]], set[str], dict]:
    """Acquired gene -> drug terms; plus the point-mutation gene set."""
    acquired: dict[str, set[str]] = defaultdict(set)
    acquired_ambiguous: dict[str, set[str]] = defaultdict(set)
    point: set[str] = set()
    counts = defaultdict(int)
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            counts[f"{r.get('type')}/{r.get('subtype')}"] += 1
            raws = [r.get("gene_family"), r.get("allele"),
                    *(r.get("synonyms") or "").split(",")]
            lit: set[str] = set()
            amb: set[str] = set()
            for raw in raws:
                if raw and raw.strip():
                    lit |= _literal_keys(raw)
                    amb |= _stripped_keys(raw)
            amb -= lit
            if r.get("type") == "AMR" and r.get("subtype") == "AMR":
                sub = (r.get("subclass") or "").strip()
                cls = (r.get("class") or "").strip()
                tokens = {norm(t) for t in (sub or cls).split("/") if t.strip()}
                for nm in lit:
                    acquired[nm].update(tokens)
                for nm in amb:
                    acquired_ambiguous[nm].update(tokens)
            elif r.get("subtype") in ("POINT", "POINT_DISRUPT"):
                point |= lit | amb
    return (dict(acquired), dict(acquired_ambiguous), point, dict(counts))


def drug_terms(path: str) -> dict[str, set[str]]:
    out: dict[str, set[str]] = {}
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t", quotechar='"'):
            name = (r.get("name") or "").strip().strip('"')
            if not name:
                continue
            terms = {norm(name)}
            for field in ("group", "atc_group1", "atc_group2"):
                for part in (r.get(field) or "").strip('"').split(","):
                    if part.strip():
                        terms.add(norm(part))
            for syn in (r.get("synonyms") or "").strip('"').split(","):
                if syn.strip():
                    terms.add(norm(syn))
            terms.discard("")
            out[norm(name)] = terms
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("refgenecatalog")
    ap.add_argument("antimicrobials")
    a = ap.parse_args()

    acquired, acquired_ambiguous, point, type_counts = load_catalogue(
        a.refgenecatalog)
    terms_by_drug = drug_terms(a.antimicrobials)
    print(f"catalogue: {len(acquired):,} acquired gene names, "
          f"{len(point):,} point-mutation gene names", flush=True)

    archive_genes: set[str] = set()
    carriage: dict[str, int] = defaultdict(int)
    n_annotated = 0
    with open(GENE_FILE, encoding="utf-8") as fh:
        for line in fh:
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            g = d.get("genes") or []
            archive_genes.update(g)
            if g:
                n_annotated += 1
                for x in set(g):
                    carriage[x] += 1

    rejected_by_carriage: list[dict] = []

    def acq_terms(g: str) -> set[str]:
        t: set[str] = set()
        for k in _literal_keys(g):
            t |= acquired.get(k, set())
        if t:
            return t  # unambiguous match; no guard needed
        amb: set[str] = set()
        for k in _literal_keys(g) | _stripped_keys(g):
            amb |= acquired_ambiguous.get(k, set())
            amb |= acquired.get(k, set())
        if not amb:
            return set()
        # CARRIAGE GUARD, applied ONLY to matches that needed prefix-stripping.
        # An acquired determinant is carried by a minority of isolates; an
        # intrinsic gene is carried by essentially every annotated genome. In
        # this dataset the separation is wide and unambiguous: the acquired
        # determinants sit at 0.0-6.3% of annotated genomes while the intrinsic
        # regulators sit at 25-27%. The guard uses NO LABELS, so it cannot leak,
        # and every symbol it discards is listed in the output for inspection.
        rate = 100.0 * carriage.get(g, 0) / max(1, n_annotated)
        if rate > MAX_CARRIAGE_PCT_FOR_AMBIGUOUS:
            rejected_by_carriage.append(
                {"gene": g, "carriage_pct": round(rate, 2),
                 "would_have_matched": sorted(amb)})
            return set()
        return amb

    matched = {g for g in archive_genes if acq_terms(g)}
    point_only = {g for g in archive_genes
                  if (gene_keys(g) & point) and g not in matched}
    unmatched = archive_genes - matched - point_only

    csv.field_size_limit(10 ** 7)
    drugs: set[str] = set()
    with open(RECORDS, newline="", encoding="utf-8") as fh:
        for rec in csv.DictReader(fh):
            d = (rec.get("antibiotic") or "").strip()
            if d:
                drugs.add(d)

    rule: dict[str, list[str]] = {}
    no_terms: list[str] = []
    for drug in sorted(drugs):
        key = ALIASES.get(norm(drug), norm(drug))
        terms = terms_by_drug.get(key)
        if terms is None:
            terms = set()
            for p in key.split(" "):
                terms |= terms_by_drug.get(p, set())
        if not terms:
            no_terms.append(drug)
            continue
        # Generic parent terms are dropped for the drugs where a specific
        # annotation exists and a generic one would over-call (see the constant).
        banned = {t for t in terms
                  if t in GENERIC_CLASS_TERMS and terms & NO_GENERIC_PARENT_FOR}
        effective = terms - banned
        genes = sorted(g for g in matched if acq_terms(g) & effective)
        if genes:
            rule[drug] = genes

    sizes = sorted((len(v) for v in rule.values()), reverse=True)
    out = {
        "_description": (
            "Catalogue baseline rule: antibiotic -> ACQUIRED resistance genes "
            "whose NCBI AMRFinderPlus class/subclass attribution covers it. "
            "Generated by scripts/build_catalogue_rule.py."
        ),
        "_prediction_rule": (
            "Predict R if the genome carries at least one gene in this "
            "antibiotic's list, else S. The catalogue cannot produce an "
            "Intermediate call; in three-class cells it is necessarily wrong "
            "about every Intermediate isolate. That is a property of the "
            "incumbent, not a handicap imposed here, and is reported with it."
        ),
        "provenance": {
            "acquired_gene_authority": os.path.basename(a.refgenecatalog),
            "drug_table": os.path.basename(a.antimicrobials),
            "catalogue_entry_counts_by_type_subtype": type_counts,
            "admitted": "type=AMR and subtype=AMR only",
            "excluded": "subtype POINT and POINT_DISRUPT, and all non-AMR types",
            "drug_name_aliases_applied": ALIASES,
            "generic_parent_term_suppressed_for": sorted(NO_GENERIC_PARENT_FOR),
        },
        "gene_resolution": {
            "n_archive_genes": len(archive_genes),
            "n_matching_acquired_entries": len(matched),
            "n_matching_point_mutation_entries_only": len(point_only),
            "n_with_no_catalogue_match": len(unmatched),
            "point_mutation_genes_excluded": sorted(point_only),
            "n_annotated_genomes": n_annotated,
            "carriage_guard": {
                "max_carriage_pct_for_an_ambiguous_match":
                    MAX_CARRIAGE_PCT_FOR_AMBIGUOUS,
                "n_rejected": len(rejected_by_carriage),
                "rejected": sorted(rejected_by_carriage,
                                   key=lambda d: -d["carriage_pct"]),
            },
            "_note": (
                "Genes with no catalogue match are predominantly intrinsic "
                "efflux components and regulators called from other databases. "
                "They are excluded for the same reason as the point-mutation "
                "targets: their presence is not evidence of resistance."
            ),
        },
        "coverage": {
            "n_antibiotics_in_records": len(drugs),
            "n_antibiotics_with_a_gene_set": len(rule),
            "n_antibiotics_with_no_gene_set": len(drugs) - len(rule),
            "antibiotics_with_no_drug_table_entry": no_terms,
            "gene_set_size": {"max": sizes[0] if sizes else 0,
                              "median": sizes[len(sizes) // 2] if sizes else 0,
                              "min": sizes[-1] if sizes else 0},
        },
        "_bias_note": (
            "Only 'acquired' determinants are counted, so resistance arising "
            "from point mutations (notably fluoroquinolone resistance via gyrA "
            "and parC, and rifampicin resistance via rpoB) is INVISIBLE to this "
            "baseline. It will therefore under-call resistance for those "
            "mechanisms and carry a high very major error rate there. That is "
            "a faithful property of an acquired-gene catalogue and is the "
            "direction that flatters the trained models, so the comparison is "
            "NOT conservative in the baseline's favour."
        ),
        "rule": rule,
    }

    os.makedirs("data/reference", exist_ok=True)
    tmp = OUT + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
        fh.write("\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, OUT)

    gr, c = out["gene_resolution"], out["coverage"]
    print(f"archive genes {gr['n_archive_genes']:,}: "
          f"{gr['n_matching_acquired_entries']} acquired, "
          f"{gr['n_matching_point_mutation_entries_only']} point-mutation only, "
          f"{gr['n_with_no_catalogue_match']} unmatched")
    print(f"{c['n_antibiotics_with_a_gene_set']} of "
          f"{c['n_antibiotics_in_records']} antibiotics have a gene set; "
          f"sizes {c['gene_set_size']}")
    for d in sorted(rule, key=lambda k: -len(rule[k])):
        print(f"    {d}: {len(rule[d])} genes")
    if no_terms:
        print(f"  no drug-table entry: {no_terms}")
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
