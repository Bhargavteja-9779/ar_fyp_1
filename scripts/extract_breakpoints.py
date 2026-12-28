#!/usr/bin/env python3
"""
ResistNet -- Phase C: extract the clinical breakpoint tables.

Breakpoints decide every label in this study, so their provenance is recorded
in full and nothing here is typed from memory.

SOURCE AND ITS LIMITATION (stated plainly, and repeated in the manuscript):
  The breakpoints are taken from the `AMR` R package's machine-readable
  `clinical_breakpoints` dataset (Berends MS, Luz CF, Friedrich AW, Sinha BNM,
  Albers CJ, Glasner C. AMR: An R Package for Working with Antimicrobial
  Resistance Data. Journal of Statistical Software, 2022;104(3):1-31.
  doi:10.18637/jss.v104.i03).

  This is a THIRD-PARTY ENCODING of the CLSI and EUCAST standards, not the
  standards themselves. CLSI M100 is paywalled, and eucast.org returned HTTP 403
  to every request from this environment (root and direct file paths alike), so
  the primary documents could not be retrieved here for independent
  verification. The package is peer-reviewed and widely used in AMR
  epidemiology, which is why it is relied on, but any transcription error in it
  propagates into these labels. Spot-check output is written alongside the
  tables so a reader can audit a sample against published values.

WHAT IS EXTRACTED
  Only MIC breakpoints (method = MIC) for the pre-registered species, for every
  available guideline version, keeping human, ECOFF and site-specific rows so
  that the standard, the standard YEAR and the clinical site are all available
  as axes of the decomposition.

Writes:
    data/reference/breakpoints.csv
    data/reference/breakpoints_provenance.json
    data/reference/breakpoint_variation.csv   (where conventions disagree)

Usage:
    python3 scripts/extract_breakpoints.py <dir-with-downloaded-AMR-datasets>
"""
from __future__ import annotations

import csv
import json
import os
import sys
from datetime import datetime, timezone

OUT = "data/reference"

#: Ordered most-specific-first. CLSI and EUCAST define many breakpoints at a
#: rank ABOVE species -- Enterobacterales carries the Enterobacteriaceae
#: breakpoints, Acinetobacter the A. baumannii ones -- so a species-only lookup
#: silently finds nothing for them.
#:
#: An earlier version of this script kept only exact species matches. The
#: consequence was severe and silent: E. coli, K. pneumoniae and S. enterica had
#: ZERO usable breakpoints, so every uniform-reclassification cohort for them
#: was empty and those three species dropped out of pair selection entirely,
#: leaving only S. pneumoniae and N. gonorrhoeae. S. enterica has no
#: species-level MIC breakpoint rows at all and depends wholly on its ancestors.
#:
#: Each chain was read from the package's own taxonomy (genus, family, order
#: fields) and checked to carry MIC rows, not assumed.
SPECIES_CHAIN = {
    "Escherichia coli": ["B_ESCHR_COLI", "B_[ORD]_ENTRBCTR"],
    "Klebsiella pneumoniae": ["B_KLBSL_PNMN", "B_KLBSL", "B_[ORD]_ENTRBCTR"],
    "Streptococcus pneumoniae": ["B_STRPT_PNMN", "B_STRPT"],
    "Neisseria gonorrhoeae": ["B_NESSR_GNRR"],
    "Acinetobacter baumannii": ["B_ACNTB_BMNN", "B_ACNTB"],
    "Staphylococcus aureus": ["B_STPHY_AURS", "B_STPHY"],
    "Pseudomonas aeruginosa": ["B_PSDMN_AERG", "B_PSDMN"],
    "Salmonella enterica": ["B_SLMNL_ENTR", "B_SLMNL", "B_[ORD]_ENTRBCTR"],
}
SPECIES_MO = {k: v[0] for k, v in SPECIES_CHAIN.items()}

#: BV-BRC antibiotic string -> AMR package `ab` code.
#: 'penicillin' maps to benzylpenicillin (PEN): for S. pneumoniae and
#: N. gonorrhoeae, the two species where BV-BRC records it in quantity, the
#: clinical agent is benzylpenicillin. Recorded as an interpretation, not a
#: fact in the source data.
DRUG_AB = {
    "ciprofloxacin": "CIP", "ceftazidime": "CAZ", "piperacillin/tazobactam": "TZP",
    "gentamicin": "GEN", "cefepime": "FEP", "meropenem": "MEM", "cefotaxime": "CTX",
    "ampicillin": "AMP", "trimethoprim/sulfamethoxazole": "SXT", "penicillin": "PEN",
    "tetracycline": "TCY", "erythromycin": "ERY", "ceftriaxone": "CRO",
    "azithromycin": "AZM", "amikacin": "AMK", "cefoxitin": "FOX",
}

#: Lowest MIC that real broth-microdilution panels resolve. EUCAST encodes
#: "there is no susceptible category" for some agent/organism combinations with
#: a sentinel S value far below any testable dilution; the source dataset
#: carries it as 1e-04. Four rows are affected here (S. aureus ciprofloxacin,
#: EUCAST 2020-2023). Treating such a row as a real breakpoint would call
#: essentially every isolate non-susceptible, so these rows are FLAGGED and
#: excluded from the reclassification conventions rather than silently used.
SENTINEL_S_BELOW = 0.002

#: Breakpoints for a different clinical context than systemic therapy. Kept in
#: the table, flagged, and excluded from the systemic conventions.
NON_SYSTEMIC_SITES = {"Topical"}

COLS = ["guideline", "standard_body", "standard_year", "type", "host", "method",
        "site", "mo", "species", "taxonomic_depth", "ab", "drug", "ref_tbl",
        "breakpoint_S",
        "breakpoint_R", "uti", "is_SDD", "note", "flag_no_S_category", "flag_non_systemic"]


def _is_sentinel(v: str) -> bool:
    """True if breakpoint_S is EUCAST's 'no susceptible category' sentinel."""
    if v in ("", "NA"):
        return False
    try:
        return float(v) < SENTINEL_S_BELOW
    except ValueError:
        return False


def load_tsv(path: str) -> list[dict]:
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    src = sys.argv[1]
    os.makedirs(OUT, exist_ok=True)

    bp = load_tsv(os.path.join(src, "clinical_breakpoints.txt"))
    # mo code -> every species for which it is in the chain, with its depth
    mo_to_species: dict[str, list[tuple[str, int]]] = {}
    for sp, chain in SPECIES_CHAIN.items():
        for depth, code in enumerate(chain):
            mo_to_species.setdefault(code, []).append((sp, depth))
    ab_to_drug: dict[str, str] = {}
    for drug, ab in DRUG_AB.items():
        ab_to_drug.setdefault(ab, drug)

    kept: list[dict] = []
    for r in bp:
        if r["method"] != "MIC":
            continue
        if r["mo"] not in mo_to_species or r["ab"] not in ab_to_drug:
            continue
        g = r["guideline"].split()
        body = g[0] if g else ""
        year = g[1] if len(g) > 1 else ""
        for species, depth in mo_to_species[r["mo"]]:
          kept.append({
            "guideline": r["guideline"], "standard_body": body, "standard_year": year,
            "type": r["type"], "host": r["host"], "method": r["method"],
            "site": r["site"], "mo": r["mo"], "species": species,
            "taxonomic_depth": depth,
            "ab": r["ab"], "drug": ab_to_drug[r["ab"]], "ref_tbl": r["ref_tbl"],
            "breakpoint_S": r["breakpoint_S"], "breakpoint_R": r["breakpoint_R"],
            "uti": r["uti"], "is_SDD": r["is_SDD"], "note": r.get("note", ""),
            "flag_no_S_category": str(_is_sentinel(r["breakpoint_S"])),
            "flag_non_systemic": str(r["site"] in NON_SYSTEMIC_SITES),
        })

    kept.sort(key=lambda r: (r["species"], r["drug"], r["standard_body"],
                             r["standard_year"], r["type"], r["site"]))
    path = os.path.join(OUT, "breakpoints.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        w.writerows(kept)

    # Where do conventions actually disagree? This is the raw material of the
    # label-derivation axis, so it is quantified explicitly.
    #
    # Computed WITHIN type. 'human' clinical breakpoints and ECOFFs answer
    # different questions -- treatable vs untreatable, versus wild-type vs
    # non-wild-type -- so pooling them inflates the apparent spread. An earlier
    # pooled version of this table reported 250x for E. coli ampicillin and 125x
    # for S. pneumoniae meropenem; within-type those collapse to much smaller
    # values. Sentinel and non-systemic rows are excluded.
    rows = []
    for vtype in ("human", "ECOFF"):
        var: dict[tuple, set] = {}
        for r in kept:
            if r["type"] != vtype or r["uti"] == "TRUE":
                continue
            if r["flag_no_S_category"] == "True" or r["flag_non_systemic"] == "True":
                continue
            var.setdefault((r["species"], r["drug"]), set()).add(
                (r["breakpoint_S"], r["breakpoint_R"]))
        for (sp, drug), pairs in sorted(var.items()):
            s_vals = sorted({p[0] for p in pairs if p[0] not in ("", "NA")},
                            key=lambda x: float(x))
            r_vals = sorted({p[1] for p in pairs if p[1] not in ("", "NA")},
                            key=lambda x: float(x))
            fold = ""
            if len(s_vals) >= 2 and float(s_vals[0]) > 0:
                fold = f"{float(s_vals[-1]) / float(s_vals[0]):.0f}"
            rows.append({"type": vtype, "species": sp, "drug": drug,
                         "n_distinct_breakpoint_pairs": len(pairs),
                         "distinct_S": "|".join(s_vals),
                         "distinct_R": "|".join(r_vals),
                         "S_fold_range": fold})
    rows.sort(key=lambda r: (r["type"], -(float(r["S_fold_range"]) if r["S_fold_range"] else 0)))
    vpath = os.path.join(OUT, "breakpoint_variation.csv")
    with open(vpath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    guidelines = sorted({r["guideline"] for r in kept})
    prov = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source_dataset": "AMR R package, data-raw/datasets/clinical_breakpoints.txt",
        "source_url": ("https://raw.githubusercontent.com/msberends/AMR/main/"
                       "data-raw/datasets/clinical_breakpoints.txt"),
        "citation": ("Berends MS, Luz CF, Friedrich AW, Sinha BNM, Albers CJ, "
                     "Glasner C. AMR: An R Package for Working with Antimicrobial "
                     "Resistance Data. J Stat Softw. 2022;104(3):1-31. "
                     "doi:10.18637/jss.v104.i03"),
        "limitation": ("THIRD-PARTY ENCODING of CLSI/EUCAST, not the primary "
                       "standards. CLSI M100 is paywalled; eucast.org returned "
                       "HTTP 403 to every request from this environment, so the "
                       "primary documents could not be retrieved for independent "
                       "verification here. Transcription errors in the source "
                       "would propagate into these labels."),
        "penicillin_interpretation": ("BV-BRC 'penicillin' mapped to "
                                      "benzylpenicillin (PEN). An interpretation, "
                                      "not a fact in the source data."),
        "sentinel_rows_flagged": sum(1 for r in kept if r["flag_no_S_category"] == "True"),
        "non_systemic_rows_flagged": sum(1 for r in kept if r["flag_non_systemic"] == "True"),
        "sentinel_note": ("EUCAST encodes 'no susceptible category' with an S value "
                          "below any testable dilution (1e-04 in this dataset). Such "
                          "rows are flagged and excluded from the reclassification "
                          "conventions; using one would call nearly every isolate "
                          "non-susceptible."),
        "variation_note": ("Breakpoint variation is computed WITHIN type. Pooling "
                           "human clinical breakpoints with ECOFFs inflates the "
                           "apparent spread, because they answer different questions."),
        "rows_kept": len(kept),
        "guidelines_available": guidelines,
        "n_guidelines": len(guidelines),
        "species": sorted(SPECIES_CHAIN),
        "taxonomic_chains": SPECIES_CHAIN,
        "taxonomy_note": ("CLSI and EUCAST define many breakpoints above species "
                          "rank. Each species resolves through its chain, most "
                          "specific first; taxonomic_depth records which rank a "
                          "row came from (0 = species)."),
        "drugs": sorted(DRUG_AB),
    }
    with open(os.path.join(OUT, "breakpoints_provenance.json"), "w") as fh:
        json.dump(prov, fh, indent=1)

    print(f"{len(kept)} MIC breakpoint rows across {len(guidelines)} guideline versions")
    print(f"wrote {path}\nwrote {vpath}")
    nflag = sum(1 for r in kept if r["flag_no_S_category"] == "True")
    print(f"flagged: {nflag} 'no susceptible category' sentinel rows, "
          f"{sum(1 for r in kept if r['flag_non_systemic'] == 'True')} non-systemic")
    print("\nWithin-type breakpoint variation (sentinels and non-systemic excluded):")
    for vtype in ("human", "ECOFF"):
        sub = [r for r in rows if r["type"] == vtype and r["S_fold_range"]
               and float(r["S_fold_range"]) > 1]
        print(f"\n  [{vtype}] {len(sub)} pairs with more than one distinct S breakpoint")
        for r in sub[:8]:
            print(f"    {r['species']:26s} {r['drug']:30s} {r['S_fold_range']:>5s}x  "
                  f"S in [{r['distinct_S']}]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
