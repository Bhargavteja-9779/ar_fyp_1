"""
ResistNet -- cohort assembly under named conventions.

Builds a genome-level labelled dataset for one species-antibiotic pair under an
explicitly named combination of:

  LABEL CONVENTION      how a category is obtained from the record
  COHORT ADMISSION RULE which records are allowed in
  INTERMEDIATE RULE     what happens to the Intermediate category

The three are kept orthogonal on purpose. The pre-registered measurement
separates the label-derivation effect from the cohort-membership effect, which
is only possible if the two can be varied independently, and if a FIXED genome
set -- the intersection on which every label convention is defined -- can be
computed and held constant.

MULTI-RECORD GENOMES
  A genome may carry several AST records for the same drug, sometimes
  disagreeing. The merge rule is itself a convention, so it is named and
  variable rather than assumed. The default, `worst_case`, takes R over I over
  S; it is the conservative clinical choice and the one the nearest prior work
  uses, which keeps this study comparable to it.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Iterable, Literal

from preprocessing.labels import (
    is_mic_method,
    derive_category, map_deposited, normalise_standard, parse_mic,
)

LabelConvention = Literal["deposited", "uniform_clsi", "uniform_eucast",
                          "record_own_standard"]
AdmissionRule = Literal["all_lab", "has_mic", "names_standard",
                        "single_standard", "qc_pass"]
IntermediateRule = Literal["exclude", "merge_to_r", "merge_to_s", "three_class"]
MergeRule = Literal["worst_case", "majority", "drop_conflicts"]

SEVERITY = {"S": 0, "I": 1, "R": 2}

#: QC thresholds. Fixed in advance, and chosen to match the thresholds used by
#: the nearest prior work so that cohorts remain comparable: more than 500
#: contigs, N50 below 20 kb, or length outside the species-expected range.
QC_MAX_CONTIGS = 500
QC_MIN_N50 = 20_000
QC_MIN_COMPLETENESS = 90.0
QC_MAX_CONTAMINATION = 5.0


@dataclass
class CohortSpec:
    species: str
    drug: str
    label_convention: LabelConvention = "uniform_clsi"
    admission: AdmissionRule = "has_mic"
    intermediate: IntermediateRule = "exclude"
    merge: MergeRule = "worst_case"
    uniform_year: str = "2026"
    #: Many breakpoints exist ONLY as site-qualified rows with no siteless
    #: fallback -- EUCAST 2026 meropenem for Enterobacterales is published as
    #: Meningitis (S<=2, R>=2) and Non-meningitis (S<=2, R>=8) and nothing else.
    #: The lookup refuses to choose arbitrarily between site-specific rows that
    #: disagree, so without a stated preference those pairs resolve to nothing
    #: and the cohort comes back empty.
    #:
    #: Non-meningitis is the default: these are predominantly bloodstream and
    #: general clinical isolates, it is the broader indication, and it is the
    #: specification the nearest prior work used, which keeps the cohorts
    #: comparable. This is an INTERPRETIVE CHOICE, not a fact in the data, and
    #: meningitis is run as a sensitivity arm.
    site_preference: str = "Non-meningitis"

    def key(self) -> str:
        return "|".join([self.species, self.drug, self.label_convention,
                         self.admission, self.intermediate, self.merge,
                         self.uniform_year])


@dataclass
class Cohort:
    spec: CohortSpec
    genome_ids: list[str] = field(default_factory=list)
    labels: list[str] = field(default_factory=list)
    dropped: dict[str, int] = field(default_factory=dict)
    n_records_seen: int = 0
    n_conflicting_genomes: int = 0

    def __len__(self) -> int:
        return len(self.genome_ids)


def _breakpoint_for(bps: dict, spec: CohortSpec, body: str, year: str,
                    site: str) -> tuple[float, float] | None:
    for s in (site, spec.site_preference, ""):
        hit = bps.get((spec.species, spec.drug, body, year, s))
        if hit:
            return hit
    cands = {k[4]: v for k, v in bps.items()
             if k[0] == spec.species and k[1] == spec.drug
             and k[2] == body and k[3] == year}
    # Never choose arbitrarily among site-specific breakpoints that disagree.
    if len(cands) == 1:
        return next(iter(cands.values()))
    return None


def load_breakpoints(path: str = "data/reference/breakpoints.csv") -> dict:
    """Load breakpoints, preferring the MOST SPECIFIC taxonomic rank.

    A species can inherit a breakpoint from its genus, family or order, so the
    same (species, drug, body, year, site) key may appear at several ranks. The
    most specific one wins; without this the dict would silently keep whichever
    row happened to be read last, which is arbitrary and could substitute an
    order-level breakpoint for a species-level one.
    """
    bps: dict = {}
    depths: dict = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            if r["type"] != "human" or r["uti"] == "TRUE":
                continue
            if r["flag_no_S_category"] == "True" or r["flag_non_systemic"] == "True":
                continue
            if r["breakpoint_S"] in ("", "NA") or r["breakpoint_R"] in ("", "NA"):
                continue
            key = (r["species"], r["drug"], r["standard_body"],
                   r["standard_year"], r["site"])
            depth = int(r.get("taxonomic_depth") or 0)
            if key in depths and depths[key] <= depth:
                continue
            depths[key] = depth
            bps[key] = (float(r["breakpoint_S"]), float(r["breakpoint_R"]))
    return bps


def _admit(rec: dict, rule: AdmissionRule, qc: dict | None) -> tuple[bool, str]:
    if rule == "all_lab":
        return True, ""
    if rule in ("has_mic", "qc_pass"):
        # Method is checked before unit: the unit field is the untrustworthy
        # one. Disk diffusion records in this archive claim mg/L while holding
        # a zone diameter in mm, which inverts the label if admitted.
        if not is_mic_method(rec.get("laboratory_typing_method", "")):
            return False, "not_an_mic_method"
        if rec["measurement_unit"] != "mg/L" or not rec["measurement_value"].strip():
            return False, "no_mgL_mic"
    body, _site, _n = normalise_standard(rec["testing_standard"])
    if rule == "names_standard" and body is None:
        return False, "no_recognised_standard"
    if rule == "single_standard":
        if body is None:
            return False, "no_recognised_standard"
        if "," in rec["testing_standard"] or " and " in rec["testing_standard"].lower():
            return False, "names_multiple_standards"
    if rule == "qc_pass":
        if qc is None:
            return False, "no_qc_metadata"
        try:
            if int(qc.get("contigs") or 0) > QC_MAX_CONTIGS:
                return False, "qc_too_many_contigs"
            if float(qc.get("contig_n50") or 0) < QC_MIN_N50:
                return False, "qc_low_n50"
            comp = qc.get("checkm_completeness")
            if comp not in ("", None) and float(comp) < QC_MIN_COMPLETENESS:
                return False, "qc_low_completeness"
            cont = qc.get("checkm_contamination")
            if cont not in ("", None) and float(cont) > QC_MAX_CONTAMINATION:
                return False, "qc_high_contamination"
        except (TypeError, ValueError):
            return False, "qc_unparseable"
    return True, ""


def _label_record(rec: dict, spec: CohortSpec, bps: dict) -> tuple[str | None, str]:
    conv = spec.label_convention
    if conv == "deposited":
        cat, reason = map_deposited(rec["resistant_phenotype"])
        if cat is None:
            return None, reason
        if cat not in ("S", "I", "R"):
            return None, f"deposited_not_SIR:{cat}"
        return cat, "ok"

    mic, reason = parse_mic(rec["measurement_value"], rec["measurement_sign"],
                            rec["measurement_unit"],
                            rec.get("laboratory_typing_method", ""))
    if mic is None:
        return None, reason

    dep_body, site, _note = normalise_standard(rec["testing_standard"])
    if conv == "uniform_clsi":
        body, year = "CLSI", spec.uniform_year
    elif conv == "uniform_eucast":
        body, year = "EUCAST", spec.uniform_year
    elif conv == "record_own_standard":
        if dep_body is None:
            return None, "record_names_no_standard"
        yr = (rec.get("testing_standard_year") or "").strip()
        if not yr:
            return None, "record_names_no_year"
        body, year = dep_body, yr
    else:
        return None, f"unknown_convention:{conv}"

    bp = _breakpoint_for(bps, spec, body, year, site or "")
    if bp is None:
        return None, "no_breakpoint_for_convention"
    return derive_category(mic, bp[0], bp[1], body)


def _apply_intermediate(cat: str, rule: IntermediateRule) -> str | None:
    if cat != "I":
        return cat
    if rule == "exclude":
        return None
    if rule == "merge_to_r":
        return "R"
    if rule == "merge_to_s":
        return "S"
    return "I"      # three_class


def build_cohort(records: Iterable[dict], spec: CohortSpec, bps: dict,
                 qc_by_genome: dict[str, dict] | None = None) -> Cohort:
    """Assemble one labelled cohort under the given convention combination."""
    out = Cohort(spec=spec)
    dropped: dict[str, int] = defaultdict(int)
    per_genome: dict[str, list[str]] = defaultdict(list)

    for rec in records:
        if rec["_species_queried"] != spec.species or rec["antibiotic"] != spec.drug:
            continue
        out.n_records_seen += 1
        qc = (qc_by_genome or {}).get(rec["genome_id"])
        ok, why = _admit(rec, spec.admission, qc)
        if not ok:
            dropped[why] += 1
            continue
        cat, reason = _label_record(rec, spec, bps)
        if cat is None:
            dropped[reason.split(":")[0]] += 1
            continue
        per_genome[rec["genome_id"]].append(cat)

    for gid, cats in per_genome.items():
        uniq = set(cats)
        if len(uniq) > 1:
            out.n_conflicting_genomes += 1
            if spec.merge == "drop_conflicts":
                dropped["conflicting_records"] += 1
                continue
            if spec.merge == "majority":
                counts = {c: cats.count(c) for c in uniq}
                top = max(counts.values())
                tied = [c for c, n in counts.items() if n == top]
                merged = (max(tied, key=lambda c: SEVERITY[c])
                          if len(tied) > 1 else tied[0])
            else:
                merged = max(uniq, key=lambda c: SEVERITY[c])
        else:
            merged = cats[0]
        final = _apply_intermediate(merged, spec.intermediate)
        if final is None:
            dropped["intermediate_excluded"] += 1
            continue
        out.genome_ids.append(gid)
        out.labels.append(final)

    order = sorted(range(len(out.genome_ids)), key=lambda i: out.genome_ids[i])
    out.genome_ids = [out.genome_ids[i] for i in order]
    out.labels = [out.labels[i] for i in order]
    out.dropped = dict(sorted(dropped.items(), key=lambda kv: -kv[1]))
    return out


def fixed_genome_set(cohorts: Iterable[Cohort]) -> set[str]:
    """Genomes present under EVERY supplied convention.

    This is the substrate of the label-derivation experiment: evaluating on it
    means no genome enters or leaves when the labelling rule changes, so the
    cohort-membership effect is held at zero by construction.
    """
    sets = [set(c.genome_ids) for c in cohorts]
    if not sets:
        return set()
    return set.intersection(*sets)
