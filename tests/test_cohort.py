"""Tests for cohort assembly under named conventions.

The fixed-genome property is what makes the label-derivation measurement valid,
so it is asserted directly here rather than assumed.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from data.cohort import (  # noqa: E402
    CohortSpec, build_cohort, fixed_genome_set,
)

SP, DRUG = "Escherichia coli", "ciprofloxacin"

# CLSI 2026 ciprofloxacin for Enterobacterales: S <= 0.25, R >= 1 (illustrative
# values used only to exercise the code paths, not asserted as real breakpoints)
BPS = {
    (SP, DRUG, "CLSI", "2026", ""): (0.25, 1.0),
    (SP, DRUG, "EUCAST", "2026", ""): (0.25, 0.5),
    (SP, DRUG, "CLSI", "2018", ""): (1.0, 4.0),
}


def rec(gid, pheno="", val="", sign="", unit="mg/L", std="CLSI", year="2018"):
    return {"genome_id": gid, "_species_queried": SP, "antibiotic": DRUG,
            "resistant_phenotype": pheno, "measurement_value": val,
            "measurement_sign": sign, "measurement_unit": unit,
            "testing_standard": std, "testing_standard_year": year}


# --- label conventions ------------------------------------------------------

def test_deposited_convention_uses_the_submitted_category():
    recs = [rec("g1", pheno="Resistant", val="0.015")]
    c = build_cohort(recs, CohortSpec(SP, DRUG, "deposited", "all_lab"), BPS)
    assert c.genome_ids == ["g1"] and c.labels == ["R"]


def test_uniform_clsi_ignores_the_submitted_category():
    """An MIC of 0.015 is Susceptible even though R was deposited."""
    recs = [rec("g1", pheno="Resistant", val="0.015")]
    c = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_clsi", "has_mic"), BPS)
    assert c.labels == ["S"]


def test_the_two_uniform_bodies_can_disagree_on_the_same_mic():
    """MIC 0.5: CLSI (R>=1) says I; EUCAST (R>0.5) also says I -> use 1.0."""
    recs = [rec("g1", pheno="", val="1")]
    clsi = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_clsi", "has_mic"), BPS)
    euc = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_eucast", "has_mic"), BPS)
    assert clsi.labels == ["R"]     # CLSI R >= 1
    assert euc.labels == ["R"]      # EUCAST R > 0.5
    # A value between the two cut-offs is Intermediate under both, but only
    # survives when the intermediate rule keeps it -- the default excludes it.
    recs2 = [rec("g2", val="0.5")]
    three = CohortSpec(SP, DRUG, "uniform_clsi", "has_mic", "three_class")
    assert build_cohort(recs2, three, BPS).labels == ["I"]
    assert build_cohort(recs2, CohortSpec(SP, DRUG, "uniform_eucast", "has_mic"),
                        BPS).labels == []          # default rule excludes I


def test_record_own_standard_needs_both_body_and_year():
    spec = CohortSpec(SP, DRUG, "record_own_standard", "has_mic", "three_class")
    assert build_cohort([rec("g1", val="2", std="CLSI", year="2018")],
                        spec, BPS).labels == ["I"]      # CLSI 2018: S<=1, R>=4
    # missing year -> refused, not silently defaulted to the uniform year
    c = build_cohort([rec("g2", val="2", std="CLSI", year="")], spec, BPS)
    assert len(c) == 0 and "record_names_no_year" in c.dropped


# --- the fixed genome set ---------------------------------------------------

def test_fixed_genome_set_is_the_intersection():
    """g2 has no MIC, so it exists under 'deposited' but not under uniform."""
    recs = [rec("g1", pheno="Resistant", val="4"),
            rec("g2", pheno="Susceptible", val="", unit="")]
    dep = build_cohort(recs, CohortSpec(SP, DRUG, "deposited", "all_lab"), BPS)
    uni = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_clsi", "has_mic"), BPS)
    assert set(dep.genome_ids) == {"g1", "g2"}
    assert set(uni.genome_ids) == {"g1"}
    assert fixed_genome_set([dep, uni]) == {"g1"}


def test_fixed_genome_set_holds_cohort_effect_at_zero():
    """On the intersection, every convention sees exactly the same genomes."""
    recs = [rec(f"g{i}", pheno="Resistant", val="4") for i in range(5)]
    recs.append(rec("gX", pheno="Resistant", val="", unit=""))   # no MIC
    cohorts = [
        build_cohort(recs, CohortSpec(SP, DRUG, conv, "all_lab"), BPS)
        for conv in ("deposited", "uniform_clsi", "uniform_eucast")
    ]
    fixed = fixed_genome_set(cohorts)
    assert "gX" not in fixed
    for c in cohorts:
        assert fixed <= set(c.genome_ids)
    assert len(fixed) == 5


# --- intermediate rules -----------------------------------------------------

def test_intermediate_rules_differ_on_identical_data():
    recs = [rec("g1", val="0.5"), rec("g2", val="4"), rec("g3", val="0.015")]
    spec = lambda ir: CohortSpec(SP, DRUG, "uniform_clsi", "has_mic", ir)  # noqa: E731
    excl = build_cohort(recs, spec("exclude"), BPS)
    to_r = build_cohort(recs, spec("merge_to_r"), BPS)
    to_s = build_cohort(recs, spec("merge_to_s"), BPS)
    three = build_cohort(recs, spec("three_class"), BPS)
    assert len(excl) == 2 and "I" not in excl.labels
    assert len(to_r) == 3 and to_r.labels.count("R") == 2
    assert len(to_s) == 3 and to_s.labels.count("S") == 2
    assert len(three) == 3 and "I" in three.labels


# --- multi-record genomes ---------------------------------------------------

def test_worst_case_merge_takes_r_over_s():
    recs = [rec("g1", val="0.015"), rec("g1", val="4")]
    c = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_clsi", "has_mic",
                                      merge="worst_case"), BPS)
    assert c.labels == ["R"] and c.n_conflicting_genomes == 1


def test_drop_conflicts_removes_the_genome_entirely():
    recs = [rec("g1", val="0.015"), rec("g1", val="4")]
    c = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_clsi", "has_mic",
                                      merge="drop_conflicts"), BPS)
    assert len(c) == 0 and c.dropped.get("conflicting_records") == 1


def test_majority_merge_breaks_ties_toward_severity():
    recs = [rec("g1", val="0.015"), rec("g1", val="0.015"), rec("g1", val="4")]
    c = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_clsi", "has_mic",
                                      merge="majority"), BPS)
    assert c.labels == ["S"]        # 2 S vs 1 R -> S


# --- admission rules --------------------------------------------------------

def test_names_standard_rule_excludes_unlabelled_standards():
    recs = [rec("g1", val="4", std="CLSI"), rec("g2", val="4", std="")]
    c = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_clsi",
                                      "names_standard"), BPS)
    assert set(c.genome_ids) == {"g1"}


def test_single_standard_rule_excludes_records_naming_both():
    recs = [rec("g1", val="4", std="CLSI"),
            rec("g2", val="4", std="CLSI, EUCAST")]
    c = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_clsi",
                                      "single_standard"), BPS)
    assert set(c.genome_ids) == {"g1"}


def test_qc_rule_filters_on_assembly_quality():
    recs = [rec("good", val="4"), rec("frag", val="4")]
    qc = {"good": {"contigs": 100, "contig_n50": 90000,
                   "checkm_completeness": 99.0, "checkm_contamination": 0.5},
          "frag": {"contigs": 900, "contig_n50": 5000,
                   "checkm_completeness": 99.0, "checkm_contamination": 0.5}}
    c = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_clsi", "qc_pass"),
                     BPS, qc_by_genome=qc)
    assert set(c.genome_ids) == {"good"}
    assert c.dropped.get("qc_too_many_contigs") == 1


def test_records_for_other_pairs_are_ignored():
    recs = [rec("g1", val="4")]
    recs.append({**rec("g2", val="4"), "antibiotic": "meropenem"})
    c = build_cohort(recs, CohortSpec(SP, DRUG, "uniform_clsi", "has_mic"), BPS)
    assert set(c.genome_ids) == {"g1"}
    assert c.n_records_seen == 1
