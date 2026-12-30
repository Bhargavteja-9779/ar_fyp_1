"""Tests for the experiment runner.

Two properties matter most and are asserted directly: the feature vocabulary
must never be fitted on a test fold, and a cell must be resumable without
recomputation.
"""
import json
import re
import os
import shutil
import sys
import tempfile

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import training.runner as runner  # noqa: E402
from training.runner import Cell, build_matrix, run_cell  # noqa: E402


def make_cell(**kw):
    base = dict(species="Escherichia coli", drug="ciprofloxacin",
                label_convention="uniform_clsi", admission="has_mic",
                intermediate="exclude", split_regime="random",
                model="majority", seed=20118, fixed_genome_set=True)
    base.update(kw)
    return Cell(**base)


# --- the no-leakage property of preprocessing ------------------------------

def test_vocabulary_from_training_genomes_only():
    """A gene seen only in the test fold must not become a feature column."""
    genes = {"tr1": ["geneA"] * 1, "tr2": ["geneA"], "tr3": ["geneA"],
             "tr4": ["geneA"], "tr5": ["geneA"],
             "te1": ["geneZ_test_only"]}
    _X, vocab = build_matrix(["tr1", "tr2", "tr3", "tr4", "tr5"], genes,
                             min_count=5)
    assert vocab == ["geneA"]
    assert "geneZ_test_only" not in vocab


def test_test_matrix_uses_the_training_vocabulary():
    genes = {"a": ["g1", "g2"], "b": ["g1"], "c": ["g9_unseen"]}
    _Xtr, vocab = build_matrix(["a", "b"], genes, min_count=1)
    Xte, vocab2 = build_matrix(["c"], genes, vocabulary=vocab)
    assert vocab2 == vocab
    assert Xte.shape == (1, len(vocab))
    assert Xte.sum() == 0.0        # its only gene is outside the vocabulary


def test_min_count_drops_rare_genes():
    genes = {f"g{i}": (["common"] + (["rare"] if i == 0 else []))
             for i in range(10)}
    _X, vocab = build_matrix(list(genes), genes, min_count=5)
    assert "common" in vocab and "rare" not in vocab


def test_presence_absence_encoding_is_binary():
    genes = {"a": ["g1", "g1", "g1"], "b": []}
    X, vocab = build_matrix(["a", "b"], genes, min_count=1)
    assert set(np.unique(X)) <= {0.0, 1.0}
    assert X[0, vocab.index("g1")] == 1.0
    assert X[1, vocab.index("g1")] == 0.0


# --- resumability -----------------------------------------------------------

def test_cell_id_is_deterministic_and_distinguishing():
    a, b = make_cell(), make_cell()
    assert a.cell_id() == b.cell_id()
    assert make_cell(seed=20119).cell_id() != a.cell_id()
    assert make_cell(label_convention="deposited").cell_id() != a.cell_id()
    assert make_cell(fixed_genome_set=False).cell_id() != a.cell_id()


def test_completed_cell_is_not_recomputed():
    tmp = tempfile.mkdtemp()
    orig = runner.RESULTS_DIR
    runner.RESULTS_DIR = tmp
    try:
        cell = make_cell()
        gids = [f"g{i}" for i in range(40)]
        labels = ["R" if i % 2 else "S" for i in range(40)]
        genes = {g: ["geneA"] for g in gids}
        folds = [(np.arange(0, 30), np.arange(30, 40))]
        r1 = run_cell(cell, gids, labels, genes, folds)
        assert os.path.exists(cell.path())
        # Corrupt the inputs; a resumed cell must return the stored result.
        r2 = run_cell(cell, gids, ["S"] * 40, genes, folds)
        assert r2["cell_id"] == r1["cell_id"]
        assert r2["label_distribution"] == r1["label_distribution"]
    finally:
        runner.RESULTS_DIR = orig
        shutil.rmtree(tmp, ignore_errors=True)


def test_result_file_is_valid_json_and_self_contained():
    tmp = tempfile.mkdtemp()
    orig = runner.RESULTS_DIR
    runner.RESULTS_DIR = tmp
    try:
        cell = make_cell(model="majority")
        gids = [f"g{i}" for i in range(30)]
        labels = ["R"] * 10 + ["S"] * 20
        genes = {g: ["geneA"] for g in gids}
        folds = [(np.arange(0, 20), np.arange(20, 30))]
        run_cell(cell, gids, labels, genes, folds)
        with open(cell.path()) as fh:
            d = json.load(fh)
        for k in ("cell", "pooled", "bootstrap_ci", "per_fold", "runtime_s",
                  "label_distribution"):
            assert k in d, k
        assert d["cell"]["species"] == "Escherichia coli"
    finally:
        runner.RESULTS_DIR = orig
        shutil.rmtree(tmp, ignore_errors=True)


# --- degenerate folds -------------------------------------------------------

def test_single_class_training_fold_does_not_crash():
    tmp = tempfile.mkdtemp()
    orig = runner.RESULTS_DIR
    runner.RESULTS_DIR = tmp
    try:
        cell = make_cell(model="lightgbm")
        gids = [f"g{i}" for i in range(20)]
        labels = ["S"] * 10 + ["R"] * 10
        genes = {g: ["geneA", "geneB"] for g in gids}
        folds = [(np.arange(0, 10), np.arange(10, 20))]   # train is all S
        r = run_cell(cell, gids, labels, genes, folds)
        assert r["n_folds_run"] == 1
        assert r["pooled"]["very_major_error"] == 1.0     # every R called S
    finally:
        runner.RESULTS_DIR = orig
        shutil.rmtree(tmp, ignore_errors=True)


def test_majority_baseline_predicts_the_training_majority():
    tmp = tempfile.mkdtemp()
    orig = runner.RESULTS_DIR
    runner.RESULTS_DIR = tmp
    try:
        cell = make_cell(model="majority")
        gids = [f"g{i}" for i in range(30)]
        labels = ["S"] * 18 + ["R"] * 12
        genes = {g: ["geneA"] for g in gids}
        folds = [(np.arange(0, 18), np.arange(18, 30))]   # train all S
        r = run_cell(cell, gids, labels, genes, folds)
        assert r["pooled"]["balanced_accuracy"] is not None
        assert r["per_fold"][0]["confusion"].get("R->S", 0) == 12
    finally:
        runner.RESULTS_DIR = orig
        shutil.rmtree(tmp, ignore_errors=True)


# --- catalogue baseline (pre-registered baseline 2, the clinical incumbent) ---

def test_catalogue_predicts_from_genes_not_from_training_labels():
    """The catalogue is untrained: it reads the genome, never the labels."""
    import numpy as np

    from training.runner import _fit_predict

    genes = {"g_with": ["blaKPC", "somethingElse"],
             "g_without": ["somethingElse"]}
    ctx = {"drug": "meropenem", "test_ids": ["g_with", "g_without"],
           "genes_by_genome": genes}
    X_te = np.zeros((2, 1))

    # Training labels are deliberately all "S"; a trained model would learn to
    # predict "S" for everything. The catalogue must ignore them entirely.
    pred = _fit_predict("catalogue", np.zeros((4, 1)),
                        np.array(["S", "S", "S", "S"], dtype=object),
                        X_te, seed=0, ctx=ctx)
    assert list(pred) == ["R", "S"]

    # Flipping every training label must change nothing.
    pred2 = _fit_predict("catalogue", np.zeros((4, 1)),
                         np.array(["R", "R", "R", "R"], dtype=object),
                         X_te, seed=0, ctx=ctx)
    assert list(pred2) == list(pred)


def test_catalogue_excludes_point_mutation_targets():
    """Presence of gyrA or parC is not evidence of quinolone resistance.

    An earlier revision counted every gene the archive associates with a drug,
    including point-mutation targets and intrinsic efflux components, and so
    called 99% of genomes ciprofloxacin-resistant. These symbols must not be in
    any gene set.
    """
    import json

    with open("data/reference/catalogue_rule.json", encoding="utf-8") as fh:
        rule = json.load(fh)["rule"]

    intrinsic = {"gyrA", "gyrB", "parC", "parE", "16S", "23S", "acrA", "acrB",
                 "acrR", "marR", "soxS", "soxR", "emrA", "emrB", "tolC",
                 "H-NS", "CRP", "rho", "mfd", "murA", "folP"}
    for drug, genes in rule.items():
        clash = intrinsic & set(genes)
        assert not clash, f"{drug} includes intrinsic/point-mutation genes: {clash}"


def test_catalogue_cannot_attribute_generic_beta_lactamases_to_carbapenems():
    """A plain beta-lactamase is not a carbapenemase.

    blaTEM hydrolyses ampicillin and not meropenem. Attributing generic
    beta-lactam genes to carbapenems would call almost every Enterobacterales
    isolate meropenem-resistant.
    """
    import json

    with open("data/reference/catalogue_rule.json", encoding="utf-8") as fh:
        rule = json.load(fh)["rule"]

    assert "blaTEM" in rule["ampicillin"]
    assert "blaTEM" not in rule["meropenem"]
    # Carbapenemases must still be present for meropenem.
    assert {"blaKPC", "blaNDM"} <= set(rule["meropenem"])


# --- D-012: method/unit adjudication -------------------------------------

def test_adjudication_verdicts_obey_the_physical_disc_floor():
    """A zone diameter cannot be below 6 mm, because the disc itself is 6 mm.

    Guards the discriminator that D-012 rests on. If a pair is called a zone
    diameter it must have essentially nothing below 6; if it is called a
    genuine MIC it must have a great deal below 6, which no zone could.
    """
    path = "results/method_field_adjudication.json"
    if not os.path.exists(path):
        pytest.skip("run scripts/method_field_adjudication.py first")
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    seen = set()
    for p in d["pairs"]:
        sub6 = p["disputed_fraction_below_6"]
        seen.add(p["verdict"])
        if p["verdict"] == "zone_diameter":
            assert sub6 < 0.05, (p["species"], p["antibiotic"], sub6)
            assert p["disputed_integer_fraction"] >= 0.90
        elif p["verdict"] == "genuine_mic":
            assert sub6 >= 0.70, (p["species"], p["antibiotic"], sub6)
            assert p["disputed_integer_fraction"] < 0.70
    assert "zone_diameter" in seen and "genuine_mic" in seen, (
        "adjudication must separate the block into both kinds, not collapse it")


def test_adjudication_does_not_decide_on_a_p_value():
    """The KS p-value must not be a decision rule.

    At these sample sizes KS rejects every pair, including pairs whose medians
    agree to three decimals. Decisions must come from effect sizes and the
    physical floor. A pair called genuine_mic while its KS p-value is tiny is
    exactly the case that proves the p-value is not driving the verdict.
    """
    path = "results/method_field_adjudication.json"
    if not os.path.exists(path):
        pytest.skip("run scripts/method_field_adjudication.py first")
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    assert "ks_p_indistinguishable" not in d["criteria"], (
        "a KS p-value threshold is back in the decision criteria")
    mic = [p for p in d["pairs"] if p["verdict"] == "genuine_mic"
           and "ks_p_value" in p]
    assert mic, "no genuine_mic pair carries a KS p-value to check"
    assert any(p["ks_p_value"] < 0.01 for p in mic), (
        "expected at least one genuine_mic pair that KS would have rejected")


def test_interaction_size_comes_from_paired_differences_not_marginals():
    """The interaction magnitude must not be read off the marginal means.

    Each level of a construction axis covers a different set of cohorts -- the
    labelling conventions run from 6 cohorts to 42 -- so the spread of the
    marginal means mixes an interaction with a change of population. That is
    the exact error this project's own Paper 1 is about. The reported size must
    come from differences paired within a cohort, and the marginal figure must
    stay labelled as confounded.
    """
    import json
    import os
    path = "results/novelty_evidence.json"
    if not os.path.exists(path):
        return  # analysis not run in this checkout; nothing to guard
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    axes = [k for k in data if k.startswith("interaction_with")]
    assert axes, "no interaction analyses present"
    for key in axes:
        r = data[key]
        if "error" in r:
            continue
        assert "largest_paired_gap_difference" in r, (
            f"{key} reports no paired effect size")
        marg = r.get("marginal_spread_CONFOUNDED")
        assert isinstance(marg, dict) and "_warning" in marg, (
            f"{key} reports a marginal spread without the confounding warning")
        # A null on a handful of pairs is not evidence of absence, and the
        # record has to say which it is.
        if not r.get("interaction_detected"):
            assert "underpowered" in r, (
                f"{key} reports a null without stating whether it is powered")


# --------------------------------------------------------------------------
# Selective prediction. The claim in Section 3.9 is an operating point with a
# guarantee, so the guarantee is what gets tested: a threshold must be chosen
# without seeing the data it is scored on, and it must not be backed by a
# handful of lucky isolates.
# --------------------------------------------------------------------------

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))


def _curves():
    import selective_curves
    return selective_curves


def test_sweep_coverage_is_monotone_in_the_threshold():
    """Releasing at a higher threshold can never release fewer isolates."""
    sc = _curves()
    rng = np.random.default_rng(7)
    prob = rng.random(400)
    truth = np.asarray(["R" if p > 0.6 else "S" for p in prob], dtype=object)
    sw = sc._sweep(truth, prob)
    cov = sw["coverage"]
    assert np.all(np.diff(cov) >= 0), "coverage must not fall as t rises"
    assert np.all(np.diff(sw["threshold"]) > 0), "thresholds must be distinct"
    # Ties must be released together, never split across the threshold.
    tied = np.concatenate([np.zeros(50), np.linspace(.1, .9, 50)])
    t2 = np.asarray(["S"] * 100, dtype=object)
    sw2 = sc._sweep(t2, tied)
    assert sw2["n_released"][0] == 50, "a run of equal probabilities split"


def test_conservative_selection_requires_enough_released_isolates():
    """A threshold backed by a couple of isolates cannot be chosen."""
    sc = _curves()
    # Three clean isolates at the bottom, then a resistant one. A point
    # estimate would happily release the three and call the error zero.
    prob = np.asarray([0.01, 0.02, 0.03] + list(np.linspace(.3, .9, 60)))
    truth = np.asarray(["S", "S", "S"] + ["R"] * 60, dtype=object)
    naive = sc._best_threshold(truth, prob, 0.03, conservative=False)
    strict = sc._best_threshold(truth, prob, 0.03, conservative=True)
    assert naive is not None and naive["n_released"] == 3
    assert strict is None, (
        "conservative selection accepted a threshold backed by 3 isolates")


def test_upper_bound_exceeds_the_point_estimate():
    sc = _curves()
    k = np.asarray([0.0, 1.0, 5.0])
    n = np.asarray([20.0, 50.0, 100.0])
    ub = sc._upper_bound(k, n)
    assert np.all(ub >= k / n), "bound below the point estimate"
    assert np.all(ub <= 1.0)
    # A smaller sample must give a looser bound for the same observed rate.
    assert sc._upper_bound(np.array([1.0]), np.array([10.0]))[0] > \
        sc._upper_bound(np.array([10.0]), np.array([100.0]))[0]


def test_reported_operating_points_are_held_out_not_in_sample():
    """Every published operating point must carry its out-of-sample figure,
    and the in-sample one must be labelled as optimistic rather than used."""
    path = os.path.join(os.path.dirname(__file__), "..", "results",
                        "selective_prediction.json")
    if not os.path.exists(path):
        return
    with open(path, encoding="utf-8") as fh:
        sel = json.load(fh)
    assert sel.get("headline"), "no headline block to quote from"
    for target, ent in sel["headline"].items():
        for reg, v in ent.get("by_regime", {}).items():
            if v.get("mean_in_sample_optimism") is None:
                continue
            assert v["mean_in_sample_optimism"] >= -1e-9, (
                f"{target}/{reg}: in-sample coverage below held-out, which "
                "means the optimism was computed the wrong way round")
        ps = ent.get("paired_split", {})
        if ps:
            assert (ps["random_higher"] + ps["study_higher"]
                    + ps["neither_releases_anything"]) <= ps["n"]
    for r in sel.get("per_cohort", []):
        for target, op in r.get("operating_points", {}).items():
            if op.get("in_sample_OPTIMISTIC") is not None:
                assert "held_out" in op, (
                    "an in-sample figure is stored without the held-out one "
                    "beside it")


def test_demo_cases_tally_only_counts_the_random_sample():
    """The dashboard's running tally must converge on the real release rate,
    so deliberately located failures are flagged and excluded."""
    path = os.path.join(os.path.dirname(__file__), "..", "results",
                        "demo_cases.json")
    if not os.path.exists(path):
        return
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    cases = d["cases"]
    assert all("sampled" in c for c in cases), "a case without a sampled flag"
    n_sampled = sum(1 for c in cases if c["sampled"])
    assert n_sampled == d["n_sampled"]
    thr = d["operating_threshold"]
    if thr is None:
        return
    # Every deliberate failure must actually be one.
    for c in cases:
        if not c["sampled"]:
            assert c["truth"] == "R" and c["prob_r"] <= thr, (
                "a case flagged as a deliberate failure is not a very major "
                "error")
    rel = [c for c in cases if c["sampled"] and c["prob_r"] <= thr]
    bad = [c for c in rel if c["truth"] == "R"]
    assert len(rel) == d["sampled_released"]
    assert len(bad) == d["sampled_released_errors"]


# --------------------------------------------------------------------------
# Paper 2's adjudication. Adversarial review found that its inversion test
# contained no zone-diameter records at all, so the inference drawn from it
# was invalid. These guard the checks that replaced it.
# --------------------------------------------------------------------------

def _robustness():
    path = os.path.join(os.path.dirname(__file__), "..", "results",
                        "adjudication_robustness.json")
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def test_reference_set_is_not_contaminated_by_zone_diameters():
    """The adjudication defines its reference with the field it calls
    unreliable. If that field ever failed the other way, every median ratio
    would be measured against a faulty ruler."""
    rb = _robustness()
    if rb is None:
        return
    sa = rb["symmetric_error_audit"]
    assert sa["n_reference_pairs_tested"] > 0
    assert sa["n_meeting_zone_criterion"] == 0, (
        f"{sa['n_meeting_zone_criterion']} reference pairs look like zone "
        "diameters; the adjudication's comparison distribution is "
        "contaminated and Section 3.4 cannot stand as written")


def test_zone_verdict_does_not_depend_on_where_the_cutoffs_were_drawn():
    """The paper's primary claim is the zone-diameter share. If it moved with
    the cutoffs it would be an artefact of four chosen numbers."""
    rb = _robustness()
    if rb is None:
        return
    lo, hi = rb["threshold_sensitivity"]["share_zone_diameter_range"]
    assert abs(hi - lo) < 1e-9, (
        f"zone share varies from {lo} to {hi} across the cutoff grid; the "
        "manuscript states it is invariant")


def test_inversion_test_composition_is_recorded_not_assumed():
    """Section 3.4 must keep saying what the inversion test measured, because
    the first draft read it as evidence it could not provide."""
    rb = _robustness()
    if rb is None:
        return
    ic = rb["inversion_test_composition"]
    assert ic["total_usable"] > 0
    assert ic["share_from_zone_diameter_pairs"] is not None
    # If this ever becomes non-zero the manuscript's correction is out of date
    # and the original inference may be recoverable -- either way the text has
    # to be rewritten rather than left standing.
    assert ic["share_from_zone_diameter_pairs"] == 0.0, (
        "zone-diameter records now enter the inversion test; Section 3.4 "
        "says none do")


def test_phenotype_signature_matches_what_the_manuscript_claims():
    rb = _robustness()
    if rb is None:
        return
    by = rb["phenotype_presence_by_verdict"]["by_verdict"]
    zone = by.get("zone_diameter")
    mic = by.get("genuine_mic")
    assert zone and mic
    assert zone["with_depositor_phenotype"] == 0, (
        "the manuscript says not one zone-diameter record carries a depositor "
        "phenotype")
    assert mic["fraction_with_phenotype"] > 0.2, (
        "the contrast the manuscript reports has gone")


# --------------------------------------------------------------------------
# Journal benchmark, capacity ladder and citation integrity
# --------------------------------------------------------------------------

ROOT = os.path.join(os.path.dirname(__file__), "..")


def _capacity():
    p = os.path.join(ROOT, "results", "capacity_ladder.json")
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def test_capacity_ladder_does_not_claim_a_trend_it_cannot_support():
    """The first version of this experiment printed a slope of +0.39 and the
    reading 'the penalty GROWS with model skill'. It does not: that slope came
    from the two untrained baselines, and over the trained models the sign
    flips. No slope may be published from four points spanning 0.0064."""
    cap = _capacity()
    if cap is None:
        return
    assert "slope_gap_vs_random_skill" not in cap, (
        "a slope is being reported again; four trained models over a "
        "0.0064 range cannot support one")
    tm = cap["trained_models"]
    assert tm["random_skill_span"] < 0.05, (
        "the trained models now span a real range of skill; a trend may be "
        "estimable and this guard should be revisited deliberately")


def test_leakage_penalty_survives_the_strongest_model():
    """The claim Section 3.10 makes, and the only one it makes."""
    cap = _capacity()
    if cap is None:
        return
    tm = cap["trained_models"]
    assert tm["strongest_model_gap"] > 0.05, (
        "the strongest model's leakage penalty has collapsed; Section 3.10 "
        "says the effect does not disappear at the top of the ladder")
    assert tm["strongest_model_wilcoxon_p"] < 0.01


def test_capacity_experiment_records_what_bounds_it():
    """It varies model capacity, not feature richness, and the manuscript is
    required to say so."""
    cap = _capacity()
    if cap is None:
        return
    assert "feature" in cap["_bound"].lower()
    assert cap["max_features_per_cohort"] < 2000, (
        "the feature space has grown; the 'capacity is feature-bounded' "
        "argument in Section 3.10 needs re-checking")


def test_every_listed_reference_is_cited():
    """Both manuscripts once listed references they never cited -- eleven
    listed and four cited in one, nine listed and none cited in the other.
    The lists are now generated from the citations, so this cannot recur
    silently; the test is here so it cannot recur quietly either."""
    p = os.path.join(ROOT, "REVIEW", "citation_check.json")
    if not os.path.exists(p):
        return
    with open(p, encoding="utf-8") as fh:
        rep = json.load(fh)["manuscripts"]
    for name, r in rep.items():
        assert not r.get("problems"), f"{name}: {r['problems']}"
        assert r["n_listed"] == r["n_cited"], (
            f"{name}: {r['n_listed']} listed, {r['n_cited']} cited")


def test_bibliography_entries_all_carry_a_verified_doi():
    p = os.path.join(ROOT, "data", "reference", "bibliography.json")
    if not os.path.exists(p):
        return
    with open(p, encoding="utf-8") as fh:
        entries = json.load(fh)["entries"]
    assert entries
    for handle, e in entries.items():
        assert e.get("doi"), f"{handle} has no DOI"
        assert e.get("verified_via"), f"{handle} records no verification route"
        assert e["doi"].startswith("10."), f"{handle} DOI looks wrong"


def test_journal_fit_report_refuses_to_estimate_acceptance():
    """CrossRef lists what was published, not what was submitted. Any
    acceptance probability derived from it would be invented, and the report
    is required to say so rather than offer one."""
    p = os.path.join(ROOT, "results", "benchmark", "journal_fit.json")
    if not os.path.exists(p):
        return
    with open(p, encoding="utf-8") as fh:
        rep = json.load(fh)
    text = json.dumps(rep).lower()
    assert "cannot" in rep["_what_this_cannot_do"].lower()
    assert "acceptance_probability" not in text
    assert "acceptance_rate" not in text


def test_manuscripts_are_within_the_publisher_word_limit():
    """Counted the way Frontiers says it counts: main body, footnotes and
    in-text citations, excluding abstract, section titles, captions, table
    contents and the bibliography."""
    p = os.path.join(ROOT, "results", "word_counts.json")
    if not os.path.exists(p):
        return
    with open(p, encoding="utf-8") as fh:
        rep = json.load(fh)
    limit = rep["limit_original_research"]
    for name, m in rep["manuscripts"].items():
        assert m["counted_words"] <= limit, (
            f"{name}: {m['counted_words']} words against a {limit} limit")


# --------------------------------------------------------------------------
# Mutation-aware features (Section 3.11)
# --------------------------------------------------------------------------

def _qrdr():
    p = os.path.join(ROOT, "results", "qrdr_experiment.json")
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def _qrdr_validation():
    p = os.path.join(ROOT, "results", "qrdr_validation.json")
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def test_qrdr_calls_track_the_phenotype_stepwise():
    """The check that the residue calling is right at all. Fluoroquinolone
    resistance accumulates stepwise through target mutations, so the fraction
    of laboratory-resistant isolates must rise with the substitution count.
    If this ordering breaks, the calls are wrong and Section 3.11 is void."""
    v = _qrdr_validation()
    if v is None:
        return
    ec = v["cohorts"].get("Escherichia coli|ciprofloxacin")
    assert ec, "the informative cohort is missing"
    by = ec["by_substitution_count"]
    fracs = [by[k]["fraction_resistant"] for k in ("0", "1", "2", "3")
             if k in by]
    assert len(fracs) >= 3
    assert fracs == sorted(fracs), (
        f"resistance does not rise with substitution count: {fracs}")
    assert by["0"]["fraction_resistant"] < 0.10, (
        "wild-type isolates are mostly resistant; the calls are suspect")
    assert by["3"]["fraction_resistant"] > 0.90, (
        "triple mutants are not resistant; the calls are suspect")


def test_qrdr_experiment_names_which_cohorts_are_degenerate():
    """Two of the six cohorts are too imbalanced to carry the comparison,
    and the manuscript reports that before the result rather than after.
    It must also state the number of cohorts it actually ran in: the
    section was written for one and silently became four."""
    q = _qrdr()
    if q is None:
        return
    bal = q["cohort_class_balance"]
    usable = [k for k, v in bal.items() if v["usable_for_this_comparison"]]
    src = os.path.join(ROOT, "manuscripts", "paper1_frontiers_microbiology",
                       "manuscript.src.md")
    if os.path.exists(src):
        with open(src, encoding="utf-8") as fh:
            text = fh.read()
        words = {1: "one", 2: "two", 3: "three", 4: "Four", 5: "five",
                 6: "six"}
        token = words.get(len(usable), str(len(usable)))
        assert f"{token} of six cohorts can carry" in text or \
            f"{token} of the six cohorts" in text or \
            f"the {len(usable)} ciprofloxacin cohorts" in text, (
                f"{len(usable)} cohorts are usable but Section 3.11 does "
                "not say so")
        for key in usable:
            organism = key.split("|")[0]
            short = organism.split()[0][0] + ". " + organism.split()[1]
            assert organism in text or short in text, (
                f"{organism} is usable for the comparison but the "
                "manuscript never names it")
    assert len(usable) >= 1, (
        f"no cohort can carry the comparison: {usable}; Section "
        "3.11 states there is exactly one and reports that cohort alone")
    assert q["headline"]["n_cohorts_too_imbalanced"] == 2


def test_mechanism_features_beat_accessory_genome_under_study_splitting():
    """Section 3.11's first claim."""
    q = _qrdr()
    if q is None:
        return
    h = q["headline"]["escherichia_coli_ciprofloxacin"]
    assert h["qrdr_study_bacc"] > h["genes_study_bacc"] + 0.1, (
        "mechanism features no longer beat the gene set by a wide margin")
    assert h["qrdr_n_features"] < 30, (
        "the 'thirteen features' framing in Section 3.11 is out of date")


def test_leakage_penalty_collapses_with_mechanism_features():
    """Section 3.11's second and more important claim: the penalty is a
    property of the representation. If this fails the section's central
    argument is wrong, not merely its numbers."""
    q = _qrdr()
    if q is None:
        return
    h = q["headline"]["escherichia_coli_ciprofloxacin"]
    assert h["genes_gap"] > 0.1, "the gene-feature penalty has gone"
    assert abs(h["qrdr_gap"]) < 0.02, (
        f"the mechanism-feature penalty is {h['qrdr_gap']}, no longer near "
        "zero; Section 3.11 says it is absent in this cohort")


def test_qrdr_does_not_claim_clinical_usability():
    """Very major error improves a great deal and is still not a clinical
    result. The manuscript must not have quietly started claiming otherwise."""
    q = _qrdr()
    if q is None:
        return
    h = q["headline"]["escherichia_coli_ciprofloxacin"]
    assert h["genes_qrdr_study_vme"] > 0.015, (
        "very major error has dropped below the device expectation; Section "
        "4.3's conclusion would need rewriting rather than this test "
        "loosening")
    src = os.path.join(ROOT, "manuscripts", "paper1_frontiers_microbiology",
                       "manuscript.src.md")
    if os.path.exists(src):
        with open(src, encoding="utf-8") as fh:
            text = fh.read()
        assert "not a clinical result" in text


def test_qrdr_feature_set_records_what_it_does_not_cover():
    q = _qrdr()
    if q is None:
        return
    nc = q["_what_is_not_covered"].lower()
    for term in ("gyrb", "pare", "efflux"):
        assert term in nc, f"{term} is no longer named as uncovered"


def _capmatch():
    p = os.path.join(ROOT, "results", "capacity_matched_control.json")
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def test_capacity_matched_control_rules_out_the_count_explanation():
    """Section 3.11 claims the leakage penalty follows what the features
    encode rather than how many there are. That claim rests entirely on
    13 random accessory genes retaining a penalty that 13 QRDR features do
    not. If this inverts, the section's argument is wrong."""
    c = _capmatch()
    if c is None:
        return
    rnd = c["random_13_genes"]["mean_leakage_penalty"]
    qrdr = c["qrdr_13_features"]["leakage_penalty"]
    full = c["full_gene_set"]["leakage_penalty"]
    assert rnd > 0.05, (
        f"random {c['draw_size']}-gene draws now show a penalty of {rnd}; "
        "the capacity explanation can no longer be ruled out and Section "
        "3.11 needs rewriting rather than this test loosening")
    assert rnd > 10 * abs(qrdr), (
        "the random-draw penalty is no longer an order of magnitude above "
        "the QRDR penalty")
    assert abs(rnd - full) < 0.08, (
        "the capacity-matched control no longer behaves like the full gene "
        "set, which is the comparison the section draws")
    assert c["verdict"] == "count_does_not_explain_it"


def test_capacity_matched_control_penalty_is_consistent_across_draws():
    """A mean penalty built from a few extreme draws would not support the
    claim. Every draw-model must show it."""
    c = _capmatch()
    if c is None:
        return
    r = c["random_13_genes"]
    assert r["n_draw_models_with_positive_penalty"] == c["n_draw_models"], (
        "some draw-models no longer show a positive penalty; Section 3.11 "
        "says no single draw escapes it")
    assert r["min_penalty"] > 0


def test_random_accessory_genes_collapse_to_chance_under_study_splitting():
    """The sharpest form of the paper's claim, and the one most worth
    guarding: arbitrary accessory genes look predictive under a random
    split and are at chance once whole laboratories are held out."""
    c = _capmatch()
    if c is None:
        return
    r = c["random_13_genes"]
    assert r["mean_random_bacc"] > 0.60, "the random draws no longer look skilful"
    assert r["mean_study_bacc"] < 0.56, (
        "the random draws no longer collapse to chance; the abstract says "
        "they do")


def test_manuscript_states_drawn_and_realised_feature_counts():
    """The draws ask for 13 genes and realise fewer after the rarity filter.
    Quoting only the convenient number would misstate the match."""
    c = _capmatch()
    if c is None:
        return
    src = os.path.join(ROOT, "manuscripts", "paper1_frontiers_microbiology",
                       "manuscript.src.md")
    if not os.path.exists(src):
        return
    with open(src, encoding="utf-8") as fh:
        text = fh.read()
    realised = f"{c['random_13_genes']['mean_n_features']:.1f}"
    assert realised in text, (
        f"the realised feature count {realised} is not stated in the "
        "manuscript, so the capacity match is overstated")


def test_abstract_is_structured_and_not_runaway():
    """Frontiers requires a structured abstract and publishes no word limit
    for it (checked against the author guidelines and the journal's article
    types page; see REVIEW/risk_report.md). 482 words is long but defensible;
    this guards against it drifting back toward the 768 it once was."""
    import re as _re
    path = os.path.join(ROOT, "manuscripts", "paper1_frontiers_microbiology",
                        "manuscript.md")
    if not os.path.exists(path):
        return
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    body = text[text.index("## Abstract"):text.index("**Keywords:**")]
    for head in ("Introduction", "Methods", "Results", "Discussion"):
        assert f"**{head}.**" in body, f"abstract lost its {head} heading"
    words = len(_re.sub(r"\*\*\w+\.\*\*", "", body.replace("## Abstract", "")
                        ).split())
    assert words < 550, (
        f"the abstract is {words} words; Frontiers states no limit but this "
        "is past what an editor will accept without asking for cuts")
    kw = text[text.index("**Keywords:**"):].split("\n\n")[0]
    n_kw = len([x for x in kw.replace("**Keywords:**", "").split(",")
                if x.strip()])
    assert 5 <= n_kw <= 8, (
        f"{n_kw} keywords; Frontiers requires between five and eight")


def test_cover_letters_match_the_manuscripts_they_accompany():
    """A cover letter quoting a title the paper no longer has, or a claim
    count from three revisions ago, is the first thing an editor sees. This
    drifted once and would drift again."""
    import json as _json
    trace_path = os.path.join(ROOT, "REVIEW", "number_trace.json")
    traces = {}
    if os.path.exists(trace_path):
        with open(trace_path, encoding="utf-8") as fh:
            traces = _json.load(fh)
    for slug in ("paper1_frontiers_microbiology",
                 "paper2_frontiers_bioinformatics"):
        base = os.path.join(ROOT, "manuscripts", slug)
        src = os.path.join(base, "manuscript.src.md")
        letter = os.path.join(base, "cover_letter.md")
        if not (os.path.exists(src) and os.path.exists(letter)):
            continue
        with open(src, encoding="utf-8") as fh:
            title = fh.readline().lstrip("# ").strip()
        with open(letter, encoding="utf-8") as fh:
            text = fh.read()
        flat = " ".join(text.split())
        assert " ".join(title.split()) in flat, (
            f"{slug}: the cover letter does not quote the manuscript's "
            f"current title")
        assert "the same authors" in text or "companion" not in text, (
            f"{slug}: the cover letter still refers to a single author")
        assert " I " not in text and " my " not in text, (
            f"{slug}: the cover letter is still in the first-person "
            "singular but the paper has four authors")
        for key, tr in traces.items():
            if slug in key and isinstance(tr, dict) and "n_checked" in tr:
                assert str(tr["n_checked"]) in text, (
                    f"{slug}: the cover letter quotes a numeric-claim count "
                    f"that is not the current {tr['n_checked']}")


def test_no_manuscript_heading_wraps_across_source_lines():
    """A markdown heading is one line. A wrapped one renders its tail as a
    separate paragraph, and in the DOCX the two jam together --
    "...as suggestingotherwise" shipped in a built package before this
    test existed."""
    for slug in ("paper1_frontiers_microbiology",
                 "paper2_frontiers_bioinformatics"):
        path = os.path.join(ROOT, "manuscripts", slug, "manuscript.src.md")
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as fh:
            lines = fh.read().split("\n")
        for i, ln in enumerate(lines):
            if ln.startswith("#") and i + 1 < len(lines):
                nxt = lines[i + 1]
                assert not (nxt.strip() and not nxt.startswith("#")), (
                    f"{slug} line {i + 1}: heading {ln[:50]!r} is followed "
                    f"directly by {nxt[:40]!r}; a heading must be one line "
                    "followed by a blank")


def test_dashboard_and_manuscript_count_cells_the_same_way():
    """The grid holds 13,855 attempted cells, 544 of which produced no
    metrics. The paper's denominator is the 13,311 that carry a result.
    The dashboard labelled all 13,855 "result cells" and the two
    deliverables disagreed in public."""
    page = os.path.join(ROOT, "dashboard", "index.html")
    src = os.path.join(ROOT, "manuscripts", "paper1_frontiers_microbiology",
                       "manuscript.src.md")
    if not (os.path.exists(page) and os.path.exists(src)):
        return
    cells_path = os.path.join(ROOT, "results", "all_cells.jsonl")
    if not os.path.exists(cells_path):
        return
    attempted = with_result = 0
    with open(cells_path, encoding="utf-8") as fh:
        for line in fh:
            attempted += 1
            rec = json.loads(line)
            if (rec.get("pooled") or {}).get("balanced_accuracy") is not None:
                with_result += 1
    with open(page, encoding="utf-8") as fh:
        html = fh.read()
    assert f'"cells": {with_result}' in html or \
        f'"cells":{with_result}' in html, (
            "the dashboard does not report the manuscript's result-cell "
            f"denominator of {with_result}")
    with open(src, encoding="utf-8") as fh:
        text = fh.read()
    assert f"{with_result:,} cells carry results" in text, (
        f"the manuscript no longer states {with_result:,} result cells")
    grid = re.search(r"grid holds ([\d,]+) cell records", text)
    assert grid, "the manuscript no longer states the size of the grid"
    planned = int(grid.group(1).replace(",", ""))
    unrunnable = re.search(r"([\d,]+) could not be run", text)
    nometrics = re.search(r"([\d,]+) ran but produced no metrics", text)
    assert unrunnable and nometrics, (
        "the manuscript no longer accounts for the cells that did not "
        "produce a result")
    u = int(unrunnable.group(1).replace(",", ""))
    n = int(nometrics.group(1).replace(",", ""))
    assert planned - u == attempted, (
        f"{planned:,} planned minus {u:,} unrunnable is "
        f"{planned - u:,}, but all_cells.jsonl holds {attempted:,}")
    assert attempted - n == with_result, (
        f"{attempted:,} attempted minus {n:,} without metrics is "
        f"{attempted - n:,}, but {with_result:,} carry a result")



def test_every_figure_a_manuscript_cites_is_packaged_with_it():
    """A caption without a file, or a file without a caption, is found by
    the editor rather than by us."""
    import re as _re
    spec = {
        "paper1_frontiers_microbiology": "figures",
        "paper2_frontiers_bioinformatics": "figures",
    }
    for slug in spec:
        src = os.path.join(ROOT, "manuscripts", slug, "manuscript.src.md")
        if not os.path.exists(src):
            continue
        with open(src, encoding="utf-8") as fh:
            text = fh.read()
        cited = set(_re.findall(r"\*\*Figure (\d+)\.", text))
        files = set(_re.findall(r"\*File:\* `([a-z0-9_]+)\.png`", text))
        assert len(cited) == len(files), (
            f"{slug}: {len(cited)} numbered captions but {len(files)} "
            f"named files")
        figdir = os.path.join(ROOT, "submission", slug, "figures")
        if not os.path.isdir(figdir):
            continue
        for stem in files:
            for ext in ("png", "pdf"):
                path = os.path.join(figdir, f"{stem}.{ext}")
                assert os.path.exists(path), (
                    f"{slug} cites {stem}.{ext} but the submission "
                    "package does not contain it")


def test_every_cached_cell_records_which_cohort_it_came_from():
    """A cache keyed only by (draw, model, regime) pools every cohort's
    cells into every cohort's aggregate as soon as a second organism is
    run. That happened: the capacity-matched control reported a mean
    feature count of 8.9 for a draw of 5, because it was averaging over
    E. coli's 13-feature cells too. Any cell a script caches must say
    which cohort produced it, so a later reader can tell."""
    import glob as _g
    import json as _j
    roots = [d for d in _g.glob(os.path.join(ROOT, "results", "*cache*"))
             if os.path.isdir(d)]
    assert roots, "no result caches found; this test has gone stale"
    checked = 0
    for root in roots:
        cells = _g.glob(os.path.join(root, "**", "*.json"), recursive=True)
        for path in cells[:40]:
            with open(path, encoding="utf-8") as fh:
                cell = _j.load(fh)
            names = set(cell)
            assert "species" in names or "cohort" in names, (
                f"{os.path.relpath(path, ROOT)} records no cohort, so "
                "aggregating this directory cannot separate organisms")
            checked += 1
    assert checked, "no cached cells were inspected"


def test_capacity_control_matches_each_cohorts_own_feature_count():
    """A draw of 13 is capacity-matched in E. coli, whose QRDR set
    realises 13 features, and is not matched anywhere else: the other
    cohorts realise 5 to 9. A control that drew 13 everywhere would give
    the comparison more capacity than the thing it controls for."""
    path = os.path.join(ROOT, "results", "capacity_matched_control.json")
    if not os.path.exists(path):
        pytest.skip("capacity-matched control has not been run")
    with open(path, encoding="utf-8") as fh:
        got = json.load(fh)
    by = got.get("by_cohort") or {}
    assert by, "control reports no per-cohort results"
    for key, rec in by.items():
        drew = rec["draw_size"]
        realised = rec["random_13_genes"]["mean_n_features"]
        target = rec["qrdr_13_features"]["n_features"]
        assert realised <= drew + 0.01, (
            f"{key}: drew {drew} genes but realised {realised} features, "
            "which is impossible unless cells from another cohort were "
            "aggregated into this one")
        assert abs(drew - target) <= 1, (
            f"{key}: drew {drew} genes against a QRDR set of {target} "
            "features, so the control is not capacity-matched")


def test_submission_guide_counts_match_the_packaged_files():
    """The guide tells a person what to upload. If it says six figures and
    seven are packaged, they will upload six and the captions will point
    at the wrong images. Every count in it is checked against the files."""
    import glob as _g
    guide = os.path.join(ROOT, "SUBMISSION.md")
    if not os.path.exists(guide):
        pytest.skip("submission guide has not been written")
    with open(guide, encoding="utf-8") as fh:
        text = fh.read()
    papers = ["paper1_frontiers_microbiology",
              "paper2_frontiers_bioinformatics"]
    figs, tabs = [], []
    for d in papers:
        pdfs = _g.glob(os.path.join(ROOT, "submission", d, "figures", "*.pdf"))
        figs.append(len(pdfs))
        src = os.path.join(ROOT, "manuscripts", d, "manuscript.src.md")
        with open(src, encoding="utf-8") as fh:
            body = fh.read()
        caps = len(re.findall(r"^\*\*Figure \d", body, re.M))
        assert caps == len(pdfs), (
            f"{d}: {caps} figure captions against {len(pdfs)} packaged "
            "figures")
        tabs.append(len(re.findall(r"^\| --- ", body, re.M)))
    assert f"| Figures | {figs[0]} | {figs[1]} |" in text, (
        f"guide's figure counts do not match the packaged {figs}")
    assert f"| Tables | {tabs[0]} | {tabs[1]} |" in text, (
        f"guide's table counts do not match the manuscripts' {tabs}")
    #: Every file the guide names by name must exist.
    for name in re.findall(r"`(figure_[a-z0-9_]+\.pdf)`", text):
        found = _g.glob(os.path.join(ROOT, "submission", "*", "figures", name))
        assert found, f"guide names {name}, which is not in any package"
