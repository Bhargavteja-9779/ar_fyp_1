"""Tests for the experiment runner.

Two properties matter most and are asserted directly: the feature vocabulary
must never be fitted on a test fold, and a cell must be resumable without
recomputation.
"""
import json
import os
import shutil
import sys
import tempfile

import numpy as np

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
