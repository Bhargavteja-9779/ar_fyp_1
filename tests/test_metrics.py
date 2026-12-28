"""Tests for the evaluation metrics.

The error-rate definitions are the ones a reviewer is most likely to check, so
they are pinned against hand-computed values here.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from evaluation.metrics import (  # noqa: E402
    balanced_accuracy, bootstrap_ci, evaluate, macro_f1, major_error,
    per_class_recall, very_major_error,
)


# --- the clinically critical error rates ------------------------------------

def test_very_major_error_is_conditioned_on_true_resistant():
    # 4 truly R; 1 called S -> VME = 1/4
    yt = ["R", "R", "R", "R", "S", "S"]
    yp = ["R", "R", "R", "S", "S", "S"]
    assert very_major_error(yt, yp) == 0.25


def test_major_error_is_conditioned_on_true_susceptible():
    # 4 truly S; 2 called R -> ME = 2/4
    yt = ["S", "S", "S", "S", "R", "R"]
    yp = ["R", "R", "S", "S", "R", "R"]
    assert major_error(yt, yp) == 0.5


def test_vme_and_me_are_not_symmetric():
    """They answer different questions and must not be interchangeable."""
    yt = ["R"] * 10 + ["S"] * 90
    yp = ["S"] * 10 + ["S"] * 90      # every R missed, no S misread
    assert very_major_error(yt, yp) == 1.0
    assert major_error(yt, yp) == 0.0


def test_vme_none_when_no_resistant_present():
    assert very_major_error(["S", "S"], ["S", "S"]) is None


def test_me_none_when_no_susceptible_present():
    assert major_error(["R", "R"], ["R", "R"]) is None


def test_intermediate_excluded_from_error_rates():
    """I must not be folded into VME/ME, which concern the S/R confusion."""
    yt = ["R", "R", "S", "S", "I", "I"]
    yp = ["S", "R", "S", "S", "S", "R"]
    assert very_major_error(yt, yp) == 0.5     # 1 of 2 true R called S
    assert major_error(yt, yp) == 0.0          # no true S called R
    # the I misclassifications are counted, separately
    assert evaluate(yt, yp)["n_errors_involving_I"] == 2


# --- accuracy must not be able to hide a disaster ---------------------------

def test_accuracy_hides_what_balanced_accuracy_exposes():
    """The reason accuracy is never the headline."""
    yt = ["S"] * 95 + ["R"] * 5
    yp = ["S"] * 100                   # predicts S always; misses every R
    out = evaluate(yt, yp)
    assert out["accuracy"] == 0.95     # looks excellent
    assert out["balanced_accuracy"] == 0.5     # actually useless
    assert out["very_major_error"] == 1.0      # and clinically the worst case


# --- absent classes are None, never 0 ---------------------------------------

def test_absent_class_recall_is_none_not_zero():
    rec = per_class_recall(["S", "S"], ["S", "S"], ["S", "I", "R"])
    assert rec["S"] == 1.0
    assert rec["I"] is None and rec["R"] is None


def test_balanced_accuracy_ignores_absent_classes():
    # Only S present and all correct -> mean of [1.0], not dragged down by
    # absent I and R scoring 0.
    assert balanced_accuracy(["S", "S"], ["S", "S"], ["S", "I", "R"]) == 1.0


def test_macro_f1_skips_classes_absent_from_truth():
    assert macro_f1(["S", "S"], ["S", "S"], ["S", "I", "R"]) == 1.0


# --- basic correctness ------------------------------------------------------

def test_perfect_and_inverted_predictions():
    yt = ["S", "R", "S", "R"]
    assert balanced_accuracy(yt, yt, ["S", "R"]) == 1.0
    inv = ["R", "S", "R", "S"]
    assert balanced_accuracy(yt, inv, ["S", "R"]) == 0.0
    assert very_major_error(yt, inv) == 1.0
    assert major_error(yt, inv) == 1.0


def test_three_class_balanced_accuracy_is_mean_recall():
    yt = ["S", "S", "I", "I", "R", "R"]
    yp = ["S", "S", "I", "R", "R", "R"]
    # recalls: S 2/2=1.0, I 1/2=0.5, R 2/2=1.0 -> mean 0.8333
    assert abs(balanced_accuracy(yt, yp, ["S", "I", "R"]) - 2.5 / 3) < 1e-12


# --- bootstrap --------------------------------------------------------------

def test_bootstrap_ci_brackets_the_point_estimate():
    yt = ["R"] * 50 + ["S"] * 50
    yp = ["R"] * 45 + ["S"] * 5 + ["S"] * 50
    ci = bootstrap_ci(yt, yp, "very_major_error", n_boot=500, seed=20118)
    assert ci["lo"] <= ci["point"] <= ci["hi"]
    assert ci["n_boot_valid"] > 0


def test_bootstrap_is_reproducible_with_a_fixed_seed():
    yt = ["R"] * 30 + ["S"] * 30
    yp = ["R"] * 25 + ["S"] * 5 + ["S"] * 30
    a = bootstrap_ci(yt, yp, "balanced_accuracy", n_boot=300, seed=20118)
    b = bootstrap_ci(yt, yp, "balanced_accuracy", n_boot=300, seed=20118)
    assert a == b
    c = bootstrap_ci(yt, yp, "balanced_accuracy", n_boot=300, seed=20119)
    assert (c["lo"], c["hi"]) != (a["lo"], a["hi"])
