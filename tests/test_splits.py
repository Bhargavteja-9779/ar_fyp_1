"""Tests for the split regimes.

The pre-registration requires an explicit assertion that no group straddles a
train/test boundary in any grouped regime. That is test_no_group_overlap below;
without it the leakage control is a claim rather than a guarantee.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from splits.regimes import (  # noqa: E402
    _stable_hash, grouped_folds, leave_one_group_out, random_folds,
    temporal_folds,
)


# --- the leakage guarantee --------------------------------------------------

def test_no_group_overlap():
    """No group may appear in both train and test. The core leakage control."""
    groups = [f"ST{i % 37}" for i in range(500)]
    folds = list(grouped_folds(groups, n_splits=5, seed=0))
    assert len(folds) == 5
    for train, test in folds:
        gt = {groups[i] for i in train}
        ge = {groups[i] for i in test}
        assert gt.isdisjoint(ge), sorted(gt & ge)


def test_grouped_folds_cover_every_row_exactly_once_in_test():
    groups = [f"ST{i % 23}" for i in range(400)]
    seen: list[int] = []
    for _train, test in grouped_folds(groups, n_splits=5, seed=1):
        seen.extend(test.tolist())
    assert sorted(seen) == list(range(400))


def test_grouped_folds_train_and_test_are_disjoint_and_complete():
    groups = [f"ST{i % 11}" for i in range(220)]
    for train, test in grouped_folds(groups, n_splits=4, seed=2):
        assert set(train).isdisjoint(set(test))
        assert len(set(train) | set(test)) == 220


def test_missing_group_labels_are_not_pooled():
    """Blank labels must become singletons, not one giant pseudo-group.

    If they were pooled, a single fold would swallow every unlabelled genome
    and the control would be silently defeated.
    """
    groups = ["A"] * 10 + [""] * 40
    folds = list(grouped_folds(groups, n_splits=5, seed=0))
    # The 40 unlabelled rows must be spread, not confined to one fold.
    counts = [sum(1 for i in test if groups[i] == "") for _train, test in folds]
    assert max(counts) < 40, counts
    assert sum(counts) == 40


def test_dominant_group_does_not_empty_other_folds():
    """One lineage holding most of the cohort must not produce empty folds."""
    groups = ["BIG"] * 300 + [f"S{i}" for i in range(200)]
    folds = list(grouped_folds(groups, n_splits=5, seed=0))
    for _train, test in folds:
        assert len(test) > 0


# --- random regime ----------------------------------------------------------

def test_random_folds_partition_the_rows():
    seen: list[int] = []
    for train, test in random_folds(100, n_splits=5, seed=0):
        assert set(train).isdisjoint(set(test))
        seen.extend(test.tolist())
    assert sorted(seen) == list(range(100))


def test_random_folds_are_reproducible():
    a = [t.tolist() for _tr, t in random_folds(50, 5, seed=7)]
    b = [t.tolist() for _tr, t in random_folds(50, 5, seed=7)]
    assert a == b
    c = [t.tolist() for _tr, t in random_folds(50, 5, seed=8)]
    assert a != c


# --- temporal regime --------------------------------------------------------

def test_temporal_train_is_strictly_before_test():
    years = [2000 + (i % 20) for i in range(400)]
    folds = list(temporal_folds(years, n_splits=3, min_test=10))
    assert folds, "expected at least one temporal fold"
    for train, test in folds:
        assert max(years[i] for i in train) < min(years[i] for i in test)


def test_temporal_drops_undated_genomes():
    """Undated genomes must not be placed on the timeline at all."""
    years = [2000 + (i % 10) for i in range(200)] + [None] * 100 + [""] * 50
    for train, test in temporal_folds(years, n_splits=3, min_test=10):
        for i in list(train) + list(test):
            assert years[i] not in (None, "")


def test_temporal_with_no_dates_yields_nothing():
    assert list(temporal_folds([None] * 50)) == []


# --- leave-one-group-out ----------------------------------------------------

def test_leave_one_group_out_holds_out_whole_group():
    groups = sum([[f"P{g}"] * 50 for g in range(6)], [])
    folds = list(leave_one_group_out(groups, min_test=30, max_groups=4))
    assert len(folds) == 4
    for train, test in folds:
        held = {groups[i] for i in test}
        assert len(held) == 1
        assert held.isdisjoint({groups[i] for i in train})


def test_leave_one_group_out_skips_tiny_groups():
    groups = ["BIG"] * 100 + ["TINY"] * 3
    for _train, test in leave_one_group_out(groups, min_test=30):
        assert {groups[i] for i in test} == {"BIG"}


# --- reproducibility --------------------------------------------------------

def test_stable_hash_is_not_process_salted():
    """Python's built-in hash() is salted per process; ours must not be.

    The expected values are pinned so that a change to the hashing scheme
    fails loudly here rather than silently producing different splits in a
    later run and making earlier results irreproducible.
    """
    assert _stable_hash("ST131") == 0xD72329BF585E2840
    assert _stable_hash("ST73") == 0xD674A1EDE6E7517C
    assert _stable_hash("ST131") != _stable_hash("ST73")
