"""
ResistNet -- leakage-controlled splitting.

Four split regimes, deliberately including the naive one. The naive regime is
not a strawman to be beaten: it is the regime most published results in this
field are produced under, so it is the reference point against which the
leakage-controlled regimes are read.

THE POINT OF THIS MODULE
  Bacterial genomes are not independent samples. Closely related isolates share
  both lineage and phenotype, so a random split puts near-identical genomes in
  train and test and the resulting score measures memorisation of lineage as
  much as genotype-phenotype signal. Every regime below except `random` exists
  to prevent that, each by a different definition of "related".

GROUPED SPLITS ARE EXACT, NOT APPROXIMATE
  Grouping is enforced by partitioning whole groups, never rows, so a group
  cannot straddle the boundary. tests/test_splits.py asserts zero group overlap
  for every grouped regime; the pre-registration requires that assertion.
"""
from __future__ import annotations

import hashlib
from collections import defaultdict
from typing import Iterator, Sequence

import numpy as np

Fold = tuple[np.ndarray, np.ndarray]  # (train_idx, test_idx)


def _stable_hash(value: str) -> int:
    """Deterministic across processes and Python runs.

    Python's built-in hash() is salted per process, so using it would make
    splits irreproducible between runs -- a silent reproducibility failure.
    """
    return int(hashlib.sha256(value.encode()).hexdigest()[:16], 16)


def random_folds(n: int, n_splits: int = 5, seed: int = 0) -> Iterator[Fold]:
    """Naive random k-fold. The regime most published results use."""
    rng = np.random.default_rng(seed)
    idx = rng.permutation(n)
    for k in range(n_splits):
        test = idx[k::n_splits]
        train = np.setdiff1d(idx, test, assume_unique=False)
        yield np.sort(train), np.sort(test)


def grouped_folds(groups: Sequence[str], n_splits: int = 5,
                  seed: int = 0) -> Iterator[Fold]:
    """k-fold over whole groups, balanced by group size.

    Groups are assigned to folds largest-first into whichever fold currently
    holds fewest rows, which keeps folds comparable in size even when one
    lineage or study dominates the cohort. A genome with a missing group label
    is given its own singleton group, so it is never pooled with unrelated
    genomes under a shared placeholder -- pooling them would create a huge
    pseudo-group and silently defeat the control.
    """
    by_group: dict[str, list[int]] = defaultdict(list)
    for i, g in enumerate(groups):
        key = g if g not in ("", None) else f"__missing__{i}"
        by_group[key].append(i)

    rng = np.random.default_rng(seed)
    keys = list(by_group)
    rng.shuffle(keys)
    keys.sort(key=lambda k: -len(by_group[k]))

    fold_rows: list[list[int]] = [[] for _ in range(n_splits)]
    for k in keys:
        target = min(range(n_splits), key=lambda f: len(fold_rows[f]))
        fold_rows[target].extend(by_group[k])

    all_idx = np.arange(len(groups))
    for f in range(n_splits):
        test = np.sort(np.array(fold_rows[f], dtype=int))
        train = np.sort(np.setdiff1d(all_idx, test))
        if len(test) == 0 or len(train) == 0:
            continue
        yield train, test


def temporal_folds(years: Sequence[float | None], n_splits: int = 4,
                   min_test: int = 30) -> Iterator[Fold]:
    """Forward-chaining split by collection year: train on past, test on future.

    Genomes with no year cannot be placed on the timeline and are DROPPED from
    both sides rather than assigned to an arbitrary bucket. The caller is
    responsible for reporting how many that was.
    """
    dated = [(i, float(y)) for i, y in enumerate(years)
             if y not in ("", None) and str(y).strip() != ""]
    if not dated:
        return
    dated.sort(key=lambda t: t[1])
    uniq = sorted({y for _, y in dated})
    if len(uniq) < n_splits + 1:
        n_splits = max(1, len(uniq) - 1)

    # Cut points chosen so each test block holds a comparable number of rows.
    per = len(dated) // (n_splits + 1)
    for k in range(1, n_splits + 1):
        boundary_row = per * k
        boundary_year = dated[min(boundary_row, len(dated) - 1)][1]
        train = np.array([i for i, y in dated if y < boundary_year], dtype=int)
        test = np.array([i for i, y in dated if y >= boundary_year], dtype=int)
        # Cap the test block at the next boundary so later folds are not
        # evaluated on the entire remaining future.
        if k < n_splits:
            nxt = dated[min(per * (k + 1), len(dated) - 1)][1]
            test = np.array([i for i, y in dated
                             if boundary_year <= y < nxt], dtype=int)
        if len(train) < min_test or len(test) < min_test:
            continue
        yield np.sort(train), np.sort(test)


def leave_one_group_out(groups: Sequence[str], min_test: int = 30,
                        max_groups: int = 12) -> Iterator[Fold]:
    """Hold out one whole group at a time (study, country, lineage).

    Restricted to the largest `max_groups` groups meeting `min_test`, because
    holding out a 3-genome group yields an estimate too noisy to interpret and
    there can be hundreds of them.
    """
    by_group: dict[str, list[int]] = defaultdict(list)
    for i, g in enumerate(groups):
        if g in ("", None):
            continue
        by_group[g].append(i)
    big = sorted((k for k, v in by_group.items() if len(v) >= min_test),
                 key=lambda k: -len(by_group[k]))[:max_groups]
    all_idx = np.arange(len(groups))
    for k in big:
        test = np.sort(np.array(by_group[k], dtype=int))
        train = np.sort(np.setdiff1d(all_idx, test))
        if len(train) < min_test:
            continue
        yield train, test


def lineage_key(mlst: str) -> str:
    """Collapse a BV-BRC MLST string to a lineage key.

    'MLST.ecoli_achtman_4.1086' -> 'MLST.ecoli_achtman_4.1086'. The field
    already encodes scheme and sequence type, so it is used whole; only
    whitespace and case are normalised. Different schemes are NOT merged,
    because an ST number means different things under different schemes.
    """
    return (mlst or "").strip()


REGIMES = ("random", "lineage", "study", "temporal", "leave_one_study_out",
           "leave_one_country_out")
