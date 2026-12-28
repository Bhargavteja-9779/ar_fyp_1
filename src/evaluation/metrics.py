"""
ResistNet -- evaluation metrics.

The clinically meaningful metrics for antimicrobial susceptibility prediction
are the ERROR RATES, not accuracy. A very major error -- calling a resistant
isolate susceptible -- is the one that leads to an ineffective antibiotic being
given, and it is what regulators and the AST literature report. Accuracy on an
imbalanced drug-bug pair hides it almost completely, which is why
`accuracy` here is only ever returned alongside the rest and is never the
headline.

DEFINITIONS USED (stated so a reader can check them against the literature)
  very major error (VME) = P(predicted S | truly R)   -- false susceptibility
  major error       (ME) = P(predicted R | truly S)   -- false resistance
  balanced accuracy      = mean per-class recall
  macro-F1               = unweighted mean of per-class F1

  VME and ME follow the AST convention of being conditioned on the TRUE
  category, so they are recalls of the error, not precisions. ISO 20776-2 and
  the AST literature define them this way; a reviewer checking against a
  precision-style definition would read different numbers, so the conditioning
  is spelled out here and in the manuscript.

  In the three-class setting, I is excluded from VME and ME, which concern the
  S/R confusion specifically. Counts of I-involving errors are reported
  separately rather than folded in, because collapsing them would make a
  three-class result silently incomparable with a binary one -- the exact kind
  of incomparability this project is measuring.
"""
from __future__ import annotations

from collections import Counter
from typing import Sequence

import numpy as np


def confusion(y_true: Sequence[str], y_pred: Sequence[str],
              labels: Sequence[str]) -> dict[tuple[str, str], int]:
    c: Counter = Counter(zip(y_true, y_pred))
    return {(a, b): c.get((a, b), 0) for a in labels for b in labels}


def per_class_recall(y_true: Sequence[str], y_pred: Sequence[str],
                     labels: Sequence[str]) -> dict[str, float | None]:
    out: dict[str, float | None] = {}
    for lab in labels:
        n = sum(1 for t in y_true if t == lab)
        if n == 0:
            out[lab] = None          # absent class: None, never 0.0
            continue
        hit = sum(1 for t, p in zip(y_true, y_pred) if t == lab and p == lab)
        out[lab] = hit / n
    return out


def balanced_accuracy(y_true: Sequence[str], y_pred: Sequence[str],
                      labels: Sequence[str]) -> float | None:
    rec = [v for v in per_class_recall(y_true, y_pred, labels).values()
           if v is not None]
    return float(np.mean(rec)) if rec else None


def macro_f1(y_true: Sequence[str], y_pred: Sequence[str],
             labels: Sequence[str]) -> float | None:
    f1s = []
    for lab in labels:
        tp = sum(1 for t, p in zip(y_true, y_pred) if t == lab and p == lab)
        fp = sum(1 for t, p in zip(y_true, y_pred) if t != lab and p == lab)
        fn = sum(1 for t, p in zip(y_true, y_pred) if t == lab and p != lab)
        if tp + fn == 0:
            continue                  # class absent from truth: skip, not 0
        prec = tp / (tp + fp) if tp + fp else 0.0
        rec = tp / (tp + fn)
        f1s.append(2 * prec * rec / (prec + rec) if prec + rec else 0.0)
    return float(np.mean(f1s)) if f1s else None


def very_major_error(y_true: Sequence[str], y_pred: Sequence[str]) -> float | None:
    """P(predicted S | truly R). None when no resistant isolate is present."""
    n_r = sum(1 for t in y_true if t == "R")
    if n_r == 0:
        return None
    miss = sum(1 for t, p in zip(y_true, y_pred) if t == "R" and p == "S")
    return miss / n_r


def major_error(y_true: Sequence[str], y_pred: Sequence[str]) -> float | None:
    """P(predicted R | truly S). None when no susceptible isolate is present."""
    n_s = sum(1 for t in y_true if t == "S")
    if n_s == 0:
        return None
    miss = sum(1 for t, p in zip(y_true, y_pred) if t == "S" and p == "R")
    return miss / n_s


def evaluate(y_true: Sequence[str], y_pred: Sequence[str],
             labels: Sequence[str] | None = None) -> dict:
    """Full metric set for one fold."""
    labs = list(labels) if labels else sorted(set(y_true) | set(y_pred))
    n = len(y_true)
    acc = sum(1 for t, p in zip(y_true, y_pred) if t == p) / n if n else None
    prevalence = {lab: sum(1 for t in y_true if t == lab) / n if n else None
                  for lab in labs}
    i_errors = sum(1 for t, p in zip(y_true, y_pred)
                   if (t == "I") != (p == "I") and t != p)
    return {
        "n": n,
        "labels": labs,
        "balanced_accuracy": balanced_accuracy(y_true, y_pred, labs),
        "macro_f1": macro_f1(y_true, y_pred, labs),
        "very_major_error": very_major_error(y_true, y_pred),
        "major_error": major_error(y_true, y_pred),
        "accuracy": acc,                      # never the headline
        "per_class_recall": per_class_recall(y_true, y_pred, labs),
        "prevalence": prevalence,
        "n_errors_involving_I": i_errors,     # reported, not folded into VME/ME
        "confusion": {f"{a}->{b}": c
                      for (a, b), c in confusion(y_true, y_pred, labs).items()},
    }


def bootstrap_ci(y_true: Sequence[str], y_pred: Sequence[str], metric: str,
                 n_boot: int = 2000, seed: int = 20118,
                 labels: Sequence[str] | None = None) -> dict:
    """Percentile bootstrap CI for one metric, resampling isolates.

    n_boot and seed are fixed by the pre-registration. The seed is passed
    explicitly rather than drawn from global state so a run is reproducible.
    """
    fns = {
        "balanced_accuracy": lambda a, b: balanced_accuracy(
            a, b, list(labels) if labels else sorted(set(a) | set(b))),
        "macro_f1": lambda a, b: macro_f1(
            a, b, list(labels) if labels else sorted(set(a) | set(b))),
        "very_major_error": very_major_error,
        "major_error": major_error,
    }
    if metric not in fns:
        raise ValueError(f"unknown metric {metric}")
    fn = fns[metric]
    yt, yp = np.asarray(y_true, dtype=object), np.asarray(y_pred, dtype=object)
    rng = np.random.default_rng(seed)
    n = len(yt)
    vals: list[float] = []
    for _ in range(n_boot):
        pick = rng.integers(0, n, n)
        v = fn(yt[pick].tolist(), yp[pick].tolist())
        if v is not None:
            vals.append(v)
    if not vals:
        return {"point": fn(y_true, y_pred), "lo": None, "hi": None,
                "n_boot_valid": 0}
    return {
        "point": fn(list(y_true), list(y_pred)),
        "lo": float(np.percentile(vals, 2.5)),
        "hi": float(np.percentile(vals, 97.5)),
        "n_boot_valid": len(vals),
    }
