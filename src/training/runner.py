"""
ResistNet -- the experiment runner.

Executes one (pair, label convention, cohort rule, intermediate rule, split
regime, model, seed) cell and writes its result to disk.

RESUMABILITY IS A CORRECTNESS REQUIREMENT, NOT AN OPTIMISATION
  The container this runs in is reclaimed after a period of inactivity, and the
  full grid takes 10-14 h. Each cell therefore writes a self-contained JSON
  result keyed by a deterministic cell id, and the driver skips any cell whose
  file already exists. A reclaimed container costs only the cell in flight.

NO HYPERPARAMETER SEARCH
  Hyperparameters are fixed a priori and identical across every convention.
  The pre-registered requirement is that the budget be the SAME across
  conventions, not that it be tuned; a fixed setting satisfies it and keeps the
  grid from multiplying. Tuning per convention would also confound the
  measurement, since a convention could then look better merely by being
  luckier in the search.
"""
from __future__ import annotations

import hashlib
import json
import os
import time
from dataclasses import asdict, dataclass
from typing import Sequence

import numpy as np

from evaluation.metrics import bootstrap_ci, evaluate

#: Overridable so that a determinism check can run the same cells into a
#: separate directory and compare, without touching the real archive. Reading it
#: from the environment rather than threading a parameter through keeps the cell
#: addressing identical in both runs, which is the point of the comparison.
RESULTS_DIR = os.environ.get("RESISTNET_RESULTS_DIR", "results/experiment_logs")

#: Fixed a priori. Identical across every convention.
MODEL_CONFIGS = {
    "majority": {},
    "logreg_l2": {"alpha": 1.0, "max_iter": 1000},
    # max_iter raised from 300 after saga failed to converge on real cohorts.
    # An unconverged model is an undertrained one, and the protocol forbids
    # weakening a baseline.
    "logreg_elasticnet": {"alpha": 0.01, "l1_ratio": 0.5, "solver": "saga",
                          "max_iter": 3000, "tol": 1e-3},
    "random_forest": {"n_estimators": 300, "n_jobs": 1, "random_state": 0},
    "lightgbm": {"n_estimators": 300, "n_jobs": 1, "verbose": -1,
                 "random_state": 0},
    #: A deliberately higher-capacity model, added to answer a reviewer
    #: objection rather than to win a benchmark: if the construction effects
    #: this paper measures only appear on weak models, they are an artefact of
    #: the models and not of the data. More trees, deeper leaves, a slower
    #: learning rate and a smaller leaf floor than the standard configuration.
    "lightgbm_large": {"n_estimators": 800, "num_leaves": 63,
                       "learning_rate": 0.05, "min_child_samples": 5,
                       "n_jobs": 1, "verbose": -1, "random_state": 0},
}


@dataclass(frozen=True)
class Cell:
    species: str
    drug: str
    label_convention: str
    admission: str
    intermediate: str
    split_regime: str
    model: str
    seed: int
    fixed_genome_set: bool

    def cell_id(self) -> str:
        raw = json.dumps(asdict(self), sort_keys=True)
        return hashlib.sha256(raw.encode()).hexdigest()[:20]

    def path(self) -> str:
        return os.path.join(RESULTS_DIR, f"{self.cell_id()}.json")

    def done(self) -> bool:
        return os.path.exists(self.path())


def build_matrix(genome_ids: Sequence[str], genes_by_genome: dict[str, list[str]],
                 vocabulary: Sequence[str] | None = None,
                 min_count: int = 5) -> tuple[np.ndarray, list[str]]:
    """Gene presence/absence matrix.

    When `vocabulary` is None it is built from the genomes supplied, which must
    therefore be TRAINING genomes only -- building it from all genomes would fit
    a preprocessing step on the test fold, which the pre-registration forbids.
    The driver always passes an explicit vocabulary for the test fold.
    """
    if vocabulary is None:
        counts: dict[str, int] = {}
        for g in genome_ids:
            for gene in genes_by_genome.get(g, []):
                counts[gene] = counts.get(gene, 0) + 1
        vocabulary = sorted(k for k, v in counts.items() if v >= min_count)
    index = {g: i for i, g in enumerate(vocabulary)}
    X = np.zeros((len(genome_ids), len(vocabulary)), dtype=np.float32)
    for r, gid in enumerate(genome_ids):
        for gene in genes_by_genome.get(gid, []):
            c = index.get(gene)
            if c is not None:
                X[r, c] = 1.0
    return X, list(vocabulary)


CATALOGUE_RULE = "data/reference/catalogue_rule.json"
_CATALOGUE: dict[str, set[str]] | None = None


def catalogue_genes(drug: str) -> set[str]:
    """Genes the archive attributes to this drug, for the catalogue baseline."""
    global _CATALOGUE
    if _CATALOGUE is None:
        with open(CATALOGUE_RULE, encoding="utf-8") as fh:
            _CATALOGUE = {k: set(v)
                          for k, v in json.load(fh)["rule"].items()}
    return _CATALOGUE.get(drug, set())


def _fit_predict(model: str, X_tr, y_tr, X_te, seed: int,
                 ctx: dict | None = None) -> np.ndarray:
    """Train and predict. The untrained baselines are handled without sklearn."""
    if model == "majority":
        vals, counts = np.unique(y_tr, return_counts=True)
        return np.full(len(X_te), vals[int(np.argmax(counts))], dtype=object)

    if model == "catalogue":
        # The clinical incumbent: call an isolate Resistant if it carries any
        # known determinant for this drug, otherwise Susceptible.
        #
        # This reads the test genomes' gene calls DIRECTLY rather than the
        # training-derived feature matrix. A real catalogue tool inspects the
        # genome in front of it and is not limited to determinants that happened
        # to occur in some training set; scoring it through the training
        # vocabulary would drop any determinant absent from the training
        # genomes and weaken the baseline, which the protocol forbids.
        #
        # It uses no training labels at all, which is the point of it.
        ctx = ctx or {}
        wanted = catalogue_genes(ctx.get("drug", ""))
        by_genome = ctx.get("genes_by_genome") or {}
        ids = ctx.get("test_ids") or []
        if not wanted or not ids:
            # No determinant is catalogued for this drug, so the catalogue
            # detects nothing and calls everything susceptible. Reported as
            # such rather than skipped: it is the incumbent's real behaviour
            # where no catalogue entry exists.
            return np.full(len(X_te), "S", dtype=object)
        return np.asarray(
            ["R" if wanted & set(by_genome.get(g, ())) else "S" for g in ids],
            dtype=object)

    cfg = dict(MODEL_CONFIGS[model])
    if model.startswith("logreg"):
        from sklearn.linear_model import LogisticRegression
        clf = LogisticRegression(**cfg)
    elif model == "random_forest":
        from sklearn.ensemble import RandomForestClassifier
        cfg["random_state"] = seed
        clf = RandomForestClassifier(**cfg)
    elif model.startswith("lightgbm"):
        import lightgbm as lgb
        cfg["random_state"] = seed
        clf = lgb.LGBMClassifier(**cfg)
    else:
        raise ValueError(f"unknown model {model}")

    # A single-class training fold cannot be fitted; predict that class.
    if len(np.unique(y_tr)) < 2:
        return np.full(len(X_te), y_tr[0], dtype=object)
    clf.fit(X_tr, y_tr)
    return np.asarray(clf.predict(X_te), dtype=object)


def write_unrunnable(cell: Cell, reason: str, n_genomes: int = 0,
                     extra: dict | None = None) -> dict:
    """Record a cell that CANNOT be run, so that it is accounted for.

    Some cells have no valid evaluation: a grouped split needs enough distinct
    groups to form folds, and a temporal split needs enough dated isolates, and
    where the archive's provenance metadata is too sparse neither is defined.

    Before this existed the driver skipped such cells with a bare `continue`.
    Nothing was written, so the cell reappeared as "to run" on every subsequent
    invocation, the grid could never report itself complete, and -- worse -- the
    cell was absent from the results with no recorded reason, which is exactly
    the silent exclusion this project's protocol forbids. An absent cell and an
    impossible cell looked identical.

    The record written here carries `unrunnable` and no metrics, so aggregation
    can count it and exclude it without mistaking it for a result.
    """
    os.makedirs(RESULTS_DIR, exist_ok=True)
    result = {
        "cell_id": cell.cell_id(),
        "cell": asdict(cell),
        "n_genomes": int(n_genomes),
        "unrunnable": reason,
        "pooled": {},
        "bootstrap_ci": {},
        "per_fold": [],
        "runtime_s": 0.0,
        "extra": extra or {},
    }
    tmp = cell.path() + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(result, fh, indent=1, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, cell.path())
    return result


def run_cell(cell: Cell, genome_ids: Sequence[str], labels: Sequence[str],
             genes_by_genome: dict[str, list[str]],
             folds: Sequence[tuple[np.ndarray, np.ndarray]],
             extra: dict | None = None) -> dict:
    """Run one cell across its folds and write the result. Idempotent."""
    os.makedirs(RESULTS_DIR, exist_ok=True)
    if cell.done():
        with open(cell.path()) as fh:
            return json.load(fh)

    t0 = time.time()
    y = np.asarray(labels, dtype=object)
    gid = list(genome_ids)
    per_fold: list[dict] = []
    all_true: list[str] = []
    all_pred: list[str] = []

    for fi, (tr, te) in enumerate(folds):
        if len(tr) == 0 or len(te) == 0:
            continue
        tr_ids = [gid[i] for i in tr]
        te_ids = [gid[i] for i in te]
        # Vocabulary from TRAINING genomes only.
        X_tr, vocab = build_matrix(tr_ids, genes_by_genome)
        if X_tr.shape[1] == 0:
            per_fold.append({"fold": fi, "skipped": "empty_vocabulary"})
            continue
        X_te, _ = build_matrix(te_ids, genes_by_genome, vocabulary=vocab)
        y_tr, y_te = y[tr], y[te]
        pred = _fit_predict(cell.model, X_tr, y_tr, X_te, cell.seed,
                            ctx={"drug": cell.drug, "test_ids": te_ids,
                                 "genes_by_genome": genes_by_genome})
        m = evaluate(y_te.tolist(), pred.tolist())
        m["fold"] = fi
        m["n_train"] = int(len(tr))
        m["n_features"] = int(X_tr.shape[1])
        per_fold.append(m)
        all_true.extend(y_te.tolist())
        all_pred.extend(pred.tolist())

    pooled = evaluate(all_true, all_pred) if all_true else {}
    cis = {}
    if all_true:
        for metric in ("balanced_accuracy", "macro_f1", "very_major_error",
                       "major_error"):
            cis[metric] = bootstrap_ci(all_true, all_pred, metric,
                                       n_boot=2000, seed=20118)

    result = {
        "cell_id": cell.cell_id(),
        "cell": asdict(cell),
        "n_genomes": len(gid),
        "n_folds_run": len([f for f in per_fold if "skipped" not in f]),
        "label_distribution": {k: int(v) for k, v in
                               zip(*np.unique(y, return_counts=True))},
        "pooled": pooled,
        "bootstrap_ci": cis,
        "per_fold": per_fold,
        "runtime_s": round(time.time() - t0, 2),
        "extra": extra or {},
    }
    tmp = cell.path() + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(result, fh, indent=1, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, cell.path())   # atomic: a reclaim cannot leave a partial file
    return result
