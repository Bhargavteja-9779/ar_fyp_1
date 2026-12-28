#!/usr/bin/env python3
"""Measure execution-layer behaviour: throughput, scaling, determinism, resumption.

This is the measurement behind Sections 3.4-3.5 of the Technology and Code
manuscript. Three claims are made in that manuscript's Section 2.7 and each is
checked here rather than asserted:

  THROUGHPUT   -- per-cell runtime, read from the runtime_s field that every
                  cell record carries, so this describes the real grid rather
                  than a synthetic benchmark.
  DETERMINISM  -- the same cell run twice produces the same numbers. Checked by
                  re-running a sample of already-completed cells into a separate
                  directory (RESISTNET_RESULTS_DIR) and comparing the pooled and
                  per-fold metrics exactly. Runtime is excluded from the
                  comparison; nothing else is.
  RESUMPTION   -- a cell whose record exists is reused, not recomputed. Checked
                  by timing a re-invocation over completed cells.

Usage:
    python3 -I scripts/throughput_bench.py --determinism-cells 6
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import statistics
import subprocess
import sys
import time

OUT = "results/throughput_bench.json"
LOGS = "results/experiment_logs"


def _pct(xs: list[float], q: float) -> float:
    xs = sorted(xs)
    if not xs:
        return float("nan")
    i = min(len(xs) - 1, max(0, int(round(q * (len(xs) - 1)))))
    return xs[i]


def read_runtimes() -> dict:
    by_model: dict[str, list[float]] = {}
    by_regime: dict[str, list[float]] = {}
    all_rt: list[float] = []
    sizes: list[tuple[int, float]] = []
    n_bad = 0

    for f in glob.glob(os.path.join(LOGS, "*.json")):
        try:
            with open(f, encoding="utf-8") as fh:
                d = json.load(fh)
        except (json.JSONDecodeError, OSError):
            n_bad += 1
            continue
        rt = d.get("runtime_s")
        if rt is None:
            n_bad += 1
            continue
        cell = d.get("cell") or {}
        all_rt.append(rt)
        by_model.setdefault(cell.get("model", "?"), []).append(rt)
        by_regime.setdefault(cell.get("split_regime", "?"), []).append(rt)
        if d.get("n_genomes"):
            sizes.append((d["n_genomes"], rt))

    def summ(xs: list[float]) -> dict:
        if not xs:
            return {"n": 0}
        return {"n": len(xs), "median_s": round(statistics.median(xs), 3),
                "p25_s": round(_pct(xs, 0.25), 3),
                "p75_s": round(_pct(xs, 0.75), 3),
                "max_s": round(max(xs), 3),
                "total_cpu_s": round(sum(xs), 1)}

    out = {
        "n_cells": len(all_rt),
        "n_records_unreadable_or_missing_runtime": n_bad,
        "overall": summ(all_rt),
        "by_model": {k: summ(v) for k, v in sorted(by_model.items())},
        "by_split_regime": {k: summ(v) for k, v in sorted(by_regime.items())},
    }
    if all_rt:
        out["overall"]["total_cpu_hours"] = round(sum(all_rt) / 3600, 2)
    if sizes:
        # Cost against cohort size, as tertiles rather than a fitted model: the
        # relationship is not claimed to be any particular functional form.
        sizes.sort()
        k = max(1, len(sizes) // 3)
        bands = [("small", sizes[:k]), ("medium", sizes[k:2 * k]),
                 ("large", sizes[2 * k:])]
        out["by_cohort_size_tertile"] = {
            name: {"n": len(b),
                   "genomes_min": b[0][0], "genomes_max": b[-1][0],
                   "median_s": round(statistics.median([r for _, r in b]), 3)}
            for name, b in bands if b
        }
    return out


def check_determinism(n_cells: int) -> dict:
    """Re-run already-completed cells into a scratch directory and compare."""
    scratch = os.path.join(os.environ.get("TMPDIR", "/tmp"),
                           f"resistnet_determinism_{os.getpid()}")
    os.makedirs(scratch, exist_ok=True)

    env = dict(os.environ, RESISTNET_RESULTS_DIR=scratch)
    t0 = time.time()
    proc = subprocess.run(
        [sys.executable, "-I", "scripts/run_experiments.py",
         "--experiment", "e2", "--pairs", "23", "--max-cells", str(n_cells)],
        capture_output=True, text=True, env=env, timeout=3600,
    )
    elapsed = round(time.time() - t0, 1)

    produced = sorted(glob.glob(os.path.join(scratch, "*.json")))
    compared, identical, differing = 0, 0, []

    for f in produced:
        orig = os.path.join(LOGS, os.path.basename(f))
        if not os.path.exists(orig):
            continue
        with open(f, encoding="utf-8") as fh:
            new = json.load(fh)
        with open(orig, encoding="utf-8") as fh:
            old = json.load(fh)
        compared += 1
        # Runtime is wall-clock and is expected to differ. Everything else,
        # including every metric and the realised label distribution, must not.
        keys = ["cell", "n_genomes", "n_folds_run", "label_distribution",
                "pooled", "bootstrap_ci", "per_fold"]
        same = all(new.get(k) == old.get(k) for k in keys)
        if same:
            identical += 1
        else:
            diff = [k for k in keys if new.get(k) != old.get(k)]
            differing.append({"cell_id": new.get("cell_id"),
                              "fields_that_differ": diff})

    for f in produced:
        try:
            os.remove(f)
        except OSError:
            pass
    try:
        os.rmdir(scratch)
    except OSError:
        pass

    return {
        "rerun_exit_code": proc.returncode,
        "rerun_wall_s": elapsed,
        "n_cells_reproduced": len(produced),
        "n_cells_compared_against_archive": compared,
        "n_identical": identical,
        "n_differing": len(differing),
        "differing": differing,
        "fields_compared": ["cell", "n_genomes", "n_folds_run",
                            "label_distribution", "pooled", "bootstrap_ci",
                            "per_fold"],
        "field_excluded": "runtime_s (wall-clock, expected to vary)",
        "verdict": ("DETERMINISTIC over the sample"
                    if compared and not differing else
                    "NOT DETERMINISTIC" if differing else
                    "INCONCLUSIVE -- no overlap with the archive"),
        "_stderr_tail": proc.stderr[-500:] if proc.returncode else "",
    }


def check_resumption() -> dict:
    """A grid invocation over completed cells must do no work."""
    t0 = time.time()
    proc = subprocess.run(
        [sys.executable, "-I", "scripts/run_experiments.py",
         "--experiment", "e2", "--pairs", "23", "--dry-run"],
        capture_output=True, text=True, timeout=3600,
    )
    elapsed = round(time.time() - t0, 1)
    line = next((ln for ln in proc.stdout.splitlines()
                 if "already" in ln and "cells" in ln), "")
    return {"exit_code": proc.returncode, "wall_s": elapsed,
            "driver_report": line.strip(),
            "_note": ("Wall time here is dominated by loading the record table "
                      "and rebuilding cohorts, which happens before any cell is "
                      "considered; it is not per-cell cost.")}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--determinism-cells", type=int, default=6)
    ap.add_argument("--skip-determinism", action="store_true")
    a = ap.parse_args()

    out = {
        "_description": (
            "Execution-layer measurements for the ResistNet pipeline: per-cell "
            "runtime read from the real grid, plus determinism and resumption "
            "checks. Generated by scripts/throughput_bench.py."
        ),
        "host": {"cpu_count": os.cpu_count()},
        "runtime": read_runtimes(),
    }
    print(f"cells with runtime: {out['runtime']['n_cells']:,}")
    print(f"  median {out['runtime']['overall'].get('median_s')} s, "
          f"total {out['runtime']['overall'].get('total_cpu_hours')} CPU-hours")

    print("\nresumption check ...", flush=True)
    out["resumption"] = check_resumption()
    print(f"  {out['resumption']['driver_report']}")

    if not a.skip_determinism:
        print(f"\ndeterminism check on {a.determinism_cells} cells ...",
              flush=True)
        out["determinism"] = check_determinism(a.determinism_cells)
        d = out["determinism"]
        print(f"  compared {d['n_cells_compared_against_archive']}, "
              f"identical {d['n_identical']}, differing {d['n_differing']}")
        print(f"  verdict: {d['verdict']}")

    os.makedirs("results", exist_ok=True)
    tmp = OUT + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
        fh.write("\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, OUT)
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
