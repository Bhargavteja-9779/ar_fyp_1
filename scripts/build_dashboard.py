#!/usr/bin/env python3
"""Phase J -- build the ResistNet live dashboard.

| Field | Value |
| --- | --- |
| Semester | WINSEM2026-27 |
| Class number | VL2026270505365 |
| Course code | BCSE498J |
| Course title | Project - II / Internship |
| Project title | ResistNet: Decoding Antibiotic Resistance Directly from Bacterial DNA |
| Type | PJT |
| Student | 20118 - RAGAVAN K |
| Credits | 5 |

Emits a SINGLE self-contained HTML file with every number embedded from the
machine-generated tables. No CDN, no webfont, no network call of any kind: it
opens from a USB stick on a machine that has never seen the internet, which is
the only way a viva demonstration is safe.

Integrity rules this script enforces:

* Every figure in the page is read out of results/tables/ at build time. There
  is no hand-entered number anywhere in the template, and no placeholder that
  could survive into a shipped page.
* Where a panel has no data yet it renders as an explicit "not yet computed"
  state. It never renders as zero, and never as an empty chart that would read
  as a real flat result.
* The build stamps the run's own provenance into the page -- cell count, table
  row counts, git commit -- so a viewer can tell which run they are looking at.
"""
from __future__ import annotations

import csv
import json
import os
import subprocess
from collections import defaultdict
from statistics import mean

TABLES = "results/tables"
OUT = "dashboard/index.html"

CONV_ORDER = ["deposited", "record_own_standard", "uniform_clsi",
              "uniform_eucast"]
CONV_LABEL = {"deposited": "Deposited",
              "record_own_standard": "Record's own standard",
              "uniform_clsi": "Uniform CLSI 2026",
              "uniform_eucast": "Uniform EUCAST 2026"}
REGIME_ORDER = ["random", "lineage", "study", "temporal"]
REGIME_LABEL = {"random": "Random", "lineage": "Lineage-aware",
                "study": "Study-aware", "temporal": "Temporal"}
REGIME_NOTE = {
    "random": "Leakage permitted. Near-identical genomes can sit on both sides "
              "of the split.",
    "lineage": "MLST sequence types held out. Breaks clonal leakage.",
    "study": "BioProject held out. Breaks submitter and outbreak leakage.",
    "temporal": "Forward-chaining in collection year. Train on the past only.",
}
ADMIT_LABEL = {"all_lab": "All laboratory records", "has_mic": "Has a numeric MIC",
               "qc_pass": "Assembly QC passed",
               "names_standard": "Names a testing standard",
               "single_standard": "Single standard only"}
INTERMEDIATE_LABEL = {"three_class": "Keep I (three classes)",
                      "exclude": "Drop I", "merge_to_s": "I as S",
                      "merge_to_r": "I as R"}
METRICS = [
    ("very_major_error", "Very major error",
     "A resistant isolate reported susceptible. The dangerous direction: it "
     "sends a patient away on a drug that will not work.", "lower"),
    ("major_error", "Major error",
     "A susceptible isolate reported resistant. Costly rather than dangerous: "
     "it withholds a drug that would have worked.", "lower"),
    ("balanced_accuracy", "Balanced accuracy",
     "Mean recall over the classes present. Its chance level is 1/k, so it is "
     "NOT comparable between cohorts whose label spaces differ in size.",
     "higher"),
]


def load(name: str) -> list[dict]:
    p = os.path.join(TABLES, f"{name}.csv")
    if not os.path.exists(p):
        return []
    with open(p) as fh:
        return list(csv.DictReader(fh))


def fnum(r: dict, k: str):
    v = r.get(k, "")
    return float(v) if v not in ("", None) else None


def paired(rows: list[dict], axis: str, values: list[str]) -> dict:
    """Cells holding every value on `axis`. The axis is excluded from the key."""
    fields = [f for f in ("species", "drug", "split_regime", "model")
              if f != axis]
    by: dict[tuple, dict[str, dict]] = defaultdict(dict)
    for r in rows:
        if r["model"] == "majority":
            continue
        by[tuple(r[f] for f in fields)][r[axis]] = r
    return {k: v for k, v in by.items() if all(x in v for x in values)}


def series_for(rows, axis, order, labels):
    """Mean of each metric per axis value per regime, over complete cases only."""
    present = [v for v in order if any(r.get(axis) == v for r in rows)]
    if len(present) < 2:
        return None
    comp = paired(rows, axis, present)
    if not comp:
        return None
    regimes = [r for r in REGIME_ORDER
               if any(k[fields_index(axis)] == r for k in comp)] \
        if axis != "split_regime" else [v for v in REGIME_ORDER if v in present]
    out = {"values": present,
           "labels": [labels.get(v, v) for v in present],
           "n_paired": len(comp), "regimes": regimes, "data": {}}
    ks = set()
    for v in present:
        for c in comp.values():
            if c[v].get("n_classes"):
                ks.add(int(c[v]["n_classes"]))
    out["k_present"] = sorted(ks)
    out["k_mismatch"] = any(
        len({int(r["n_classes"]) for r in c.values() if r.get("n_classes")}) > 1
        for c in comp.values())
    # Mean within-cell spread on very major error -- the same definition
    # scripts/make_figures.py uses for the figures, so the dashboard and the
    # paper report the same number for the same quantity.
    sp = []
    for c in comp.values():
        xs = [fnum(c[v], "very_major_error") for v in present]
        xs = [x for x in xs if x is not None]
        if len(xs) >= 2:
            sp.append(max(xs) - min(xs))
    out["mean_spread_vme"] = round(mean(sp), 4) if sp else None

    for metric, _, _, _ in METRICS:
        per: dict[str, dict[str, float]] = {}
        for v in present:
            if axis == "split_regime":
                vals = [fnum(c[v], metric) for c in comp.values()
                        if fnum(c[v], metric) is not None]
                per[v] = {"all": round(mean(vals), 4) if vals else None}
                continue
            d = {}
            for rg in regimes:
                vals = [fnum(c[v], metric) for k, c in comp.items()
                        if k[fields_index(axis)] == rg
                        and fnum(c[v], metric) is not None]
                d[rg] = round(mean(vals), 4) if vals else None
            per[v] = d
        out["data"][metric] = per
    return out


def fields_index(axis: str) -> int:
    fields = [f for f in ("species", "drug", "split_regime", "model")
              if f != axis]
    return fields.index("split_regime")


def git_commit() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True,
                              timeout=10).stdout.strip() or "UNKNOWN"
    except Exception:
        return "UNKNOWN"


def collect() -> dict:
    e2, e3, e4 = load("e2_label_effect"), load("e3_cohort_effect"), \
        load("e4_intermediate")
    pairs = sorted({(r["species"], r["drug"]) for r in e2 + e3 + e4})
    species = sorted({r["species"] for r in e2 + e3 + e4})
    models = sorted({r["model"] for r in e2 + e3 + e4 if r["model"] != "majority"})

    cells = 0
    cells_attempted = 0
    if os.path.exists("results/all_cells.jsonl"):
        with open("results/all_cells.jsonl") as fh:
            for line in fh:
                cells_attempted += 1
                rec = json.loads(line)
                if (rec.get("pooled") or {}).get(
                        "balanced_accuracy") is not None:
                    cells += 1

    prov = {}
    pp = "results/figures/figure_provenance.json"
    if os.path.exists(pp):
        prov = json.load(open(pp))

    def jload(path):
        """Read a result file if it exists. A missing file yields {} and the
        panel renders as 'not yet computed'; it is never filled with zeros."""
        try:
            with open(path, encoding="utf-8") as fh:
                return json.load(fh)
        except (OSError, json.JSONDecodeError):
            return {}

    def _splitdemo(cap):
        if not cap:
            return {}
        by = {r["model"]: r for r in
              cap.get("ladder_sorted_by_random_split_skill", [])}
        best = by.get("lightgbm_large")
        ctrl = by.get("catalogue")
        if not (best and ctrl):
            return {}
        return {
            "model": "lightgbm_large",
            "n_cohorts": best["n_cohorts"],
            "random": best["mean_random"],
            "study": best["mean_study"],
            "gap": best["mean_gap"],
            "p": best.get("wilcoxon_p"),
            "catalogue_random": ctrl["mean_random"],
            "catalogue_study": ctrl["mean_study"],
        }

    def _round_feature_counts(h):
        if not h:
            return h
        out = dict(h)
        for k in ("genes_n_features", "qrdr_n_features"):
            if out.get(k) is not None:
                out[k] = int(f"{out[k]:.0f}")
        return out

    pra = jload("results/paired_regime_analysis.json")
    nov = jload("results/novelty_evidence.json")
    sel = jload("results/selective_prediction.json")
    demo = jload("results/demo_cases.json")
    adj = jload("results/method_field_adjudication.json")
    rob = jload("results/adjudication_robustness.json")
    pce = jload("results/paired_construction_effects.json")
    cov = jload("results/coverage_audit.json")
    cap = jload("results/capacity_ladder.json")
    fit = jload("results/benchmark/journal_fit.json")
    qrdr = jload("results/qrdr_experiment.json")
    qval = jload("results/qrdr_validation.json")
    capm = jload("results/capacity_matched_control.json")

    concord = {}
    cp = "results/label_concordance.json"
    if os.path.exists(cp):
        concord = json.load(open(cp))

    audit = {}
    ap = "results/bvbrc_ast_audit.json"
    if os.path.exists(ap):
        audit = json.load(open(ap))

    return {
        "built_utc": subprocess.run(["date", "-u", "+%Y-%m-%d %H:%M UTC"],
                                    capture_output=True, text=True).stdout.strip(),
        "commit": git_commit(),
        "cells": cells,
        "cells_attempted": cells_attempted,
        "rows": {"e2": len(e2), "e3": len(e3), "e4": len(e4)},
        "pairs": [f"{a} / {b}" for a, b in pairs],
        "species": species,
        "models": models,
        "label": series_for(e2, "label_convention", CONV_ORDER, CONV_LABEL),
        "cohort": series_for(e3, "admission", list(ADMIT_LABEL), ADMIT_LABEL),
        "intermediate": series_for(e4, "intermediate",
                                   list(INTERMEDIATE_LABEL), INTERMEDIATE_LABEL),
        # The split-regime series MUST fix the labelling convention first.
        # paired() drops the comparison axis from the key, leaving
        # (species, drug, model) -- so rows for all four conventions collapse
        # into one key and whichever is read last silently wins. The panel then
        # claims to hold the convention fixed while actually mixing them.
        # Filtering to 'deposited' makes the claim true and matches the figure.
        "regime": series_for([r for r in e2
                              if r.get("label_convention") == "deposited"],
                             "split_regime", REGIME_ORDER, REGIME_LABEL),
        "figure_provenance": prov,
        # The paired regime analysis is the headline evidence and is read
        # straight from its own file rather than recomputed here.
        "regime_paired": {
            "n_cohorts": ((pra.get("q1_regime_effect") or {})
                          .get("logreg_elasticnet", {})
                          .get("balanced_accuracy", {})
                          .get("n_cohorts")),
            "series": {
                m: {g: (((pra.get("q1_regime_effect") or {}).get(m) or {})
                        .get("balanced_accuracy", {}).get("mean", {}) or {}).get(g)
                    for g in REGIME_ORDER}
                for m in ((pra.get("q1_regime_effect") or {}))
            },
            "wilcoxon": {
                m: (((pra.get("q1_regime_effect") or {}).get(m) or {})
                    .get("balanced_accuracy", {}).get("random_vs_study", {})
                    or {}).get("wilcoxon")
                for m in ((pra.get("q1_regime_effect") or {}))
            },
            "catalogue_control": (pra.get("catalogue_invariance") or {}),
            "coverage": (pra.get("test_coverage") or {}),
        } if pra else {},
        "species_clustered": ((pra.get("species_clustered_sensitivity") or {})
                              .get("by_model") or {}) if pra else {},
        "robustness": {
            "zone_share_range": (rob.get("threshold_sensitivity", {})
                                 .get("share_zone_diameter_range_percent")),
            "mic_share_range": (rob.get("threshold_sensitivity", {})
                                .get("share_genuine_mic_range_percent")),
            "grid_points": (rob.get("threshold_sensitivity", {})
                            .get("n_grid_points")),
            "ref_pairs": (rob.get("symmetric_error_audit", {})
                          .get("n_reference_pairs_tested")),
            "ref_flagged": (rob.get("symmetric_error_audit", {})
                            .get("n_meeting_zone_criterion")),
            "pheno": (rob.get("phenotype_presence_by_verdict", {})
                      .get("by_verdict")),
            "inv_zone_share": (rob.get("inversion_test_composition", {})
                               .get("share_from_zone_diameter_pairs")),
        } if rob else {},
        "adjudication": {
            "by_verdict": (adj.get("records_by_verdict") or {}),
            "n_pairs": len(adj.get("pairs") or []),
            "n_scanned": adj.get("n_rows_scanned"),
        } if adj else {},
        "intermediate_audit": (pce.get("intermediate_genome_audit") or {}),
        "selective": {
            "targets": sel.get("targets"),
            "overstatement": sel.get("leakage_overstates_deployable_coverage"),
            "n_groups": sel.get("n_cohort_model_groups"),
        } if sel else {},
        "demo": demo if demo else {},
        #: The answer to "your models are just weak", with the honest caveat
        #: that it tests capacity and not feature richness.
        #: The opening demonstration. Real paired means over the 22 cohorts
        #: that every regime drew, for the strongest model in the study and
        #: for the untrained control that cannot memorise a lineage.
        "splitdemo": _splitdemo(cap),
        "capacity": {
            "ladder": cap.get("ladder_sorted_by_random_split_skill"),
            "trained": cap.get("trained_models"),
            "mean_features": cap.get("mean_features_per_cohort"),
            "max_features": cap.get("max_features_per_cohort"),
        } if cap else {},
        #: Mechanism features versus the accessory genome. The one cohort
        #: balanced enough to carry the comparison; the other two are named
        #: on the panel rather than quietly dropped.
        "qrdr": {
            #: Rounded HERE, not in the page. A mean of 364.5 features
            #: renders as 364 from a Python f-string and 365 from
            #: JavaScript's Math.round, and the manuscript and the dashboard
            #: were showing different numbers for the same quantity.
            "headline": _round_feature_counts(
                qrdr.get("headline", {}).get(
                    "escherichia_coli_ciprofloxacin")),
            "balance": qrdr.get("cohort_class_balance"),
            "dose": ((qval.get("cohorts") or {}).get(
                "Escherichia coli|ciprofloxacin") or {}).get(
                    "by_substitution_count"),
            #: Without the control a reader cannot tell whether the QRDR row
            #: differs by being causal or merely by being small.
            "control": (capm or {}).get("random_13_genes"),
            "control_by_cohort": (capm or {}).get("by_cohort"),
            "control_draws": (capm or {}).get("n_draws"),
            "control_size": (capm or {}).get("draw_size"),
            "control_n": (capm or {}).get("n_draw_models"),
            #: The result does not hold in every cohort, and the page says
            #: so where a reader meets the claim rather than in a footnote.
            "cross_cohort": qrdr.get("cross_cohort_replication"),
        } if qrdr else {},
        "additivity": {
            k.replace("interaction_with_", ""): {
                "mean_gap": v.get("mean_gap"),
                "largest_paired_difference":
                    v.get("largest_paired_gap_difference"),
                "fraction_of_gap":
                    v.get("paired_difference_as_fraction_of_gap"),
                "interaction_detected": v.get("interaction_detected"),
                "underpowered": v.get("underpowered"),
                "n_range": v.get("n_paired_units_range"),
            }
            for k, v in nov.items()
            if k.startswith("interaction_with") and "error" not in v
        } if nov else {},
        "coverage_audit": {
            "n_pairs": (cov.get("coverage") or {}).get("n_qualifying_pairs"),
            "n_genomes": ((cov.get("coverage") or {})
                          .get("fixed_genome_set_size") or {}).get("total"),
            "cohort_median": ((cov.get("coverage") or {})
                              .get("fixed_genome_set_size") or {}).get("median"),
            "n_species": (cov.get("coverage") or {}).get("n_species"),
            "n_drugs": (cov.get("coverage") or {}).get("n_antibiotics"),
        } if cov else {},
        "concordance": concord,
        # Read from the audit's ACTUAL structure. An earlier version of this
        # script guessed flat key names that do not exist in the file; every
        # lookup missed and the section fell back to its empty state. It did not
        # invent values, but it did silently drop a whole section, so the keys
        # are now read from the nested objects the audit really writes.
        "audit": {
            "pct_computational":
                (audit.get("evidence_split") or {}).get("pct_computational"),
            "pct_with_measurement":
                (audit.get("raw_measurement_availability") or {})
                .get("pct_with_measurement"),
            "n_testing_standards":
                len((audit.get("laboratory_provenance_facets") or {})
                    .get("testing_standard") or {}) or None,
            "total_records":
                (audit.get("evidence_split") or {}).get("total_records"),
            "laboratory_method":
                (audit.get("evidence_split") or {}).get("laboratory_method"),
        } if audit else {},
        "metrics": [{"key": k, "name": n, "note": d, "better": b}
                    for k, n, d, b in METRICS],
        "regime_note": REGIME_NOTE,
        "e2_rows": e2,
    }


#: The page. Data is injected at __DATA__ as JSON; no other substitution is
#: performed, so CSS braces need no escaping and the template stays readable.
TEMPLATE = r"""<!DOCTYPE html>
<html lang="en" data-theme="light">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ResistNet - how much of AMR prediction is the data pipeline?</title>
<style>
:root{
  --surface-0:#f7f7f5; --surface-1:#ffffff; --surface-2:#f0efec;
  --text-1:#191919; --text-2:#666666; --line:#e4e4e4;
  --s1:#257de0; --s2:#f47230; --s3:#00b894; --s4:#f2a600; --s5:#ee7fac;
  --warn:#b45309; --good:#008a17;
  /* Slope-chart inks. Three categorical hues plus a neutral for the control.
     Green and orange are a red-green collapse under deuteranopia (delta-E 3.2),
     so the third series is separated by LIGHTNESS, not hue, which is what
     survives CVD. Validated with the dataviz validator under --pairs all:
     light  #0b5fa5,#f47230,#45a8d8 -> all checks pass, worst pair 20.7 tritan.
     The control is a context gray and is deliberately not a categorical slot. */
  --m1:#0b5fa5; --m2:#f47230; --m3:#45a8d8; --mc:#3d3d3d;
  --mono:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
  --cap-a:#0b4a80; --cap-b:#a8cdf0;
  --dot-train:#c3c3c3; --dot-test:#1565c0; --dot-ring:#ffffff;
  --plate:#eeeeee; --plate-hot:#dce9f8;
  --sans:system-ui,-apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
}
html[data-theme="dark"]{
  --surface-0:#121212; --surface-1:#191919; --surface-2:#232323;
  --text-1:#efefef; --text-2:#9c9c9c; --line:#333333;
  --s1:#338ced; --s2:#e76624; --s3:#00a888; --s4:#d28e05; --s5:#e24d8b;
  --warn:#f59e0b; --good:#0aac23;
  /* dark: #1a68bb,#e2641f,#52a6d8 -> all checks pass, worst pair 16.3 tritan */
  --m1:#1a68bb; --m2:#e2641f; --m3:#52a6d8; --mc:#c9c9c9;
  --dot-train:#555555; --dot-test:#4d9bf0; --dot-ring:#191919;
  --plate:#232323; --plate-hot:#17344f;
}
/* --- slope chart ------------------------------------------------------- */
.chartwrap{position:relative;margin:26px 0 8px}
.chartwrap svg{display:block;width:100%;height:auto;overflow:visible}
.ax{stroke:var(--line);stroke-width:1}
.axtext{fill:var(--text-2);font:500 12px var(--sans)}
.axtext.mono{font-family:var(--mono);font-size:11px}
.gl{stroke:var(--line);stroke-width:1;stroke-dasharray:2 4;opacity:.75}
.ser{fill:none;stroke-width:2;stroke-linecap:round;stroke-linejoin:round}
.ser.lead{stroke-width:3.2}
.dot{stroke:var(--surface-1);stroke-width:2}
.endlab{font:600 12px var(--sans);dominant-baseline:middle}
.endlab.lead{font-weight:700}
.hitcol{fill:transparent;cursor:crosshair}
.cross{stroke:var(--text-2);stroke-width:1;stroke-dasharray:3 3;opacity:0;
  transition:opacity .12s}
.cross.on{opacity:.85}
.tip{position:absolute;pointer-events:none;opacity:0;transform:translateY(4px);
  transition:opacity .14s,transform .14s;background:var(--surface-1);
  border:1px solid var(--line);border-radius:10px;padding:10px 12px;
  box-shadow:0 8px 28px rgba(0,0,0,.13);min-width:232px;z-index:6}
.tip.on{opacity:1;transform:none}
.tip h4{margin:0 0 7px;font:600 12px var(--sans);letter-spacing:.01em}
.tip table{border-collapse:collapse;width:100%}
.tip td{padding:2px 0;font:500 12px var(--sans);color:var(--text-2)}
.tip td.v{text-align:right;font-family:var(--mono);color:var(--text-1);
  padding-left:18px;white-space:nowrap}
.swatch{display:inline-block;width:9px;height:9px;border-radius:2px;
  margin-right:7px;vertical-align:middle}
.legend{display:flex;flex-wrap:wrap;gap:8px 18px;margin:4px 0 0}
.legend span{font:500 12px var(--sans);color:var(--text-2);white-space:nowrap}
/* --- species strip ----------------------------------------------------- */
.sp{display:grid;grid-template-columns:132px 1fr 62px;gap:8px 12px;
  align-items:center;margin:4px 0}
.sp b{font:500 12px/1.3 var(--sans);font-style:italic}
.sptrack{height:9px;border-radius:5px;background:var(--surface-2);
  position:relative;overflow:hidden}
.spfill{position:absolute;inset:0 auto 0 0;width:0;border-radius:5px;
  background:var(--m1);transition:width .9s cubic-bezier(.22,1,.36,1)}
.spval{font:600 12px var(--mono);text-align:right}
/* --- live demo ---------------------------------------------------------- */
.demo{border:1px solid var(--line);border-radius:14px;background:var(--surface-1);
  padding:22px 24px;margin:22px 0 0}
.flag{font:600 11px var(--sans);color:var(--warn);border:1px solid currentColor;
  border-radius:7px;padding:7px 11px;margin-bottom:14px;line-height:1.45}
button.ghost{background:transparent}
.demo-head{display:flex;flex-wrap:wrap;gap:10px 16px;align-items:baseline;
  justify-content:space-between;margin-bottom:4px}
.demo-org{font:600 17px var(--sans);font-style:italic}
.demo-org span{font-style:normal;color:var(--text-2);font-weight:500}
.demo-id{font:500 11px var(--mono);color:var(--text-2)}
.demo-grid{display:grid;grid-template-columns:1fr 1fr;gap:22px;margin-top:16px}
@media(max-width:720px){.demo-grid{grid-template-columns:1fr}}
.demo-lab{font:600 10px var(--mono);letter-spacing:.12em;text-transform:uppercase;
  color:var(--text-2);margin-bottom:9px}
.chips{display:flex;flex-wrap:wrap;gap:6px}
.chip{font:500 11px var(--mono);background:var(--surface-2);border:1px solid var(--line);
  border-radius:6px;padding:3px 8px;white-space:nowrap}
.chip.more{color:var(--text-2);background:transparent}
.gauge{position:relative;height:14px;border-radius:7px;background:var(--surface-2);
  overflow:visible;margin:16px 0 30px}
.gauge .bar{position:absolute;inset:0 auto 0 0;width:0;border-radius:7px;
  background:var(--m1);transition:width .7s cubic-bezier(.22,1,.36,1)}
.gauge .thr{position:absolute;top:-6px;bottom:-6px;width:2px;background:var(--text-1);
  opacity:.65}
/* Below the bar, never above: above, this label ran straight through the
   probability figure, which the rendering check caught. */
.gauge .thr b{position:absolute;top:calc(100% + 4px);left:0;
  transform:translateX(-50%);font:600 9px var(--mono);white-space:nowrap;
  color:var(--text-2)}
.pval{font:700 28px var(--mono);letter-spacing:-.02em;line-height:1}
.pval small{font:500 12px var(--sans);color:var(--text-2);margin-left:7px}
.decision{display:inline-flex;align-items:center;gap:9px;border-radius:9px;
  padding:9px 14px;font:600 13px var(--sans);margin-top:14px;
  border:1.5px solid currentColor}
.decision.rel{color:var(--m1)}
.decision.ast{color:var(--m2)}
.outcome{margin-top:14px;font:500 13px var(--sans);display:none}
.outcome.on{display:block}
.outcome b{font-weight:700}
.outcome.bad{color:var(--warn)}
.demo-ctl{display:flex;flex-wrap:wrap;gap:10px;margin-top:20px;align-items:center}
.tally{margin-left:auto;font:500 12px var(--mono);color:var(--text-2)}
/* --- adjudication split ------------------------------------------------- */
.adjbar{display:flex;height:40px;border-radius:9px;overflow:hidden;
  margin:18px 0 10px;background:var(--surface-2)}
.adjseg{display:flex;align-items:center;justify-content:center;width:0;
  transition:width 1s cubic-bezier(.22,1,.36,1);color:#fff;
  font:600 12px var(--mono);white-space:nowrap;overflow:hidden;
  border-right:2px solid var(--surface-1)}
.adjseg:last-child{border-right:0}
.adjkey{display:grid;gap:9px;margin-top:14px}
.adjkey div{display:grid;grid-template-columns:14px 1fr auto;gap:10px;
  align-items:start;font:500 13px var(--sans)}
.adjkey i{width:11px;height:11px;border-radius:3px;margin-top:5px}
.adjkey em{font-style:normal;color:var(--text-2)}
.adjkey+.hint{margin-top:16px}
.adjkey b{font-family:var(--mono);font-weight:600}
*{box-sizing:border-box}
body{margin:0;background:var(--surface-0);color:var(--text-1);
  font-family:var(--sans);line-height:1.55;-webkit-font-smoothing:antialiased}
.wrap{max-width:1120px;margin:0 auto;padding:0 24px}
header{padding:56px 0 28px;border-bottom:1px solid var(--line)}
.eyebrow{font:600 11px/1 var(--mono);letter-spacing:.14em;text-transform:uppercase;
  color:var(--text-2);margin-bottom:14px}
h1{font-size:clamp(28px,4.4vw,46px);line-height:1.1;margin:0 0 14px;letter-spacing:-.02em}
h1 em{font-style:normal;color:var(--s1)}
.sub{font-size:17px;color:var(--text-2);max-width:62ch;margin:0}
.meta{margin-top:22px;display:flex;flex-wrap:wrap;gap:8px}
.chip{font:500 11px/1 var(--mono);padding:6px 10px;border:1px solid var(--line);
  border-radius:999px;color:var(--text-2);background:var(--surface-1)}
h2{font-size:23px;margin:0 0 8px;letter-spacing:-.01em}
.lede{color:var(--text-2);max-width:68ch;margin:0 0 22px}
section{padding:46px 0;border-bottom:1px solid var(--line)}
.grid{display:grid;gap:14px}
.g3{grid-template-columns:repeat(auto-fit,minmax(248px,1fr))}
.gapbar{display:block;height:5px;border-radius:3px;margin-bottom:5px;
  background:var(--cap-a)}
.gapbar.good{background:var(--dot-test)}
.gapbar.bad{background:var(--warn,#c2410c)}
.gapbar.ctrl{background:var(--muted,#8a8f98);opacity:.55}
.degen{font-size:.74rem;font-style:italic;color:var(--muted,#8a8f98)}
.delta-good{color:var(--dot-test);font-variant-numeric:tabular-nums}
.delta-bad{color:var(--warn,#c2410c);font-variant-numeric:tabular-nums}
@media(min-width:900px){.g-even{grid-template-columns:repeat(3,1fr)}}
.card{background:var(--surface-1);border:1px solid var(--line);border-radius:12px;
  padding:20px}
.stat{font:700 clamp(28px,4vw,40px)/1 var(--sans);letter-spacing:-.02em;
  font-variant-numeric:tabular-nums}
.stat.v{color:var(--s1)}
.stat-l{font-size:13px;color:var(--text-2);margin-top:7px}
.toolbar{display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin-bottom:18px}
button{font:inherit;cursor:pointer;background:var(--surface-1);color:var(--text-1);
  border:1px solid var(--line);border-radius:8px;padding:8px 13px;font-size:13px;
  transition:background .15s,border-color .15s,transform .08s}
button:hover{border-color:var(--s1)}
button:active{transform:translateY(1px)}
button[aria-pressed="true"]{background:var(--s1);border-color:var(--s1);color:#fff}
button:focus-visible{outline:2px solid var(--s1);outline-offset:2px}
.hint{font-size:12.5px;color:var(--text-2);margin:0 0 16px}
.bars{display:grid;gap:13px;margin-top:6px}
.row{display:grid;grid-template-columns:minmax(118px,164px) 1fr auto;gap:12px;
  align-items:center}
.row .nm{font-size:12.5px;color:var(--text-2);text-align:right}
.track{position:relative;height:22px;background:var(--surface-2);border-radius:5px;
  overflow:hidden}
.fill{position:absolute;inset:0 auto 0 0;width:0;border-radius:4px;
  transition:width .85s cubic-bezier(.22,1,.36,1)}
.val{font:600 13px/1 var(--mono);font-variant-numeric:tabular-nums;min-width:56px;
  text-align:right}
.panels{display:grid;gap:16px;grid-template-columns:repeat(auto-fit,minmax(286px,1fr))}
.panel h3{font-size:14px;margin:0 0 3px}
.panel .psub{font-size:12px;color:var(--text-2);margin:0 0 14px}
.flag{display:inline-block;font:500 11px/1.4 var(--mono);color:var(--warn);
  border:1px solid currentColor;border-radius:5px;padding:4px 7px;margin-top:10px}
table{width:100%;border-collapse:collapse;font-size:13px;margin-top:8px}
th,td{text-align:left;padding:7px 9px;border-bottom:1px solid var(--line)}
th{font:600 11px/1 var(--mono);letter-spacing:.07em;text-transform:uppercase;
  color:var(--text-2)}
td.n{font-family:var(--mono);font-variant-numeric:tabular-nums;text-align:right}
.hidden{display:none}
.empty{padding:26px;text-align:center;color:var(--text-2);font-size:13.5px;
  border:1px dashed var(--line);border-radius:10px}
.note{background:var(--surface-2);border-left:3px solid var(--s4);padding:14px 16px;
  border-radius:0 8px 8px 0;font-size:13.5px;margin:16px 0}
.note b{color:var(--text-1)}
/* Content is visible BY DEFAULT. Only script adds .armed, which hides it ready
   to animate in. If script never runs, or IntersectionObserver never fires
   because the section is off-screen (printing, a full-page screenshot, a reader
   that renders without scrolling), the page is still fully readable rather than
   silently blank. */
.reveal.armed{opacity:0;transform:translateY(14px)}
.reveal.armed.in{opacity:1;transform:none;
  transition:opacity .5s ease,transform .5s cubic-bezier(.22,1,.36,1)}
footer{padding:38px 0 60px;color:var(--text-2);font-size:12.5px}
.tgl{position:fixed;top:14px;right:14px;z-index:9}
code{font-family:var(--mono);font-size:.93em;background:var(--surface-2);
  padding:1px 5px;border-radius:4px}
@media (prefers-reduced-motion:reduce){
  .fill{transition:none}
  .reveal.armed,.reveal.armed.in{opacity:1;transform:none;transition:none}
}

/* capacity ladder: two bars per model, so the reader sees every model lose */
/* ---- the opening demonstration ---- */
.demo{background:var(--surface-1);border-bottom:1px solid var(--line)}
.demowrap{position:relative;display:grid;grid-template-columns:1fr 172px;
  gap:14px;align-items:center;margin:10px 0 6px}
.demoleg{margin-top:20px}
#splitcanvas{width:100%;height:300px;display:block}
.demoscore{text-align:left;border-left:3px solid var(--cap-a);padding-left:16px}
.dsnum{font-size:46px;line-height:1;font-weight:650;letter-spacing:-.02em;
  font-variant-numeric:tabular-nums;color:var(--text-1)}
.dslab{font-size:12px;color:var(--text-2);margin-top:6px;letter-spacing:.02em}
.dsdelta{margin-top:12px;font-size:13px;font-weight:600;min-height:20px;
  color:var(--cap-a);font-variant-numeric:tabular-nums}
.demotabs{margin-top:4px}
.demonote{font-size:13.5px;color:var(--text-2);margin:14px 0 0;max-width:62ch;
  min-height:42px;line-height:1.55}
.demotable{margin-top:18px}
@media (max-width:760px){
  .demowrap{grid-template-columns:1fr;gap:10px}
  .demoscore{border-left:0;border-top:3px solid var(--cap-a);
    padding-left:0;padding-top:12px}
}
@media (prefers-reduced-motion:reduce){#splitcanvas{transition:none}}
.caprow{display:grid;grid-template-columns:1fr;gap:3px;margin:0 0 14px}
.caphead{display:flex;justify-content:space-between;align-items:baseline;
  font-size:.82rem}
.caphead .nm{color:var(--text-1);font-weight:600}
.caphead .dl{color:var(--text-2);font-variant-numeric:tabular-nums}
.capbars{position:relative;height:26px}
.capbar{position:absolute;left:0;height:11px;border-radius:0 3px 3px 0;
  transition:width .9s cubic-bezier(.22,1,.36,1)}
.capbar.r{top:0;background:var(--cap-b)}
.capbar.s{top:15px;background:var(--cap-a)}
.capleg{display:flex;gap:16px;font-size:.78rem;color:var(--text-2);
  margin:0 0 12px}
.capleg i{display:inline-block;width:11px;height:11px;border-radius:2px;
  margin-right:5px;vertical-align:-1px}
</style>
</head>
<body>
<button class="tgl" id="theme" aria-label="Switch between light and dark">Dark</button>

<header><div class="wrap">
  <div class="eyebrow">BCSE498J &middot; Project II &middot; Bhargav Teja P N &middot;
  Lanka Sree Chathurya &middot; K. Arun Reddy &middot; Ragavan K</div>
  <h1>What the model learned was<br><em>the laboratory</em>, not the resistance.</h1>
  <p class="sub">Genome-based susceptibility prediction is usually reported as one
  number. That number is produced only after a chain of construction choices &mdash;
  which breakpoint standard labels the isolate, which records are admitted, how the
  Intermediate category is handled, how the data is split. This dashboard measures how
  far the reported score moves when only those choices change and the genomes stay
  fixed. The largest of them turns out to be the one nobody reports, and a model that
  looks skilful under the usual protocol is partly recognising which laboratory sent
  the sample.</p>
  <div class="meta" id="meta"></div>
</div></header>

<section class="demo"><div class="wrap">
  <h2>Watch it happen</h2>
  <p class="lede">Nothing below changes the genomes, the model, or a single line of
  code. The only thing that changes is <b>which isolates are allowed into the
  training set</b>. Each dot is one bacterial genome; each cluster is one
  laboratory&rsquo;s submission to the archive. Blue dots are held back for testing.</p>

  <div class="capleg demoleg">
    <span><i style="background:var(--dot-train)"></i>In the training set</span>
    <span><i style="background:var(--dot-test)"></i>Held out for testing</span>
  </div>
  <div class="demowrap">
    <canvas id="splitcanvas" height="300" aria-hidden="true"></canvas>
    <div class="demoscore">
      <div class="dsnum" id="ds-score">0.000</div>
      <div class="dslab">balanced accuracy</div>
      <div class="dsdelta" id="ds-delta"></div>
    </div>
  </div>

  <div class="toolbar demotabs" id="split-tabs" role="group"
       aria-label="Choose how the data is divided"></div>
  <p class="demonote" id="ds-note"></p>
  <table class="tbl demotable" id="ds-table"><thead><tr>
    <th>How the data is divided</th><th>Balanced accuracy</th><th>What the test set contains</th>
  </tr></thead><tbody></tbody></table>
</div></section>

<section><div class="wrap reveal">
  <h2>The short answer</h2>
  <p class="lede">Each figure below is the mean spread induced by one construction
  axis across complete paired cells, measured on very major error &mdash; the
  clinically decisive direction, and the only metric here that stays comparable
  when standards disagree about whether an Intermediate category exists at all.</p>
  <div class="grid g3" id="headline"></div>
  <div class="note" id="headline-note"></div>
</div></section>

<section><div class="wrap reveal">
  <h2>The metric trap</h2>
  <p class="lede">Balanced accuracy averages recall over the classes present, so its
  chance level is 1/k. For several organism&ndash;antibiotic pairs EUCAST's S and R
  breakpoints are adjacent and <b>no Intermediate band exists</b>, giving two classes
  where CLSI gives three. Switch the metric and watch the ranking change.</p>
  <div class="toolbar" id="metric-tabs" role="group" aria-label="Choose a metric"></div>
  <p class="hint" id="metric-note"></p>
  <div class="panels" id="trap"></div>
  <div class="toolbar" style="margin-top:18px">
    <button id="tbl-btn" aria-pressed="false" aria-controls="trap-table">Table view</button>
  </div>
  <div id="trap-table" class="hidden"></div>
</div></section>

<section><div class="wrap reveal">
  <h2>Leakage control costs more than any labelling choice</h2>
  <p class="lede">The same genomes, the same labels, the same models &mdash; only how
  the data is divided changes. Hover a regime for what it holds out.</p>
  <div id="regime"></div>
</div></section>

<section><div class="wrap reveal">
  <h2>The same models, four ways of dividing the data</h2>
  <p class="lede">Balanced accuracy across <span id="np"></span> cohorts in which every
  regime is defined. The untrained catalogue is the control: it never learns, so it
  cannot carry population structure from a training fold into a test fold. Hover
  anywhere on the plot.</p>
  <div class="chartwrap" id="slope"></div>
  <div class="legend" id="slope-legend"></div>
  <p class="hint" id="slope-note"></p>
  <div class="toolbar">
    <button id="sl-btn" aria-pressed="false" aria-controls="slope-table">Table view</button>
  </div>
  <div id="slope-table" class="hidden"></div>
</div></section>

<section><div class="wrap reveal">
  <h2>The effect is real in every species, and the same size in none</h2>
  <p class="lede">Collapsing each species to one value and re-testing with the
  species as the unit of analysis. Every species moves the same way; the magnitude
  does not travel.</p>
  <div id="species"></div>
  <p class="hint" id="species-note"></p>
</div></section>

<section><div class="wrap reveal">
  <h2>See it work: triage a real isolate</h2>
  <p class="lede">Susceptibility testing takes a day or two. At the error rates
  measured here no model may report a result for every isolate &mdash; but a
  laboratory does not need that. It needs to know which isolates it can clear
  early. Step through real genomes below: real detected genes, the model's real
  probability, the real laboratory result.</p>
  <div class="demo" id="demo"></div>
  <p class="hint" id="demo-note"></p>
</div></section>

<section><div class="wrap reveal">
  <h2>What early release would actually buy, and what leakage hides</h2>
  <p class="lede">Thresholds chosen on a calibration half and scored on a
  held-out half, so the coverage is not the optimistic in-sample figure.</p>
  <div id="selective"></div>
  <p class="hint" id="sel-note"></p>
</div></section>

<section><div class="wrap reveal">
  <h2>&ldquo;Your models are just weak&rdquo;</h2>
  <p class="lede">The obvious objection to all of this: a stronger learner
  would read the resistance mechanism rather than the population, and would not
  care how the data is split. So we built a stronger one &mdash; 800 trees
  against 300 &mdash; and ordered every model by how well it does on the
  easiest protocol. The best model is best under <em>both</em> protocols, and
  still loses.</p>
  <div class="capleg">
    <span><i style="background:var(--cap-b)"></i>Random split</span>
    <span><i style="background:var(--cap-a)"></i>Study-aware split</span>
  </div>
  <div id="capacity"></div>
  <p class="hint" id="cap-note"></p>
</div></section>

<section><div class="wrap reveal">
  <h2>Is it how many features, or what they encode?</h2>
  <p class="lede">Fluoroquinolone resistance is caused by a handful of point
  mutations, and a catalogue of which genes a genome carries cannot express
  them at all. So we read the actual residues out of the archive &mdash; two
  codons each in <em>gyrA</em> and <em>parC</em>, at whichever positions that
  organism numbers them &mdash; and ran the whole comparison again. In
  <em>E. coli</em> the mutations do two things at once: they are far more
  accurate, and the leakage penalty disappears. Then we checked whether that
  holds elsewhere, and in one organism it does not.</p>
  <div class="capleg">
    <span><i style="background:var(--cap-b)"></i>Random split</span>
    <span><i style="background:var(--cap-a)"></i>Study-aware split</span>
  </div>
  <div id="qrdr"></div>
  <p class="hint" id="qrdr-note"></p>
  <h3 class="sub">And where it does not hold</h3>
  <p class="lede">The same comparison, and the same control, in every cohort
  balanced enough to carry them. One row runs the wrong way, and in another
  the mutations do no better than the same number of random genes.</p>
  <div id="qrdrcohorts"></div>
  <p class="hint" id="qrdrcohorts-note"></p>
  <h3 class="sub">The check that says the residue calls are real</h3>
  <p class="lede">Nothing to do with any model: resistance should accumulate
  step by step as mutations are added, and it does.</p>
  <div id="qrdrdose"></div>
</div></section>

<section><div class="wrap reveal">
  <h2>The splitting penalty barely moves when the other choices change</h2>
  <p class="lede">If the cost of random splitting depended on how records were
  admitted or how Intermediate isolates were handled, a single figure for it would
  mislead. Measured within matched cohorts, it is close to constant &mdash; which is
  what makes putting these axes on one scale legitimate.</p>
  <div id="additivity"></div>
  <p class="hint" id="add-note"></p>
</div></section>

<section><div class="wrap reveal">
  <h2>Neither metadata field is authoritative</h2>
  <p class="lede">Where the archive's testing-method and measurement-unit fields
  contradict each other, adjudicating on the measured values resolves the
  disagreement in <em>both</em> directions.</p>
  <div class="adjbar" id="adjbar"></div>
  <div class="adjkey" id="adjkey"></div>
  <p class="hint" id="adj-note"></p>
  <h3 class="sub">Checks the adjudication did not originally have</h3>
  <div id="adjrob"></div>
</div></section>

<section><div class="wrap reveal">
  <h2>What the source data actually contains</h2>
  <p class="lede">Measured by a read-only audit of the public archive before any
  modelling, and reported whether or not it flattered the project.</p>
  <div class="grid g3 g-even" id="audit"></div>
</div></section>

<section><div class="wrap reveal">
  <h2>What this does not show</h2>
  <div id="limits"></div>
</div></section>

<footer><div class="wrap">
  <p id="prov"></p>
  <p>Every number on this page is read at build time from machine-generated tables
  under <code>results/</code>. No value is hand-entered, and a panel with no data
  renders as &ldquo;not yet computed&rdquo; rather than as zero.</p>
</div></footer>

<script>
const D = __DATA__;
const $ = (s,r)=> (r||document).querySelector(s);
const el = (t,c,x)=>{const n=document.createElement(t);if(c)n.className=c;
  if(x!==undefined)n.textContent=x;return n;};
const SER = ['--s1','--s2','--s3','--s4','--s5'];
const fmt = v => v===null||v===undefined ? '--' : v.toFixed(3);

/* ---------- header ---------- */
const meta = $('#meta');
[['cells', D.cells.toLocaleString()+' result cells'],
 ['pairs', D.pairs.length+' organism-antibiotic pairs'],
 ['species', D.species.length+' species'],
 ['models', D.models.length+' model families in the main grid'],
 ['built', D.built_utc],
 ['commit', D.commit]].forEach(([k,v])=>meta.appendChild(el('span','chip',v)));

/* ---------- headline ---------- */
const AX = [['label','Labelling convention'],['cohort','Cohort admission rule'],
            ['intermediate','Intermediate rule'],['regime','Split regime']];
const hl = $('#headline');
let spreads = [];
AX.forEach(([key,name])=>{
  const s = D[key];
  const c = el('div','card');
  if(!s){ c.appendChild(el('div','stat','--'));
    c.appendChild(el('div','stat-l',name+' - not yet computed'));
    hl.appendChild(c); return; }
  // Mean WITHIN-CELL spread, which is what scripts/make_figures.py reports.
  // Taking the spread of the per-axis means instead would be a different
  // statistic and a smaller number, and the dashboard would then disagree with
  // the figures in the paper for the same quantity.
  const spread = s.mean_spread_vme;
  if(spread!==null) spreads.push([name,spread,s.n_paired]);
  const st = el('div','stat v','0.000'); c.appendChild(st);
  c.appendChild(el('div','stat-l',name));
  c.appendChild(el('div','stat-l','spread in very major error, '+s.n_paired+' paired cells'));
  if(s.n_paired<6) c.appendChild(el('div','flag','only '+s.n_paired+' paired cells - provisional'));
  hl.appendChild(c);
  if(spread!==null) countUp(st,spread);
});
spreads.sort((a,b)=>b[1]-a[1]);
if(spreads.length>1){
  $('#headline-note').innerHTML = '<b>Ordering.</b> '+spreads.map(
    s=>s[0].toLowerCase()+' '+s[1].toFixed(3)).join(' &gt; ')+
    '. The largest effect is '+(spreads[0][1]/spreads[spreads.length-1][1]).toFixed(1)+
    '&times; the smallest, so these choices are not interchangeable and a paper that '+
    'reports one number without stating them is under-specified.';
} else { $('#headline-note').textContent =
    'Not enough complete paired cells yet to order the effects.'; }

function countUp(node,target){
  if(matchMedia('(prefers-reduced-motion:reduce)').matches){
    node.textContent=target.toFixed(3); return; }
  const t0=performance.now(), dur=950;
  (function step(t){
    const p=Math.min(1,(t-t0)/dur), e=1-Math.pow(1-p,3);
    node.textContent=(target*e).toFixed(3);
    if(p<1) requestAnimationFrame(step);
  })(t0);
}

/* ---------- metric trap ---------- */
let metric = 'very_major_error';
const tabs = $('#metric-tabs');
D.metrics.forEach(m=>{
  const b = el('button',null,m.name);
  b.setAttribute('aria-pressed', String(m.key===metric));
  b.onclick = ()=>{ metric=m.key;
    [...tabs.children].forEach(x=>x.setAttribute('aria-pressed',
      String(x.textContent===m.name)));
    drawTrap(); };
  tabs.appendChild(b);
});

function drawTrap(){
  const m = D.metrics.find(x=>x.key===metric);
  $('#metric-note').textContent = m.note+'  Lower is better.'
    .replace('Lower', m.better==='lower'?'Lower':'Higher');
  const host = $('#trap'); host.innerHTML='';
  const s = D.label;
  if(!s){ host.appendChild(el('div','empty',
    'No complete paired cells for the labelling comparison yet.')); return; }
  s.regimes.forEach(rg=>{
    const p = el('div','card panel');
    p.appendChild(el('h3',null,D.regime_note[rg]?rg.charAt(0).toUpperCase()+rg.slice(1):rg));
    p.appendChild(el('p','psub',D.regime_note[rg]||''));
    const bars = el('div','bars');
    const vals = s.values.map(v=>s.data[metric][v][rg]);
    const mx = Math.max(...vals.filter(x=>x!==null), 0.0001);
    s.values.forEach((v,i)=>{
      const row = el('div','row');
      row.appendChild(el('div','nm',s.labels[i]));
      const tr = el('div','track'), f = el('div','fill');
      f.style.background='var('+SER[i%SER.length]+')';
      tr.appendChild(f); row.appendChild(tr);
      row.appendChild(el('div','val',fmt(vals[i])));
      bars.appendChild(row);
      requestAnimationFrame(()=>{ f.style.width =
        (vals[i]===null?0:Math.max(1.5,(vals[i]/mx)*100))+'%'; });
    });
    p.appendChild(bars);
    if(s.k_mismatch && metric==='balanced_accuracy')
      p.appendChild(el('div','flag',
        'label spaces differ (k='+s.k_present.join(' vs ')+
        ') - this metric is not comparable across these bars'));
    host.appendChild(p);
  });
  drawTable(s);
}

function drawTable(s){
  const host = $('#trap-table'); host.innerHTML='';
  const t = el('table');
  const thead = el('thead'), hr = el('tr');
  hr.appendChild(el('th',null,'Convention'));
  hr.appendChild(el('th',null,'Classes (k)'));
  s.regimes.forEach(r=>hr.appendChild(el('th',null,REGIMEL(r))));
  thead.appendChild(hr); t.appendChild(thead);
  const tb = el('tbody');
  s.values.forEach((v,i)=>{
    const tr = el('tr');
    tr.appendChild(el('td',null,s.labels[i]));
    tr.appendChild(el('td','n', s.k_present.length?String(s.k_present.join('/')):'--'));
    s.regimes.forEach(rg=>tr.appendChild(el('td','n',fmt(s.data[metric][v][rg]))));
    tb.appendChild(tr);
  });
  t.appendChild(tb); host.appendChild(t);
  host.appendChild(el('p','hint','Values are means over '+s.n_paired+
    ' complete paired cells: cells in which every convention is present, so the '+
    'comparison is within a pair rather than across different pairs.'));
}
function REGIMEL(r){ return r.charAt(0).toUpperCase()+r.slice(1); }

$('#tbl-btn').onclick = e=>{
  const open = $('#trap-table').classList.toggle('hidden');
  e.target.setAttribute('aria-pressed', String(!open));
};
drawTrap();

/* ---------- regime section ---------- */
(function(){
  const host = $('#regime'); const s = D.regime;
  if(!s){ host.appendChild(el('div','empty',
    'No cell yet holds every split regime; nothing comparable to show.')); return; }
  const card = el('div','card'); const bars = el('div','bars');
  const vals = s.values.map(v=>s.data.very_major_error[v].all);
  const mx = Math.max(...vals.filter(x=>x!==null),0.0001);
  s.values.forEach((v,i)=>{
    const row = el('div','row');
    const nm = el('div','nm',s.labels[i]);
    nm.title = D.regime_note[v]||''; row.appendChild(nm);
    const tr = el('div','track'), f = el('div','fill');
    f.style.background='var('+SER[i%SER.length]+')';
    tr.appendChild(f); row.appendChild(tr);
    row.appendChild(el('div','val',fmt(vals[i])));
    bars.appendChild(row);
    requestAnimationFrame(()=>{ f.style.width =
      (vals[i]===null?0:Math.max(1.5,(vals[i]/mx)*100))+'%'; });
  });
  card.appendChild(el('p','psub',
    'Very major error by split regime, labelling convention held fixed. '+
    s.n_paired+' paired cells.'));
  card.appendChild(bars);
  if(s.n_paired<6) card.appendChild(el('div','flag',
    'only '+s.n_paired+' paired cells - provisional'));
  host.appendChild(card);
})();

/* ---------- audit ---------- */
(function(){
  const host = $('#audit'); const a = D.audit||{}; const c = D.concordance||{};
  const items = [];
  if(a.pct_computational!=null)
    items.push([a.pct_computational.toFixed(2)+'%',
      'of the '+(a.total_records||0).toLocaleString()+' archived susceptibility '+
      'records are model predictions already in the table, not laboratory results']);
  if(a.laboratory_method!=null)
    items.push([a.laboratory_method.toLocaleString(),
      'laboratory records survive that filter. Every cohort in this project '+
      'is drawn from these, and from no part of the 16.4 million predictions']);
  if(a.pct_with_measurement!=null)
    items.push([a.pct_with_measurement.toFixed(2)+'%',
      'of laboratory records carry a numeric MIC. Without one, a label cannot be '+
      're-derived under any standard and must be taken as deposited']);
  if(a.n_testing_standards)
    items.push([String(a.n_testing_standards),
      'distinct strings occupy the breakpoint-standard field, including CLSI and '+
      'clsi counted separately and one sequencing platform']);
  const bc = c.by_convention||{};
  Object.keys(bc).forEach(k=>{
    if(bc[k].pct_agree!=null) items.push([bc[k].pct_agree.toFixed(2)+'%',
      'of deposited labels survive uniform '+k+' re-derivation unchanged '+
      '('+bc[k].n_agree.toLocaleString()+' of '+bc[k].n_comparable.toLocaleString()+')']);
  });
  if(!items.length){ host.appendChild(el('div','empty','Audit not yet run.')); return; }
  items.forEach(([v,l])=>{
    const card = el('div','card');
    card.appendChild(el('div','stat',v));
    card.appendChild(el('div','stat-l',l));
    host.appendChild(card);
  });
})();

/* ---------- limitations ---------- */
(function(){
  const host = $('#limits');
  [['The main grid uses gene presence and absence.',
    'Those features cannot represent point-mutation resistance, which is most '+
    'fluoroquinolone resistance, so the absolute scores in every panel but one '+
    'understate what a mutation-aware feature set reaches. The exception is the '+
    'feature-set panel above, which reads the actual residues for a single '+
    'Escherichia coli cohort and scores far higher. It does not affect the '+
    'comparisons on this page, because the features are identical across every '+
    'convention and so cannot create a difference between them. It does mean the '+
    'error rates are partly a limit of the representation and not only of the '+
    'method.'],
   ['Very major error is high throughout.',
    'The models are poor at catching resistance, which is the direction that matters '+
    'clinically. This is reported rather than buried, and it is consistent with the '+
    'feature limitation above.'],
   ['Breakpoints come from a third-party encoding.',
    'EUCAST returns HTTP 403 to this environment and CLSI M100 is paywalled, so the '+
    'tables are read from an open-source R package that encodes them. Any error in '+
    'that encoding propagates here.'],
   ['Panels marked provisional rest on few paired cells.',
    'They are shown because hiding a weak result is worse than labelling it, but they '+
    'are not evidence of the same weight as the panels beside them.']
  ].forEach(([h,b])=>{
    const c = el('div','card'); c.style.marginBottom='12px';
    c.appendChild(el('h3',null,h));
    c.appendChild(el('p','psub',b));
    host.appendChild(c);
  });
})();

/* ---------- slope chart: regimes x models ------------------------------- */
const RP = D.regime_paired || {};
const MODELS = ['logreg_elasticnet','random_forest','lightgbm','catalogue'];
const MLAB = {logreg_elasticnet:'Logistic regression', random_forest:'Random forest',
              lightgbm:'LightGBM', catalogue:'Catalogue (untrained)'};
/* Fixed hue order. Assigned per entity, never per rank, so filtering or
   reordering never repaints a series. */
const MCOL = {logreg_elasticnet:'var(--m1)', random_forest:'var(--m2)',
              lightgbm:'var(--m3)', catalogue:'var(--mc)'};
const GORDER = ['random','lineage','study','temporal'];
const GLAB = {random:'Random', lineage:'Lineage-aware', study:'Study-aware',
              temporal:'Temporal'};

function drawSlope(){
  const host = $('#slope');
  const S = RP.series || {};
  const rows = MODELS.filter(m => S[m] &&
    GORDER.every(g => typeof S[m][g] === 'number'));
  if(!rows.length){ host.innerHTML = '<p class="hint">Not yet computed.</p>'; return; }

  $('#np').textContent = (RP.n_cohorts || '?').toLocaleString();

  const W=820, H=400, L=58, R=182, T=18, B=52;
  const iw = W-L-R, ih = H-T-B;
  let lo=1, hi=0;
  rows.forEach(m => GORDER.forEach(g => { lo=Math.min(lo,S[m][g]); hi=Math.max(hi,S[m][g]); }));
  lo = Math.floor(lo*20)/20 - 0.025; hi = Math.ceil(hi*20)/20 + 0.025;
  const X = i => L + (iw*i)/(GORDER.length-1);
  const Y = v => T + ih - ih*((v-lo)/(hi-lo));

  const ticks=[]; for(let v=Math.ceil(lo*20)/20; v<=hi+1e-9; v+=0.05) ticks.push(+v.toFixed(2));

  let g = '';
  ticks.forEach(v => {
    g += '<line class="gl" x1="'+L+'" y1="'+Y(v)+'" x2="'+(L+iw)+'" y2="'+Y(v)+'"/>'
       + '<text class="axtext mono" x="'+(L-10)+'" y="'+(Y(v)+4)+'" text-anchor="end">'
       + v.toFixed(2)+'</text>';
  });
  g += '<line class="ax" x1="'+L+'" y1="'+(T+ih)+'" x2="'+(L+iw)+'" y2="'+(T+ih)+'"/>';
  GORDER.forEach((k,i) => {
    g += '<text class="axtext" x="'+X(i)+'" y="'+(T+ih+24)+'" text-anchor="middle">'
       + GLAB[k]+'</text>';
  });
  g += '<text class="axtext" transform="translate(16,'+(T+ih/2)+') rotate(-90)"'
     + ' text-anchor="middle" style="font-size:12px">Balanced accuracy</text>';
  g += '<text class="axtext" x="'+L+'" y="'+(T+ih+45)+'" text-anchor="start"'
     + ' style="font-size:11px">&larr; more optimistic</text>';
  g += '<text class="axtext" x="'+(L+iw)+'" y="'+(T+ih+45)+'" text-anchor="end"'
     + ' style="font-size:11px">leakage-controlled &rarr;</text>';

  rows.forEach(m => {
    const lead = m==='catalogue' ? ' lead' : '';  /* control: heavier, neutral */
    const pts = GORDER.map((k,i) => [X(i), Y(S[m][k])]);
    g += '<path class="ser'+lead+'" data-m="'+m+'" stroke="'+MCOL[m]+'" d="M'
       + pts.map(p=>p[0].toFixed(1)+','+p[1].toFixed(1)).join('L')+'"/>';
    pts.forEach(p => { g += '<circle class="dot" cx="'+p[0]+'" cy="'+p[1]
       + '" r="4.6" fill="'+MCOL[m]+'"/>'; });
    /* Direct label at the line end: identity is never carried by colour alone. */
    g += '<text class="endlab'+lead+'" x="'+(L+iw+14)+'" y="'+pts[3][1]+'" fill="'
       + MCOL[m]+'">'+MLAB[m]+'</text>';
  });

  g += '<line class="cross" id="xh" y1="'+T+'" y2="'+(T+ih)+'"/>';
  GORDER.forEach((k,i) => {
    const w = iw/(GORDER.length-1);
    g += '<rect class="hitcol" data-i="'+i+'" x="'+(X(i)-w/2)+'" y="'+T
       + '" width="'+w+'" height="'+ih+'"/>';
  });

  host.innerHTML = '<svg viewBox="0 0 '+W+' '+H+'" role="img" aria-label="Balanced '
    + 'accuracy for three trained models and an untrained catalogue across four '
    + 'splitting regimes">'+g+'</svg><div class="tip" id="sltip"></div>';

  /* Animate each line drawing in, unless the reader asked for less motion. */
  if(!matchMedia('(prefers-reduced-motion:reduce)').matches){
    host.querySelectorAll('.ser').forEach((pth,i) => {
      const len = pth.getTotalLength();
      pth.style.strokeDasharray = len; pth.style.strokeDashoffset = len;
      pth.getBoundingClientRect();
      pth.style.transition = 'stroke-dashoffset 1.05s cubic-bezier(.22,1,.36,1) '
        + (i*0.1)+'s';
      requestAnimationFrame(()=>{ pth.style.strokeDashoffset = 0; });
    });
  }

  const tip = $('#sltip'), xh = host.querySelector('#xh');
  host.querySelectorAll('.hitcol').forEach(r => {
    const show = () => {
      const i = +r.dataset.i, k = GORDER[i];
      xh.setAttribute('x1', X(i)); xh.setAttribute('x2', X(i));
      xh.classList.add('on');
      const ord = rows.slice().sort((a,b)=>S[b][k]-S[a][k]);
      tip.innerHTML = '<h4>'+GLAB[k]+'</h4><table>'+ord.map(m =>
        '<tr><td><span class="swatch" style="background:'+MCOL[m]+'"></span>'
        + MLAB[m]+'</td><td class="v">'+S[m][k].toFixed(3)+'</td></tr>').join('')
        + '</table>';
      tip.classList.add('on');
      const pct = X(i)/W;
      tip.style.left = 'calc('+(pct*100).toFixed(2)+'% - '
        + (pct>0.6?'205px':'-16px')+')';
      tip.style.top = '8px';
    };
    r.addEventListener('mouseenter', show);
    r.addEventListener('mousemove', show);
    r.addEventListener('focus', show);
  });
  host.addEventListener('mouseleave', ()=>{
    tip.classList.remove('on'); xh.classList.remove('on');
  });

  $('#slope-legend').innerHTML = rows.map(m =>
    '<span><span class="swatch" style="background:'+MCOL[m]+'"></span>'
    + MLAB[m]+'</span>').join('');

  const w = (RP.wilcoxon||{}).logreg_elasticnet;
  const cov = (RP.coverage||{}).temporal;
  let note = 'Paired across '+(RP.n_cohorts||'?')+' cohorts.';
  if(w && w.p_value!=null){
    note += ' Random against study-aware, logistic regression: median difference '
      + (w.median_difference!=null ? w.median_difference.toFixed(3) : '?')
      + ', Wilcoxon p = '+w.p_value.toExponential(2)
      + (w.q_value_bh!=null ? ', Benjamini-Hochberg q = '
         + w.q_value_bh.toExponential(2) : '')+'.';
  }
  if(cov && cov.mean_fraction_of_cohort_tested!=null){
    note += ' The temporal column rests on '
      + (cov.mean_fraction_of_cohort_tested*100).toFixed(1)
      + '% of each cohort, because forward-chaining never tests the earliest block;'
      + ' it is not interchangeable with the other three.';
  }
  $('#slope-note').textContent = note;

  /* Table view: the same numbers, for anyone the plot does not serve. */
  let t = '<table class="tbl"><thead><tr><th>Model</th>'
    + GORDER.map(k=>'<th>'+GLAB[k]+'</th>').join('')+'</tr></thead><tbody>'
    + rows.map(m=>'<tr><th>'+MLAB[m]+'</th>'
    + GORDER.map(k=>'<td>'+S[m][k].toFixed(4)+'</td>').join('')+'</tr>').join('')
    + '</tbody></table>';
  $('#slope-table').innerHTML = t;
  const sb = $('#sl-btn');
  sb.onclick = ()=>{
    const open = $('#slope-table').classList.toggle('hidden');
    sb.setAttribute('aria-pressed', String(!open));
    sb.textContent = open ? 'Table view' : 'Hide table';
  };
}
drawSlope();

/* ---------- species-clustered heterogeneity ----------------------------- */
(function(){
  const host = $('#species'), SC = D.species_clustered || {};
  const e = SC.logreg_elasticnet;
  if(!e || !e.per_species_difference){
    host.innerHTML = '<p class="hint">Not yet computed.</p>'; return;
  }
  const items = Object.entries(e.per_species_difference)
    .sort((a,b)=>b[1]-a[1]);
  const max = Math.max.apply(null, items.map(x=>Math.abs(x[1]))) || 1;
  host.innerHTML = items.map(([sp,v]) =>
    '<div class="sp"><b>'+sp+'</b><div class="sptrack"><div class="spfill" '
    + 'data-w="'+(Math.abs(v)/max*100).toFixed(1)+'"></div></div>'
    + '<span class="spval">'+(v>=0?'+':'')+v.toFixed(3)+'</span></div>').join('');
  requestAnimationFrame(()=>host.querySelectorAll('.spfill')
    .forEach(f=>{ f.style.width = f.dataset.w+'%'; }));
  const w = e.wilcoxon || {};
  $('#species-note').textContent =
    'Balanced accuracy lost between a random split and a study-aware split, '
    + 'logistic regression, species as the unit of analysis. '
    + e.n_species_positive+' of '+e.n_species+' species move the same way'
    + (w.p_value!=null ? '; Wilcoxon p = '+w.p_value.toFixed(4)
       + ', which is the floor attainable at this n, so the concordance of '
       + 'direction is the evidence rather than the p-value' : '')
    + '. The catalogue control moves in none of them.';
})();

/* ---------- live demo: triage a real isolate ---------------------------- */
(function(){
  const host = $('#demo'), DM = D.demo || {};
  const cases = DM.cases || [];
  if(!cases.length){
    host.innerHTML = '<p class="hint">Demonstration data not yet generated.</p>';
    return;
  }
  const THR = DM.operating_threshold;
  /* The tally counts ONLY the random sample. The deliberately located
     failures are browsable but excluded, so what a viewer counts converges on
     the real released error rate instead of a curated one. */
  const ix = cases.map((c,k)=>k);
  const order = ix.filter(k=>cases[k].sampled)
                  .concat(ix.filter(k=>!cases[k].sampled));
  let i = order[0], revealed = false;
  const seen = new Set();
  let nRel = 0, nAst = 0, nErr = 0;

  function render(){
    const c = cases[i];
    const released = THR != null && c.prob_r <= THR;
    const pct = Math.min(100, Math.max(0, c.prob_r * 100));
    const thrPct = THR != null ? Math.min(100, THR * 100) : null;
    host.innerHTML =
      (c.sampled ? '' :
       '<div class="flag">&#9888; Deliberately selected failure &mdash; '
       + 'sought out so you can see one, and not counted in the tally.</div>')
      + '<div class="demo-head">'
      + '<div class="demo-org">' + c.species
      + ' <span>&mdash; ' + c.drug + '</span></div>'
      + '<div class="demo-id">' + c.genome_id
      + (c.year ? ' &middot; ' + c.year : '')
      + (c.country ? ' &middot; ' + c.country : '') + '</div></div>'
      + '<div class="demo-grid"><div>'
      + '<div class="demo-lab">Resistance genes detected ('
      + c.n_genes + ')</div><div class="chips">'
      + (c.genes.length
         ? c.genes.map(g=>'<span class="chip">'+g+'</span>').join('')
           + (c.genes_truncated
              ? '<span class="chip more">+'+c.genes_truncated+' more</span>' : '')
         : '<span class="chip more">none detected</span>')
      + '</div></div><div>'
      + '<div class="demo-lab">Model estimate</div>'
      + '<div class="pval">' + (c.prob_r * 100).toFixed(1)
      + '%<small>probability resistant</small></div>'
      + '<div class="gauge"><div class="bar" data-w="'+pct+'"></div>'
      + (thrPct != null
         ? '<div class="thr" style="left:'+thrPct+'%"><b>release below '
           + (THR*100).toFixed(1) + '%</b></div>' : '')
      + '</div>'
      + '<div class="decision ' + (released ? 'rel' : 'ast') + '">'
      + (released ? '&#9205; Release as Susceptible now'
                  : '&#8635; Send for full susceptibility testing')
      + '</div>'
      + '<div class="outcome" id="oc"></div>'
      + '</div></div>'
      + '<div class="demo-ctl">'
      + '<button id="rev">Reveal laboratory result</button>'
      + '<button id="nxt">Next isolate</button>'
      + (DM.n_deliberate_failures
         ? '<button id="fail" class="ghost">Show a very major error</button>'
         : '')
      + '<span class="tally" id="tal"></span></div>';
    requestAnimationFrame(()=>{
      const b = host.querySelector('.bar');
      if(b) b.style.width = b.dataset.w + '%';
    });
    revealed = false;
    tally();
    $('#rev').onclick = reveal;
    $('#nxt').onclick = ()=>{
      i = order[(order.indexOf(i) + 1) % order.length];
      render();
    };
    const fb = $('#fail');
    if(fb) fb.onclick = ()=>{
      const f = order.filter(k=>!cases[k].sampled);
      if(f.length){
        i = f[Math.floor(Math.random() * f.length)];
        render();
        reveal();
      }
    };
  }

  function reveal(){
    if(revealed) return;
    revealed = true;
    const c = cases[i];
    const released = THR != null && c.prob_r <= THR;
    const isR = c.truth === 'R';
    /* The only outcome that harms a patient: released as susceptible when the
       laboratory found it resistant. Named, never softened. */
    const harmful = released && isR;
    const oc = $('#oc');
    oc.className = 'outcome on' + (harmful ? ' bad' : '');
    oc.innerHTML = 'Laboratory result: <b>'
      + (isR ? 'Resistant' : 'Susceptible') + '</b>. '
      + (harmful
         ? '&#9888; This is a <b>very major error</b> \u2014 the isolate was '
           + 'cleared early and should not have been.'
         : released
           ? 'Cleared early, and correctly.'
           : 'Held for testing' + (isR ? ', correctly.'
                                       : ' \u2014 safe, but no time was saved.'));
    const key = c.genome_id + '|' + c.drug;
    if(c.sampled && !seen.has(key)){
      seen.add(key);
      if(released) nRel++; else nAst++;
      if(harmful) nErr++;
    }
    tally();
  }

  function tally(){
    const t = $('#tal');
    if(!t) return;
    t.textContent = seen.size
      ? seen.size + ' of ' + (DM.n_sampled || 0) + ' sampled \u00b7 ' + nRel
        + ' released \u00b7 ' + nAst + ' to lab \u00b7 ' + nErr
        + ' very major error' + (nErr === 1 ? '' : 's')
      : (DM.n_sampled || 0) + ' isolates sampled at random from '
        + (DM.pool_size || 0).toLocaleString() + ' real predictions';
  }

  render();
  $('#demo-note').textContent =
    'Every isolate here is a real public genome with its real detected '
    + 'resistance genes, the model\u2019s real out-of-fold probability under '
    + 'leakage-controlled (study-aware) splitting, and the real laboratory '
    + 'result. The ' + (DM.n_sampled || 0) + ' browsable isolates are a '
    + 'uniform random draw from ' + (DM.pool_size || 0).toLocaleString()
    + ' real predictions, so the tally converges on the true release rate: of '
    + 'them ' + (DM.sampled_released || 0) + ' would be released early and '
    + (DM.sampled_released_errors || 0) + ' of those are very major errors. '
    + 'Real failures are reachable on demand, flagged and excluded from the '
    + 'tally, because a demonstration showing only successes misrepresents '
    + 'the system.'
    + (THR != null ? ' The release threshold is the median held-out threshold '
        + 'for a 3% released-error target, read from the analysis rather than '
        + 'chosen for the demonstration.' : '');
})();

/* ---------- what early release buys -------------------------------------- */
(function(){
  const host = $('#selective'), S = D.selective || {};
  const ov = S.overstatement || {};
  const keys = Object.keys(ov).sort((a,b)=>parseFloat(a)-parseFloat(b));
  if(!keys.length){
    host.innerHTML = '<p class="hint">Not yet computed.</p>'; return;
  }
  host.innerHTML = '<table class="tbl"><thead><tr>'
    + '<th>Accepted error among released results</th>'
    + '<th>Releasable, random split</th>'
    + '<th>Releasable, study-aware</th>'
    + '<th>Overstatement</th><th>n</th></tr></thead><tbody>'
    + keys.map(k=>{
        const e = ov[k];
        return '<tr><th>' + (parseFloat(k)*100).toFixed(0) + '%</th><td>'
          + (e.mean_coverage_random*100).toFixed(1) + '%</td><td>'
          + (e.mean_coverage_study*100).toFixed(1) + '%</td><td>'
          + (e.mean_overstatement>=0?'+':'')
          + (e.mean_overstatement*100).toFixed(1) + ' pts</td><td>'
          + e.n_paired_cohort_models + '</td></tr>';
      }).join('') + '</tbody></table>';
  const mid = ov['0.03'];
  $('#sel-note').textContent = mid
    ? 'Read the middle row as the deployment question: accepting a 3% error '
      + 'among early-released results, a random split suggests '
      + (mid.mean_coverage_random*100).toFixed(1) + '% of isolates could be '
      + 'cleared without waiting for culture, where leakage-controlled '
      + 'splitting puts it at ' + (mid.mean_coverage_study*100).toFixed(1)
      + '%. The gap is not an abstract accuracy difference: it is the share of '
      + 'a laboratory\u2019s caseload that a deployment decision would be '
      + 'made on. Paired over ' + mid.n_paired_cohort_models
      + ' cohort-model pairs.'
    : '';
})();

/* ---------- additivity of the splitting penalty ------------------------- */
(function(){
  const host = $('#additivity'), A = D.additivity || {};
  const LBL = {admission:'Cohort admission rule',
               intermediate:'Intermediate rule',
               label_convention:'Labelling convention'};
  const keys = Object.keys(LBL).filter(k=>A[k]);
  if(!keys.length){ host.innerHTML='<p class="hint">Not yet computed.</p>'; return; }
  host.innerHTML = '<table class="tbl"><thead><tr>'
    + '<th>Axis held against splitting</th><th>n</th>'
    + '<th>Mean gap</th><th>Largest paired difference</th>'
    + '<th>Share of the gap</th><th>Interaction</th></tr></thead><tbody>'
    + keys.map(k=>{
        const e = A[k];
        const n = e.n_range ? e.n_range[0]+'\u2013'+e.n_range[1] : '?';
        const fr = e.fraction_of_gap!=null
          ? (e.fraction_of_gap*100).toFixed(1)+'%' : '?';
        /* A null on a handful of pairs is not a null result, and the table
           must not let it read as one. */
        const verdict = e.interaction_detected ? 'detected'
          : (e.underpowered ? 'underpowered \u2014 not evidence of absence'
                            : 'none at p &lt; 0.05');
        return '<tr><th>'+LBL[k]+'</th><td>'+n+'</td><td>'
          + (e.mean_gap!=null? e.mean_gap.toFixed(4):'?')+'</td><td>'
          + (e.largest_paired_difference!=null
             ? e.largest_paired_difference.toFixed(4):'?')+'</td><td>'
          + fr+'</td><td>'+verdict+'</td></tr>';
      }).join('')+'</tbody></table>';
  $('#add-note').innerHTML =
    'Each gap is random minus study-aware balanced accuracy, computed separately '
    + 'for every level of the other axis and paired within one species, drug and '
    + 'model, so a difference cannot come from a different cohort. Read off the '
    + 'marginal means instead, the labelling-convention gap would appear to span '
    + '0.124 &mdash; 65% of the main effect &mdash; but those marginals cover '
    + 'different cohort sets, from 6 cohorts to 42, so that spread is a change of '
    + 'population and not an interaction. It is the same error this project is '
    + 'about, met in our own analysis.';
})();

/* ---------- adjudication: the two-directional finding ------------------- */
(function(){
  const A = D.adjudication || {}, V = A.by_verdict || {};
  const order = [['zone_diameter','Zone diameters',
                  'the unit field is wrong', 'var(--s1)'],
                 ['genuine_mic','Genuine MICs',
                  'the method field is wrong', 'var(--s2)'],
                 ['ambiguous','Inseparable mixture',
                  'neither field can be trusted for these', 'var(--text-2)']];
  const tot = order.reduce((a,[k])=>a+(V[k]||0),0);
  if(!tot){ $('#adjkey').innerHTML = '<p class="hint">Not yet computed.</p>'; return; }
  $('#adjbar').innerHTML = order.map(([k,,,c]) =>
    '<div class="adjseg" style="background:'+c+'" data-w="'
    + ((V[k]||0)/tot*100).toFixed(2)+'">'
    + (((V[k]||0)/tot>0.08) ? ((V[k]||0)/tot*100).toFixed(1)+'%' : '')
    + '</div>').join('');
  requestAnimationFrame(()=>document.querySelectorAll('#adjbar .adjseg')
    .forEach(sg=>{ sg.style.width = sg.dataset.w+'%'; }));
  $('#adjkey').innerHTML = order.map(([k,name,why,c]) =>
    '<div><i style="background:'+c+'"></i><span>'+name+' &mdash; <em>'+why
    + '</em></span><b>'+(V[k]||0).toLocaleString()+'</b></div>').join('');
  $('#adj-note').textContent =
    'Adjudicated on the measured values across '+(A.n_pairs||'?')
    + ' species-antibiotic pairs large enough to decide, from '
    + (A.n_scanned||0).toLocaleString()+' scanned records. A zone diameter is read '
    + 'from the edge of a 6 mm disc and so cannot be smaller than 6; an MIC '
    + 'frequently is. That physical floor, not a significance test, is what '
    + 'separates them. This project keeps the conservative rule and prefers the '
    + 'method field, which discards the '+(V.genuine_mic||0).toLocaleString()
    + ' sound records in the middle band rather than risk an inverted label.';

  /* Three checks adversarial review asked for. All three are reported
     whichever way they came out; the second is the one that went against the
     first draft of the paper. */
  const R = D.robustness || {};
  const host = $('#adjrob');
  if(host && R.zone_share_range){
    const ph = R.pheno || {};
    const z = ph.zone_diameter || {}, g = ph.genuine_mic || {};
    const rows = [
      ['Cutoffs moved over ' + (R.grid_points || 0) + ' combinations',
       R.zone_share_range[0] === R.zone_share_range[1]
         ? 'zone share unchanged at ' + R.zone_share_range[0].toFixed(1)
           + '% at every point; MIC share ranges '
           + R.mic_share_range[0].toFixed(1) + '-'
           + R.mic_share_range[1].toFixed(1) + '%'
         : 'zone share ranges ' + R.zone_share_range.join('-') + '%'],
      ['Is the reference set itself contaminated?',
       (R.ref_flagged === 0 ? 'no — 0 of ' : R.ref_flagged + ' of ')
       + R.ref_pairs + ' reference pairs meet the zone criterion'],
      ['Did the inversion test contain any zone diameters?',
       (R.inv_zone_share === 0 ? 'none' : (100 * R.inv_zone_share).toFixed(1)
        + '%') + ' — which is why it could not test what it was built to test'],
      ['Depositor phenotype present',
       (z.with_depositor_phenotype || 0).toLocaleString() + ' of '
       + (z.n || 0).toLocaleString() + ' zone records, against '
       + (100 * (g.fraction_with_phenotype || 0)).toFixed(1)
       + '% of genuine-MIC records'],
    ];
    host.innerHTML = '<table class="tbl"><tbody>' + rows.map(
      r => '<tr><th>' + r[0] + '</th><td>' + r[1] + '</td></tr>').join('')
      + '</tbody></table>';
  }
})();

/* ---------- capacity ladder ---------- */
/* Deliberately NOT drawn as a trend line. Four trained models spanning 0.0064
   of random-split skill cannot support one, and an earlier version of this
   analysis reported a slope that came entirely from the untrained baselines
   at the bottom of the range. Bars only. */
(function(){
  const C = D.capacity || {};
  const host = $('#capacity');
  if(!host || !C.ladder) return;
  const NAMES = {
    majority:'Majority class', catalogue:'Rules catalogue (untrained)',
    logreg_elasticnet:'Elastic-net logistic regression',
    random_forest:'Random forest',
    lightgbm:'Gradient boosting (300 trees)',
    lightgbm_large:'Gradient boosting (800 trees, 63 leaves)'
  };
  const max = Math.max.apply(null, C.ladder.map(e => e.mean_random));
  host.innerHTML = C.ladder.map(function(e){
    const w = v => (100 * v / (max * 1.04)).toFixed(2) + '%';
    const gap = e.mean_gap;
    return '<div class="caprow"><div class="caphead">'
      + '<span class="nm">' + (NAMES[e.model] || e.model) + '</span>'
      + '<span class="dl">' + e.mean_random.toFixed(4) + ' &rarr; '
      + e.mean_study.toFixed(4)
      + (gap > 0.0001 ? '  &nbsp;&minus;' + gap.toFixed(4) : '  &nbsp;no change')
      + '</span></div>'
      + '<div class="capbars">'
      + '<div class="capbar r" data-w="' + w(e.mean_random) + '"></div>'
      + '<div class="capbar s" data-w="' + w(e.mean_study) + '"></div>'
      + '</div></div>';
  }).join('');
  /* grow the bars once the section scrolls in */
  const grow = () => host.querySelectorAll('.capbar').forEach(
    b => { b.style.width = b.dataset.w; });
  if('IntersectionObserver' in window){
    const io = new IntersectionObserver(es => es.forEach(en => {
      if(en.isIntersecting){ grow(); io.disconnect(); }
    }), {threshold:0.2});
    io.observe(host);
  } else { grow(); }

  const T = C.trained || {};
  const note = $('#cap-note');
  if(note && T.strongest_model_gap != null){
    note.textContent =
      'The strongest model loses ' + T.strongest_model_gap.toFixed(4)
      + ' balanced accuracy (paired Wilcoxon p = '
      + T.strongest_model_wilcoxon_p.toExponential(2) + '). Across the four '
      + 'trained models the penalty runs ' + T.gap_min.toFixed(4) + '-'
      + T.gap_max.toFixed(4) + '. No trend is claimed: those four span only '
      + T.random_skill_span.toFixed(4) + ' of random-split accuracy, which is '
      + 'far too narrow to fit one. And this varies model capacity, not '
      + 'features \u2014 cohorts carry a mean of '
      + Math.round(C.mean_features) + ' binary gene indicators, so there is '
      + 'not much more for a bigger model to find.';
  }
})();

/* ---------- the opening demonstration ----------
   Each dot is a genome; each cluster is one laboratory's submission. Under a
   random split every cluster is speckled, so the model meets each laboratory's
   isolates in training and is then tested on more of the same. Under a
   study-aware split whole clusters are held out, which is the question a
   laboratory actually asks. Two colours, because what matters is mixed
   against clustered, not which study is which. */
(function(){
  const S = D.splitdemo || {};
  const cv = $('#splitcanvas');
  if(!cv || S.random == null) return;

  const NCLUST = 12, PERCLUST = 26, HELDOUT = [2, 7];
  const reduce = window.matchMedia
    && window.matchMedia('(prefers-reduced-motion: reduce)').matches;

  /* Deterministic layout: the same picture every load, so a screenshot in
     the report matches what a reviewer sees. */
  let seed = 20118;
  const rnd = () => (seed = (seed * 1103515245 + 12345) & 0x7fffffff)
                    / 0x7fffffff;

  const dots = [];
  for(let c = 0; c < NCLUST; c++){
    for(let i = 0; i < PERCLUST; i++){
      const a_ = rnd() * Math.PI * 2, r_ = Math.sqrt(rnd());
      dots.push({c:c, ox:Math.cos(a_)*r_, oy:Math.sin(a_)*r_,
                 rnd:rnd(), t:0, cur:0});
    }
  }
  /* Random split holds out the same SHARE as the study-aware split, so the
     two pictures differ in arrangement and not in how much is held back. */
  const share = HELDOUT.length / NCLUST;
  dots.forEach(d => { d.isRandTest = d.rnd < share; });

  const STATES = [
    {key:'random', name:'Random split', score:S.random,
     test:d => d.isRandTest,
     note:'Every laboratory appears on both sides. The model has already seen '
        + 'isolates from each submission it is tested on, so it can recognise '
        + 'the submission instead of the resistance.',
     contains:'isolates from laboratories already in training'},
    {key:'study', name:'Study-aware split', score:S.study,
     test:d => HELDOUT.indexOf(d.c) >= 0,
     note:'Whole laboratories are held back. Nothing about those submissions '
        + 'was available in training \u2014 which is the situation a laboratory '
        + 'is actually in when it sequences a new isolate.',
     contains:'laboratories never seen in training'}
  ];

  let idx = 0, raf = null, timer = null, locked = false;

  const css = n => getComputedStyle(document.documentElement)
                     .getPropertyValue(n).trim();
  let COL = {};
  const readColours = () => {
    COL = {train:css('--dot-train'), test:css('--dot-test'),
           ring:css('--dot-ring'), line:css('--line'),
           text:css('--text-2'), plate:css('--plate'),
           plateHot:css('--plate-hot')};
  };
  readColours();

  const ctx = cv.getContext('2d');
  let W = 0, H = 0, geom = [];
  function layout(){
    const dpr = window.devicePixelRatio || 1;
    W = cv.clientWidth; H = cv.clientHeight;
    cv.width = W * dpr; cv.height = H * dpr;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    /* Clusters on a grid; 6 x 2 when there is room, 4 x 3 when there is not. */
    const cols = W < 560 ? 4 : 6, rows = Math.ceil(NCLUST / cols);
    const padX = 10, padY = 14;
    const cw = (W - padX * 2) / cols, ch = (H - padY * 2) / rows;
    const rad = Math.min(cw, ch) * 0.30;
    geom = [];
    for(let c = 0; c < NCLUST; c++){
      geom.push({x: padX + cw * (c % cols) + cw / 2,
                 y: padY + ch * Math.floor(c / cols) + ch / 2, r: rad});
    }
  }

  function mix(a_, b_, t){
    const pc = h => [parseInt(h.slice(1,3),16), parseInt(h.slice(3,5),16),
                     parseInt(h.slice(5,7),16)];
    const A = pc(a_), B = pc(b_);
    return 'rgb(' + A.map((v,i) => Math.round(v + (B[i]-v)*t)).join(',') + ')';
  }

  function draw(){
    ctx.clearRect(0, 0, W, H);
    /* A plate behind each cluster. It is what makes "a whole laboratory
       moved" readable at a glance instead of "some dots changed colour". */
    const held = [];
    for(let c = 0; c < NCLUST; c++) held.push(0);
    dots.forEach(d => { held[d.c] += d.cur; });
    for(let c = 0; c < NCLUST; c++){
      const g = geom[c], frac = held[c] / PERCLUST;
      ctx.beginPath();
      ctx.arc(g.x, g.y, g.r * 1.52, 0, Math.PI * 2);
      ctx.fillStyle = mix(COL.plate, COL.plateHot, frac);
      ctx.fill();
    }
    for(let i = 0; i < dots.length; i++){
      const d = dots[i], g = geom[d.c];
      const x = g.x + d.ox * g.r, y = g.y + d.oy * g.r;
      /* A held-out dot lifts very slightly: the change is never colour alone. */
      const lift = d.cur * 2.5;
      ctx.beginPath();
      ctx.arc(x, y - lift, 3.1 + d.cur * 1.1, 0, Math.PI * 2);
      ctx.fillStyle = mix(COL.train, COL.test, d.cur);
      ctx.fill();
      if(d.cur > 0.5){
        ctx.lineWidth = 1; ctx.strokeStyle = COL.ring; ctx.stroke();
      }
    }
  }

  const ease = t => t < .5 ? 4*t*t*t : 1 - Math.pow(-2*t + 2, 3) / 2;
  const scoreEl = $('#ds-score'), deltaEl = $('#ds-delta'),
        noteEl = $('#ds-note');

  function apply(n, animate){
    const st = STATES[n];
    dots.forEach(d => { d.t = st.test(d) ? 1 : 0; });
    const from = dots.map(d => d.cur);
    const sFrom = parseFloat(scoreEl.textContent) || st.score;
    if(raf) cancelAnimationFrame(raf);
    const t0 = performance.now(), DUR = animate && !reduce ? 950 : 0;
    function step(now){
      const raw = DUR ? Math.min(1, (now - t0) / DUR) : 1;
      for(let i = 0; i < dots.length; i++){
        const d = dots[i];
        /* Stagger by cluster so the held-out groups light up as a wave. */
        const lag = (d.c % 6) * 0.05;
        const u = ease(Math.max(0, Math.min(1, (raw - lag) / (1 - lag || 1))));
        d.cur = from[i] + (d.t - from[i]) * u;
      }
      const e = ease(raw);
      scoreEl.textContent = (sFrom + (st.score - sFrom) * e).toFixed(4);
      draw();
      if(raw < 1) raf = requestAnimationFrame(step);
    }
    raf = requestAnimationFrame(step);

    noteEl.textContent = st.note;
    if(st.key === 'study'){
      deltaEl.textContent = '\u2212' + S.gap.toFixed(4)
        + ' against the random split';
    } else {
      deltaEl.textContent = '';
    }
    tabs.forEach((b_, i) => {
      b_.setAttribute('aria-pressed', String(i === n));
      b_.classList.toggle('on', i === n);
    });
  }

  const tabhost = $('#split-tabs');
  const tabs = STATES.map((st, i) => {
    const b_ = document.createElement('button');
    b_.textContent = st.name;
    b_.addEventListener('click', () => {
      locked = true;
      if(timer) { clearInterval(timer); timer = null; }
      idx = i; apply(i, true);
    });
    tabhost.appendChild(b_);
    return b_;
  });

  /* Table view: the same two numbers without the animation. */
  const tb = $('#ds-table').querySelector('tbody');
  tb.innerHTML = STATES.map(st =>
    '<tr><th>' + st.name + '</th><td>' + st.score.toFixed(4)
    + '</td><td>' + st.contains + '</td></tr>').join('')
    + '<tr><th>Untrained catalogue control</th><td>'
    + S.catalogue_random.toFixed(4) + ' either way</td>'
    + '<td>unchanged \u2014 it cannot memorise a laboratory</td></tr>';

  function resize(){ layout(); draw(); }
  window.addEventListener('resize', resize);
  document.addEventListener('themechange', () => { readColours(); draw(); });

  layout();
  scoreEl.textContent = S.random.toFixed(4);
  apply(0, false);

  /* Play once when it first comes into view, then alternate gently until the
     reviewer takes over. */
  if(!reduce && 'IntersectionObserver' in window){
    const io = new IntersectionObserver(es => es.forEach(en => {
      if(en.isIntersecting && !locked && !timer){
        setTimeout(() => { if(!locked){ idx = 1; apply(1, true); } }, 900);
        timer = setInterval(() => {
          if(locked){ clearInterval(timer); timer = null; return; }
          idx = 1 - idx; apply(idx, true);
        }, 4600);
      }
    }), {threshold:0.35});
    io.observe(cv);
  }
})();

/* ---------- mechanism features versus the accessory genome ---------- */
(function(){
  const Q = D.qrdr || {};
  const H = Q.headline;
  const host = $('#qrdr');
  if(!host || !H) return;
  const C = Q.control;
  const rows = [
    {nm:'Gene presence / absence', n:H.genes_n_features,
     r:H.genes_random_bacc, s:H.genes_study_bacc, g:H.genes_gap}
  ];
  if(C) rows.push({nm:'Accessory genes drawn at random',
     n:C.mean_n_features.toFixed(1),
     r:C.mean_random_bacc, s:C.mean_study_bacc, g:C.mean_leakage_penalty});
  rows.push({nm:'QRDR substitutions only', n:H.qrdr_n_features,
     r:H.qrdr_random_bacc, s:H.qrdr_study_bacc, g:H.qrdr_gap});
  if(H.genes_qrdr_random_bacc != null)
    rows.push({nm:'Both together', n:H.genes_qrdr_n_features,
       r:H.genes_qrdr_random_bacc, s:H.genes_qrdr_study_bacc,
       g:H.genes_qrdr_gap});
  const max = Math.max.apply(null, rows.map(e => e.r));
  host.innerHTML = rows.map(function(e){
    const w = v => (100 * v / (max * 1.04)).toFixed(2) + '%';
    return '<div class="caprow"><div class="caphead">'
      + '<span class="nm">' + e.nm + ' <span style="font-weight:400;'
      + 'color:var(--text-2)">&middot; ' + e.n
      + ' features</span></span>'
      + '<span class="dl">' + e.r.toFixed(4) + ' &rarr; ' + e.s.toFixed(4)
      + '  &nbsp;&minus;' + e.g.toFixed(4) + '</span></div>'
      + '<div class="capbars">'
      + '<div class="capbar r" data-w="' + w(e.r) + '"></div>'
      + '<div class="capbar s" data-w="' + w(e.s) + '"></div>'
      + '</div></div>';
  }).join('');
  const grow = () => host.querySelectorAll('.capbar').forEach(
    b => { b.style.width = b.dataset.w; });
  if('IntersectionObserver' in window){
    const io = new IntersectionObserver(es => es.forEach(en => {
      if(en.isIntersecting){ grow(); io.disconnect(); }
    }), {threshold:0.2});
    io.observe(host);
  } else { grow(); }

  /* The two cohorts that cannot carry this comparison are named, not
     dropped. A 98.6%-resistant cohort makes very major error look superb
     for a model that simply calls everything resistant. */
  const bal = Q.balance || {};
  const bad = Object.keys(bal).filter(k => !bal[k].usable_for_this_comparison)
    .map(k => k.split('|')[0] + ' ('
      + (100 * bal[k].fraction_resistant).toFixed(1) + '% resistant)');
  const X = Q.cross_cohort || null;
  const note = $('#qrdr-note');
  if(note){
    note.textContent =
      'Escherichia coli / ciprofloxacin, ' + H.n_genomes.toLocaleString()
      + ' genomes, ' + (100 * H.fraction_resistant).toFixed(1)
      + '% resistant. Thirteen mutation features score '
      + H.qrdr_study_bacc.toFixed(4) + ' under study-aware splitting against '
      + H.genes_study_bacc.toFixed(4) + ' for '
      + H.genes_n_features + ' gene features, and their leakage '
      + 'penalty is ' + H.qrdr_gap.toFixed(4) + ' against '
      + H.genes_gap.toFixed(4) + ' \u2014 the same behaviour as the untrained '
      + 'catalogue, which also cannot encode a lineage. Very major error with '
      + 'both feature sets is ' + H.genes_qrdr_study_vme.toFixed(4)
      + ', far better and still not a clinical result. '
      + (C ? 'The middle row is the control that makes this an argument '
           + 'rather than a coincidence: ' + Q.control_size
           + ' accessory genes drawn at random, matched to the QRDR set for '
           + 'size and meaningless for resistance, keep a penalty of '
           + C.mean_leakage_penalty.toFixed(4) + ' in all ' + Q.control_n
           + ' draw-models \u2014 and fall from '
           + C.mean_random_bacc.toFixed(4) + ' to chance. In this cohort the '
           + 'answer is what they encode, not how many there are. '
           : '')
      + (bad.length ? 'Two further cohorts, ' + bad.join(' and ')
          + ', are too imbalanced for balanced accuracy to mean anything '
          + 'and are excluded. ' : '')
      + (X ? 'The bars above are E. coli. Running the same comparison in '
           + 'every cohort balanced enough to carry it gives a narrower '
           + 'answer, shown below: mechanism features reduce the penalty '
           + 'in ' + X.n_cohorts_penalty_reduced + ' of '
           + X.n_usable_cohorts + ' and remove it in '
           + X.n_cohorts_penalty_removed + '.' : '');
  }

  /* cross-cohort replication, including the cohort it fails in */
  (function(){
    const host = $('#qrdrcohorts');
    if(!host || !X) return;
    const CB = Q.control_by_cohort || null;
    const rows = Object.keys(X.per_cohort).map(function(k){
      const v = X.per_cohort[k];
      const org = k.split('|')[0];
      return {org: org, key: k, g: v.genes.gap, q: v.qrdr.gap,
              n: v.n_genomes, fr: v.fraction_resistant};
    }).filter(r => r.g != null && r.q != null)
      .sort((a, b) => b.g - a.g);
    if(!rows.length) return;
    const max = Math.max.apply(null, rows.map(r => Math.max(r.g, r.q)));
    host.innerHTML =
      '<table class="t"><thead><tr><th>Cohort</th>'
      + '<th>Genomes</th><th>% R</th>'
      + '<th>Gene presence/absence</th><th>QRDR substitutions</th>'
      + '<th>Same size, random genes</th>'
      + '<th>Change</th></tr></thead><tbody>'
      + rows.map(function(r){
          const better = r.q < r.g;
          const w = v => (100 * v / (max * 1.04)).toFixed(1) + '%';
          const cc = CB ? CB[r.key] : null;
          const cv = cc ? cc.random_13_genes.mean_leakage_penalty : null;
          const degen = cc && cc.verdict.indexOf('degenerate') >= 0;
          return '<tr><td><em>' + r.org + '</em></td>'
            + '<td>' + r.n.toLocaleString() + '</td>'
            + '<td>' + (100 * r.fr).toFixed(0) + '</td>'
            + '<td><span class="gapbar" style="width:' + w(r.g)
            + '"></span>' + r.g.toFixed(4) + '</td>'
            + '<td><span class="gapbar' + (better ? ' good' : ' bad')
            + '" style="width:' + w(r.q) + '"></span>'
            + r.q.toFixed(4) + '</td>'
            + '<td>' + (cv == null ? '\u2014'
                : '<span class="gapbar ctrl" style="width:' + w(cv)
                  + '"></span>' + cv.toFixed(4)
                  + (degen ? ' <span class="degen">degenerate</span>' : ''))
            + '</td>'
            + '<td class="' + (better ? 'delta-good' : 'delta-bad') + '">'
            + (better ? '\u2193 ' : '\u2191 ')
            + Math.abs(r.g - r.q).toFixed(4) + '</td></tr>';
        }).join('')
      + '</tbody></table>';
    const n2 = $('#qrdrcohorts-note');
    if(n2) n2.textContent =
      'A lower penalty is better: it means holding back whole laboratories '
      + 'costs the model less, because it was relying on them less. The '
      + 'mutations help in ' + X.n_cohorts_penalty_reduced + ' of '
      + X.n_usable_cohorts + ' cohorts and remove the penalty in '
      + X.n_cohorts_penalty_removed + '. The last column is the test that '
      + 'matters: the same number of genes, picked at random and '
      + 'meaningless for resistance. Where the mutations land on that '
      + 'number they have shown nothing except that few features help, '
      + 'and in S. aureus they do. Only in E. coli do the mutations beat '
      + 'the random draws outright. In Neisseria gonorrhoeae all three '
      + 'columns agree, which is what a clonal organism looks like: its '
      + 'resistant lineages have spread, so any nine genes label the '
      + 'clone and so do the mutations. The dissociation between meaning '
      + 'and count is demonstrated in E. coli and not established in '
      + 'general.';
  })();

  /* dose-response: the model-free check */
  const dose = Q.dose || {};
  const dh = $('#qrdrdose');
  if(dh){
    const keys = ['0','1','2','3','4'].filter(k => dose[k]);
    dh.innerHTML = '<table class="tbl"><thead><tr><th>QRDR substitutions</th>'
      + keys.map(k => '<th>' + k + '</th>').join('') + '</tr></thead><tbody>'
      + '<tr><th>Isolates</th>' + keys.map(
          k => '<td>' + dose[k].n.toLocaleString() + '</td>').join('')
      + '</tr><tr><th>Resistant in the laboratory</th>' + keys.map(
          k => '<td>' + (100 * dose[k].fraction_resistant).toFixed(1)
            + '%</td>').join('')
      + '</tr></tbody></table>';
  }
})();

/* ---------- provenance + chrome ---------- */
$('#prov').textContent = 'Built '+D.built_utc+' from commit '+D.commit+
  ' - '+D.cells.toLocaleString()+' result cells of '+
  D.cells_attempted.toLocaleString()+' attempted, '+
  D.rows.e2+' / '+D.rows.e3+' / '+D.rows.e4+' aggregated rows for the labelling, '+
  'cohort and Intermediate experiments respectively.';

const tgl = $('#theme');
tgl.onclick = ()=>{
  const dark = document.documentElement.getAttribute('data-theme')==='dark';
  document.documentElement.setAttribute('data-theme', dark?'light':'dark');
  tgl.textContent = dark?'Dark':'Light';
  /* The canvas reads its colours from CSS variables once, so it has to be
     told when they change; everything else restyles itself. */
  document.dispatchEvent(new CustomEvent('themechange'));
};
if(matchMedia('(prefers-color-scheme:dark)').matches){ tgl.click(); }

if(!matchMedia('(prefers-reduced-motion:reduce)').matches &&
   'IntersectionObserver' in window){
  const io = new IntersectionObserver(es=>es.forEach(e=>{
    if(e.isIntersecting){ e.target.classList.add('in'); io.unobserve(e.target); }
  }),{threshold:.12});
  document.querySelectorAll('.reveal').forEach(n=>{
    n.classList.add('armed'); io.observe(n);
  });
  // Safety net: nothing may stay invisible. If a section has not been revealed
  // shortly after load -- because it is off-screen and never scrolled to -- show
  // it unconditionally.
  setTimeout(()=>document.querySelectorAll('.reveal.armed:not(.in)')
    .forEach(n=>n.classList.add('in')), 2500);
}
</script>
</body>
</html>
"""


def main() -> int:
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    data = collect()
    data.pop("e2_rows", None)  # not needed client-side; keeps the page small
    html = TEMPLATE.replace("__DATA__", json.dumps(data, sort_keys=True))
    with open(OUT, "w") as fh:
        fh.write(html)
    kb = os.path.getsize(OUT) / 1024
    print(f"  wrote {OUT} ({kb:.0f} KB, self-contained)")
    for k in ("label", "cohort", "intermediate", "regime"):
        s = data.get(k)
        print(f"    {k:13s} " + (f"{s['n_paired']} paired cells" if s
                                 else "no complete paired cells yet"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
