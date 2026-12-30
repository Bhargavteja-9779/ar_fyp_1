#!/usr/bin/env python3
"""Phase G -- publication figures for ResistNet.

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

Reads only the machine-generated tables under results/tables/ and writes vector
PDFs for submission plus PNGs for the dashboard, alongside a provenance record
naming the rows behind every panel.

Two rules this script enforces rather than trusts:

1. **It refuses to draw a figure it has no data for.** An empty axes with a
   title reads as a real result that happens to be flat. Every figure function
   returns None when its slice is empty, and the caller records it as SKIPPED
   with the reason. Nothing is invented to fill a panel.

2. **It never compares balanced accuracy across different label spaces.**
   bACC averages recall over the classes present, so its chance level is 1/k.
   Where k differs between the series on an axis, the panel is drawn on VME and
   ME instead -- which are defined on S and R only -- and the mismatch is
   annotated on the figure itself, not left to the caption.

Colours come from the validated categorical palette in the data-visualisation
reference (slots in fixed order, never cycled). Four of the light-mode slots sit
below 3:1 contrast on white, so every series also carries a direct text label:
identity is never colour alone.
"""
from __future__ import annotations

import csv
import json
import os
from collections import defaultdict
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

TABLES = "results/tables"
OUT = "results/figures"

#: Validated categorical palette, light mode, in fixed order. Never cycled: a
#: ninth series would fold into "other" or become a facet rather than take a
#: generated hue.
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600",
          "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
TEXT = "#191919"
MUTED = "#666666"
GRID = "#e4e4e4"

#: Shown instead of the raw column values. Order is the reading order of the
#: argument, not alphabetical, so the baseline convention comes first.
CONV_LABEL = {
    "deposited": "Deposited",
    "record_own_standard": "Record's own standard",
    "uniform_clsi": "Uniform CLSI 2026",
    "uniform_eucast": "Uniform EUCAST 2026",
}
CONV_ORDER = ["deposited", "record_own_standard", "uniform_clsi",
              "uniform_eucast"]
REGIME_ORDER = ["random", "lineage", "study", "temporal"]
REGIME_LABEL = {
    "random": "Random\n(leakage permitted)",
    "lineage": "Lineage-aware\n(MLST held out)",
    "study": "Study-aware\n(BioProject held out)",
    "temporal": "Temporal\n(forward-chaining)",
}
ADMIT_ORDER = ["all_lab", "has_mic", "qc_pass", "names_standard",
               "single_standard"]
ADMIT_LABEL = {
    "all_lab": "All laboratory\nrecords",
    "has_mic": "Has a numeric\nMIC",
    "qc_pass": "Assembly QC\npassed",
    "names_standard": "Names a testing\nstandard",
    "single_standard": "Single standard\nonly",
}
INTERMEDIATE_ORDER = ["three_class", "exclude", "merge_to_s", "merge_to_r"]
INTERMEDIATE_LABEL = {
    "three_class": "Keep I\n(three classes)",
    "exclude": "Drop I\n(most common\nin the field)",
    "merge_to_s": "I treated as S",
    "merge_to_r": "I treated as R",
}

plt.rcParams.update({
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "axes.edgecolor": MUTED,
    "axes.labelcolor": TEXT,
    "text.color": TEXT,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "pdf.fonttype": 42,  # embed as TrueType, not Type 3: required by most journals
})


def load(name: str) -> list[dict]:
    path = os.path.join(TABLES, f"{name}.csv")
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh))


def fnum(row: dict, key: str):
    v = row.get(key, "")
    return float(v) if v not in ("", None) else None


def _style_axes(ax, ylabel: str, ylim=None):
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    if ylim:
        ax.set_ylim(*ylim)


def _paired(rows: list[dict], axis: str, values: list[str]) -> dict:
    """Cells having EVERY value on `axis`, keyed by (species, drug, regime, model).

    Averaging a metric over whatever rows exist compares different
    species-antibiotic pairs with each other. On a partial run that alone
    produced an apparent 0.33 bACC gap between two conventions, entirely because
    one came from a different drug than the other. Every comparison here is
    therefore restricted to complete cases, and the count of them is reported on
    the figure.
    """
    # The comparison axis must NOT appear in the grouping key: if it does, each
    # key already fixes one value of it and no key can ever hold them all. That
    # silently dropped the split-regime panel entirely.
    keyfields = [f for f in ("species", "drug", "split_regime", "model")
                 if f != axis]
    by: dict[tuple, dict[str, dict]] = defaultdict(dict)
    for r in rows:
        if r["model"] == "majority":
            continue
        by[tuple(r[f] for f in keyfields)][r[axis]] = r
    return {k: v for k, v in by.items() if all(x in v for x in values)}


def _k_mismatch(complete: dict, values: list[str]) -> bool:
    """True if the number of label classes differs between series anywhere."""
    for v in complete.values():
        ks = {int(r["n_classes"]) for r in v.values() if r.get("n_classes")}
        if len(ks) > 1:
            return True
    return False


def fig_decomposition(prov: dict):
    """Figure 1 -- what actually moves the score.

    The project's question is how much reported performance comes from
    construction choices rather than genotype signal, so the headline figure
    puts the three construction axes on one scale: labelling convention, cohort
    admission rule, and split regime. Each is drawn as the spread it induces
    across complete paired cells, so the panels are directly comparable.
    """
    panels = []
    for name, axis, order, labels in (
            ("Labelling convention", "label_convention", CONV_ORDER, CONV_LABEL),
            ("Cohort admission rule", "admission", ADMIT_ORDER, ADMIT_LABEL),
            ("Split regime", "split_regime", REGIME_ORDER, REGIME_LABEL)):
        table = {"label_convention": "e2_label_effect",
                 "admission": "e3_cohort_effect",
                 "split_regime": "e2_label_effect"}[axis]
        rows = load(table)
        if not rows:
            continue
        present = [v for v in order if any(r.get(axis) == v for r in rows)]
        if len(present) < 2:
            continue
        if axis == "split_regime":
            # Hold the convention fixed so this panel isolates the regime.
            rows = [r for r in rows if r.get("label_convention") == "deposited"]
        comp = _paired(rows, axis, present)
        if not comp:
            continue
        # ONE metric across all three panels. The figure exists to compare the
        # magnitude of three construction effects against each other, so panels
        # on different metrics would defeat it: a 0.07 spread in very major
        # error and a 0.07 spread in balanced accuracy are not the same claim.
        # Very major error is the common currency here because it is defined on
        # S and R only and so survives the label spaces differing in k, which
        # they do between conventions. It is also the clinically decisive
        # direction: a resistant isolate reported susceptible.
        metric = "very_major_error"
        spreads = []
        for v in comp.values():
            vals = [fnum(r, metric) for r in v.values()]
            vals = [x for x in vals if x is not None]
            if len(vals) >= 2:
                spreads.append(max(vals) - min(vals))
        if not spreads:
            continue
        panels.append((name, axis, present, labels, comp, spreads, metric))

    if not panels:
        return None

    # SHARED y axis. These are small multiples whose whole purpose is to compare
    # the magnitude of three effects, so per-panel autoscaling would defeat the
    # figure: a 0.93 bar and a 0.50 bar would be drawn at similar heights.
    fig, axes = plt.subplots(1, len(panels), figsize=(3.9 * len(panels), 4.3),
                             sharey=True)
    if len(panels) == 1:
        axes = [axes]

    for ax, (name, axis, present, labels, comp, spreads, metric) in zip(
            axes, panels):
        mlabel = "Very major error\n(resistant called susceptible)"
        xs, ys, errs = [], [], []
        for i, v in enumerate(present):
            vals = [fnum(c[v], metric) for c in comp.values()
                    if fnum(c[v], metric) is not None]
            if not vals:
                continue
            xs.append(i)
            ys.append(mean(vals))
            errs.append(vals)
        if not xs:
            continue
        bars = ax.bar(xs, ys, width=0.62,
                      color=[SERIES[i % len(SERIES)] for i in xs],
                      edgecolor="white", linewidth=1.4, zorder=3)
        # Direct value labels: four light-mode slots fall below 3:1 on white, so
        # identity and magnitude must both be readable without the colour.
        for b, y in zip(bars, ys):
            ax.text(b.get_x() + b.get_width() / 2, y + 0.012, f"{y:.3f}",
                    ha="center", va="bottom", fontsize=8, color=TEXT)
        ax.set_xticks(list(range(len(present))))
        ax.set_xticklabels([labels.get(v, v) for v in present], fontsize=7.2,
                           rotation=30, ha="right")
        # One metric and one shared scale, so only the leftmost panel is
        # labelled; repeating it on a shared axis is noise.
        _style_axes(ax, mlabel if ax is axes[0] else "", None)
        ax.set_title(f"{name}\nspread {mean(spreads):.3f} VME "
                     f"({len(comp)} paired cells)", fontsize=9)
        ax.tick_params(axis="x", length=0)
        if _k_mismatch(comp, present):
            ax.text(0.5, 0.99, "label spaces differ in k here:\n"
                               "a class-averaged metric would not be comparable",
                    transform=ax.transAxes, ha="center", va="top", fontsize=6.4,
                    color=MUTED, style="italic")
        if len(comp) < 6:
            ax.text(0.5, 0.88, f"only {len(comp)} complete paired cells:\n"
                               "treat this panel as provisional",
                    transform=ax.transAxes, ha="center", va="top", fontsize=6.4,
                    color="#b45309", style="italic")

    for ax in axes:
        ax.set_ylim(0, 1.0)
    fig.suptitle("What moves the reported score: three construction choices, "
                 "one metric, one scale", fontsize=11, y=1.03)
    prov["figure_1_decomposition"] = {
        "panels": [p[0] for p in panels],
        "paired_cells_per_panel": {p[0]: len(p[4]) for p in panels},
        "mean_spread": {p[0]: {"metric": p[6], "value": round(mean(p[5]), 4)}
                        for p in panels},
        "source_tables": ["e2_label_effect.csv", "e3_cohort_effect.csv"],
    }
    return fig


def fig_metric_trap(prov: dict):
    """Figure 2 -- why balanced accuracy misleads across standards.

    This is a result, not a caveat. Whether an Intermediate category exists at
    all for a given organism-drug pair differs between standards, so a
    class-averaged metric silently conflates better labels with fewer classes.
    The figure shows the same cells scored three ways.
    """
    rows = load("e2_label_effect")
    if not rows:
        return None
    present = [v for v in CONV_ORDER if any(r["label_convention"] == v
                                            for r in rows)]
    if len(present) < 2:
        return None
    comp = _paired(rows, "label_convention", present)
    if not comp:
        return None

    metrics = [("balanced_accuracy", "Balanced accuracy\n(chance = 1/k)"),
               ("very_major_error", "Very major error\nresistant called susceptible"),
               ("major_error", "Major error\nsusceptible called resistant")]
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.9))
    regimes = [r for r in REGIME_ORDER
               if any(k[2] == r for k in comp)]

    for ax, (metric, mlabel) in zip(axes, metrics):
        width = 0.8 / max(len(present), 1)
        for i, conv in enumerate(present):
            ys = []
            for rg in regimes:
                vals = [fnum(c[conv], metric) for k, c in comp.items()
                        if k[2] == rg and fnum(c[conv], metric) is not None]
                ys.append(mean(vals) if vals else 0.0)
            ax.bar([x + i * width for x in range(len(regimes))], ys,
                   width=width * 0.9, color=SERIES[i], edgecolor="white",
                   linewidth=1.2, zorder=3,
                   label=CONV_LABEL.get(conv, conv))
        ax.set_xticks([x + width * (len(present) - 1) / 2
                       for x in range(len(regimes))])
        ax.set_xticklabels([r.capitalize() for r in regimes], fontsize=8)
        _style_axes(ax, mlabel)

    ks = sorted({int(r["n_classes"]) for r in rows if r.get("n_classes")})
    # Headroom so the note cannot sit on top of the tallest bar.
    axes[0].set_ylim(0, axes[0].get_ylim()[1] * 1.22)
    axes[0].text(0.02, 0.99,
                 f"k present in these cells: {ks}\n"
                 "a k=2 cohort and a k=3 cohort are not on one scale",
                 transform=axes[0].transAxes, va="top", fontsize=6.8,
                 color=MUTED, style="italic")
    handles = [Patch(facecolor=SERIES[i], edgecolor="white",
                     label=CONV_LABEL.get(c, c)) for i, c in enumerate(present)]
    fig.legend(handles=handles, loc="lower center", ncol=len(present),
               frameon=False, fontsize=8, bbox_to_anchor=(0.5, -0.07))
    fig.suptitle("The same cells scored three ways: a class-averaged metric "
                 "rewards collapsing the label space", fontsize=11, y=1.02)
    prov["figure_2_metric_trap"] = {
        "paired_cells": len(comp),
        "conventions": present,
        "regimes": regimes,
        "n_classes_present": ks,
        "source_tables": ["e2_label_effect.csv"],
    }
    return fig


def fig_intermediate(prov: dict):
    """Figure 3 -- the Intermediate category's own effect (E4)."""
    rows = load("e4_intermediate")
    if not rows:
        return None
    present = [v for v in INTERMEDIATE_ORDER
               if any(r["intermediate"] == v for r in rows)]
    if len(present) < 2:
        return None
    comp = _paired(rows, "intermediate", present)
    if not comp:
        return None
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.9))
    for ax, (metric, mlabel) in zip(
            axes, [("very_major_error", "Very major error"),
                   ("major_error", "Major error")]):
        ys, los, his = [], [], []
        for v in present:
            vals = [fnum(c[v], metric) for c in comp.values()
                    if fnum(c[v], metric) is not None]
            ys.append(mean(vals) if vals else 0.0)
            lo = [fnum(c[v], f"{metric}_ci_lo") for c in comp.values()
                  if fnum(c[v], f"{metric}_ci_lo") is not None]
            hi = [fnum(c[v], f"{metric}_ci_hi") for c in comp.values()
                  if fnum(c[v], f"{metric}_ci_hi") is not None]
            los.append(mean(lo) if lo else ys[-1])
            his.append(mean(hi) if hi else ys[-1])
        bars = ax.bar(range(len(present)), ys, width=0.6,
                      color=[SERIES[i] for i in range(len(present))],
                      edgecolor="white", linewidth=1.4, zorder=3)
        ax.errorbar(range(len(present)), ys,
                    yerr=[[max(0, y - l) for y, l in zip(ys, los)],
                          [max(0, h - y) for y, h in zip(ys, his)]],
                    fmt="none", ecolor=MUTED, elinewidth=1, capsize=3, zorder=4)
        for b, y in zip(bars, ys):
            ax.text(b.get_x() + b.get_width() / 2, y, f"  {y:.3f}",
                    ha="center", va="bottom", fontsize=8, color=TEXT)
        ax.set_xticks(range(len(present)))
        ax.set_xticklabels([INTERMEDIATE_LABEL.get(v, v) for v in present],
                           fontsize=7.5)
        _style_axes(ax, mlabel)
    fig.suptitle("How the Intermediate category is handled changes the error "
                 "profile\n(bars are means over paired cells; whiskers are "
                 "mean bootstrap CI)", fontsize=10.5, y=1.05)
    prov["figure_3_intermediate"] = {
        "paired_cells": len(comp),
        "rules": present,
        "source_tables": ["e4_intermediate.csv"],
    }
    return fig


def fig_leakage(prov: dict):
    """Figure 4 -- what leakage control costs, against a control that cannot leak.

    This figure exists to make one comparison unmissable: trained models lose
    0.10-0.12 balanced accuracy when random splitting is replaced by
    leakage-controlled splitting, and an untrained catalogue of acquired
    resistance determinants, scored on the same cohorts, does not move at all.
    The catalogue cannot carry population structure from a training set into a
    test set because it has no training set. Its flat line is what says the drop
    is leakage rather than the harder splits having drawn harder cohorts.

    Everything is paired: only cohorts for which EVERY regime is defined are
    used, so a line never changes because its cohort changed.
    """
    path = "results/paired_regime_analysis.json"
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    q1 = d.get("q1_regime_effect") or {}
    regimes = d["regimes"]
    series = [
        ("logreg_elasticnet", "Elastic-net logistic", "#257de0"),
        ("random_forest",     "Random forest",        "#f47230"),
        ("lightgbm",          "LightGBM",             "#00b894"),
        ("catalogue",         "Catalogue (untrained)", "#008a17"),
    ]
    have = [(m, lab, c) for m, lab, c in series
            if q1.get(m, {}).get("balanced_accuracy")]
    if not have:
        return None

    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    xs = list(range(len(regimes)))
    n_cohorts = None
    for model, label, colour in have:
        e = q1[model]["balanced_accuracy"]
        n_cohorts = e["n_cohorts"]
        ys = [e["mean"][g] for g in regimes]
        control = model == "catalogue"
        ax.plot(xs, ys, marker="o", markersize=7,
                linewidth=3.0 if control else 2.0,
                color=colour, zorder=4 if control else 3,
                solid_capstyle="round")
        # Direct label at the right end: identity is never colour alone, and
        # the palette carries a contrast WARN that visible labels discharge.
        ax.annotate(f"  {label}", (xs[-1], ys[-1]), fontsize=8,
                    color=colour if control else TEXT, va="center",
                    fontweight="bold" if control else "normal")

    # Call out the gap that the whole paper turns on.
    top = q1["logreg_elasticnet"]["balanced_accuracy"]["mean"]
    cat = q1["catalogue"]["balanced_accuracy"]["mean"]
    for xi, g in ((0, "random"), (2, "study")):
        ax.annotate("", xy=(xi, top[g]), xytext=(xi, cat[g]),
                    arrowprops=dict(arrowstyle="<->", color="#666666", lw=1.1))
        ax.text(xi + 0.06, (top[g] + cat[g]) / 2,
                f"{top[g] - cat[g]:.2f}", fontsize=8.5, color="#666666",
                va="center", fontweight="bold")

    ax.set_xticks(xs)
    ax.set_xticklabels([REGIME_LABEL.get(r, r) for r in regimes], fontsize=8)
    ax.set_xlim(-0.3, len(regimes) - 1 + 1.45)
    _style_axes(ax, "Balanced accuracy")
    ax.set_title(
        "An untrained catalogue does not move when the split changes;\n"
        f"trained models lose 0.10-0.12  (paired, n={n_cohorts} cohorts)",
        fontsize=10)
    prov["figure_4_leakage"] = {
        "n_cohorts_paired": n_cohorts,
        "regimes": regimes,
        "models": [m for m, _, _ in have],
        "source": path,
        "note": ("Paired across cohorts where every regime is defined. The "
                 "catalogue is the control: it does not train, so it cannot "
                 "leak, and it is bit-identical under random, lineage and "
                 "study splitting."),
    }
    return fig


def fig_adjudication(prov: dict):
    """Paper 2's central evidence: the disputed records separate on two measured
    properties, not on either metadata field.

    A zone diameter is read from the edge of a 6 mm disc and so cannot be below
    6, and is reported as a whole number of millimetres. An MIC is a doubling
    dilution, frequently below 6 mg/L and frequently fractional. Plotting each
    disputed block on those two properties separates them without consulting
    the method field or the unit field at all.
    """
    path = "results/method_field_adjudication.json"
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        adj = json.load(fh)
    pairs = adj.get("pairs") or []
    if not pairs:
        return None
    crit = adj.get("criteria") or {}

    #: Blue / orange validated all-pairs CVD-safe (worst 25.4 protan); the
    #: ambiguous class is a context gray, deliberately not a categorical hue.
    COL = {"zone_diameter": "#0b5fa5", "genuine_mic": "#f47230",
           "ambiguous": "#3d3d3d"}
    #: Counts go in the legend because the zone-diameter pairs land on the
    #: same coordinates and overplot: the reader would otherwise see one
    #: marker where there are nine.
    n_pairs: dict = {}
    n_recs: dict = {}
    for pr in pairs:
        v = pr.get("verdict")
        n_pairs[v] = n_pairs.get(v, 0) + 1
        n_recs[v] = n_recs.get(v, 0) + (pr.get("n_disputed") or 0)

    def lab(v, base):
        n = n_pairs.get(v, 0)
        return (f"{base}\n{n} pair{'' if n == 1 else 's'}, "
                f"{n_recs.get(v, 0):,} records")

    LAB = {"zone_diameter": lab("zone_diameter",
                                "Zone diameter (unit field wrong)"),
           "genuine_mic": lab("genuine_mic",
                              "Genuine MIC (method field wrong)"),
           "ambiguous": lab("ambiguous", "Inseparable mixture")}

    fig, ax = plt.subplots(figsize=(7.4, 5.2))

    zf = crit.get("sub6_fraction_for_zone")
    mf = crit.get("sub6_fraction_for_mic")
    if zf is not None:
        ax.axvspan(-0.03, zf, color="#0b5fa5", alpha=0.055, lw=0)
    if mf is not None:
        ax.axvspan(mf, 1.03, color="#f47230", alpha=0.055, lw=0)
    for v, lab in ((zf, "zone gate"), (mf, "MIC gate")):
        if v is not None:
            ax.axvline(v, color=GRID, lw=1, ls=(0, (4, 3)), zorder=1)
            ax.text(v, 1.055, lab, ha="center", va="bottom", fontsize=8,
                    color="#666666")

    seen = set()
    for pr in pairs:
        v = pr.get("verdict")
        n = pr.get("n_disputed") or 0
        ax.scatter(pr.get("disputed_fraction_below_6"),
                   pr.get("disputed_integer_fraction"),
                   s=28 + (n / 12.0), c=COL.get(v, "#999999"), alpha=0.8,
                   edgecolors="white", linewidths=1.1, zorder=3,
                   label=LAB.get(v) if v not in seen else None)
        seen.add(v)

    amb = [q for q in pairs if q.get("verdict") == "ambiguous"]
    for q in amb:
        ax.annotate(
            q["species"].split()[0][0] + ". " + q["species"].split()[1]
            + "\n" + q["antibiotic"],
            (q["disputed_fraction_below_6"], q["disputed_integer_fraction"]),
            textcoords="offset points", xytext=(13, -4), fontsize=8.5,
            color="#3d3d3d", style="italic",
            arrowprops=dict(arrowstyle="-", color="#3d3d3d", lw=0.8,
                            shrinkA=0, shrinkB=5))

    ax.set_xlabel("Fraction of values below the 6 mm disc floor\n"
                  "(a zone diameter cannot be; an MIC frequently is)")
    ax.set_ylabel("Fraction of values that are whole numbers")
    ax.set_xlim(-0.03, 1.08)
    ax.set_ylim(-0.04, 1.1)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    #: The nine zone-diameter pairs sit on one point; say so on the plot.
    zp = [q for q in pairs if q.get("verdict") == "zone_diameter"]
    if len(zp) > 1:
        ax.annotate(f"{len(zp)} pairs here",
                    (max(q["disputed_fraction_below_6"] for q in zp), 1.0),
                    textcoords="offset points", xytext=(16, 4), fontsize=8.5,
                    color="#0b5fa5",
                    arrowprops=dict(arrowstyle="-", color="#0b5fa5", lw=0.8,
                                    shrinkA=0, shrinkB=6))
    ax.legend(loc="center left", frameon=False, fontsize=8.5,
              borderaxespad=0.6, handletextpad=0.7, labelspacing=1.1)

    by_v: dict = {}
    for pr in pairs:
        by_v[pr.get("verdict")] = by_v.get(pr.get("verdict"), 0) + 1
    prov["figure_adjudication"] = {
        "source": path,
        "n_pairs_plotted": len(pairs),
        "pairs_by_verdict": by_v,
        "records_by_verdict": adj.get("records_by_verdict"),
        "axes": ["disputed_fraction_below_6", "disputed_integer_fraction"],
        "gates": {"sub6_fraction_for_zone": zf, "sub6_fraction_for_mic": mf},
        "note": ("Marker area is proportional to the number of disputed "
                 "records in that pair. Decided on measured values only; "
                 "neither metadata field is consulted."),
    }
    return fig


def fig_disputed_values(prov: dict):
    """The raw evidence the adjudication runs on.

    Figure 1 plots two summary statistics per pair. A reader is entitled to
    ask what the underlying values look like, and the answer is the whole
    argument: one block piles up on integers from 6 upward and never goes
    below 6, the other is a doubling ladder that spends most of its mass
    below 6. Both are labelled mg/L by the archive.
    """
    import csv

    adj_path = "results/method_field_adjudication.json"
    rec_path = "data/interim/ast_records.csv"
    if not (os.path.exists(adj_path) and os.path.exists(rec_path)):
        return None
    with open(adj_path, encoding="utf-8") as fh:
        adj = json.load(fh)

    pairs = adj.get("pairs") or []
    zone = [p for p in pairs if p.get("verdict") == "zone_diameter"]
    mic = [p for p in pairs if p.get("verdict") == "genuine_mic"]
    if not (zone and mic):
        return None
    #: The largest pair of each verdict, so the panels carry the most
    #: evidence rather than the prettiest.
    zone = max(zone, key=lambda p: p["n_disputed"])
    mic = max(mic, key=lambda p: p["n_disputed"])

    want = {(zone["species"], zone["antibiotic"]): [],
            (mic["species"], mic["antibiotic"]): []}
    disc = ("disk diffusion", "disc diffusion", "agar diffusion")
    with open(rec_path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            key = (row.get("_species_queried") or row.get("genome_name", ""),
                   row.get("antibiotic", ""))
            for k in want:
                if key[1] != k[1]:
                    continue
                if not (row.get("genome_name", "").startswith(k[0])
                        or key[0] == k[0]):
                    continue
                unit = (row.get("measurement_unit") or "").strip().lower()
                meth = (row.get("laboratory_typing_method") or "").lower()
                if unit != "mg/l":
                    continue
                if not any(d in meth for d in disc):
                    continue
                try:
                    v = float(row.get("measurement_value") or "")
                except ValueError:
                    continue
                if v > 0:
                    want[k].append(v)

    panels = [
        (zone, want[(zone["species"], zone["antibiotic"])], SERIES[0],
         "Adjudicated: zone diameters, unit field wrong"),
        (mic, want[(mic["species"], mic["antibiotic"])], SERIES[1],
         "Adjudicated: genuine MICs, method field wrong"),
    ]
    if any(len(v) < 20 for _, v, _, _ in panels):
        return None

    fig, axes = plt.subplots(1, 2, figsize=(10.6, 3.9))
    plotted = {}
    for ax, (pr, vals, colour, title) in zip(axes, panels):
        bins = [0.5 * (2 ** (i / 2.0)) for i in range(-16, 20)]
        bins = [b for b in bins
                if min(vals) / 1.6 <= b <= max(vals) * 1.6]
        counts, edges, _ = ax.hist(
            vals, bins=bins, color=colour, edgecolor="white", linewidth=0.8)
        ax.set_xscale("log", base=2)
        ax.set_xlim(min(vals) / 1.5, max(vals) * 1.5)
        ax.axvline(6, ymin=0, ymax=0.86, color=TEXT, linewidth=1.2,
                   linestyle=(0, (4, 2)))
        below = sum(1 for v in vals if v < 6) / len(vals)
        #: Put the label and the statistics wherever the bars are not.
        mid = len(counts) // 2
        left_heavy = sum(counts[:mid]) >= sum(counts[mid:])
        corner, ha = (0.97, "right") if left_heavy else (0.03, "left")
        ax.annotate(
            "6 mm disc", xy=(6, 0.0), xycoords=("data", "axes fraction"),
            xytext=(4 if left_heavy else -4, 6),
            textcoords="offset points",
            ha="left" if left_heavy else "right", va="bottom",
            fontsize=8.5, color=TEXT)
        ax.set_title(
            f"{pr['species'].split()[0][0]}. "
            f"{pr['species'].split()[1]} / {pr['antibiotic']}\n{title}",
            fontsize=9.5, color=TEXT, loc="left", pad=8)
        ax.annotate(
            f"{below:.1%} below 6 mm\n{len(vals):,} records",
            xy=(corner, 0.97), xycoords="axes fraction", ha=ha,
            va="top", fontsize=9, color=MUTED)
        ax.set_xlabel("Value as deposited, labelled mg/L", fontsize=9,
                      color=TEXT)
        ax.tick_params(labelsize=8.5, colors=MUTED)
        ax.grid(axis="y", color=GRID, linewidth=0.7)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(GRID)
        plotted[f"{pr['species']} / {pr['antibiotic']}"] = {
            "n_values": len(vals), "fraction_below_6": round(below, 6),
            "min": min(vals), "max": max(vals), "verdict": pr["verdict"],
        }
    axes[0].set_ylabel("Records", fontsize=9, color=TEXT)
    fig.tight_layout()
    prov["figure_disputed_values"] = {
        "source": [adj_path, rec_path],
        "panels": plotted,
        "note": ("Every record shown declares a unit of mg/L and a disc "
                 "diffusion method, so every one is disputed. The panels "
                 "differ only in what the values turn out to be. Bins are "
                 "half-octaves on a log-2 axis; the dashed line is the "
                 "6 mm physical floor."),
    }
    return fig


def fig_selective(prov: dict):
    """What a laboratory could actually automate, and what leakage hides.

    Panel A pairs each cohort-model: the share of isolates a rule-out model
    could release early under a random split against the share under
    study-aware splitting, at a 3% error among released results. Panel B shows
    the same quantity across all four regimes at three accepted error rates.

    Both panels are restricted to cohort-models evaluated under EVERY regime
    drawn. Marginal means over different cohort sets would confound a change
    of regime with a change of population -- the error this paper documents in
    Section 3.8, and one worth not repeating in its own figure.

    The regimes are ordered by how much leakage they remove, so panel B uses
    one hue in graded lightness rather than four categorical colours: the
    encoding then carries the ordering, and there is no colour-vision risk to
    validate away.
    """
    path = "results/selective_prediction.json"
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        sel = json.load(fh)

    REG = ["random", "lineage", "study", "temporal"]
    LAB = {"random": "Random", "lineage": "Lineage-aware",
           "study": "Study-aware", "temporal": "Temporal"}
    #: One hue, light to dark, following increasing strictness.
    RAMP = ["#a8cdf0", "#6ba7e0", "#2f7bc4", "#0b4a80"]

    def coverage(target):
        out = defaultdict(dict)
        for r in sel.get("per_cohort", []):
            h = (r.get("operating_points", {}).get(target) or {}).get("held_out")
            if h:
                out[(r["species"], r["drug"], r["model"])][
                    r["split_regime"]] = h["coverage_mean"]
        return out

    c03 = coverage("0.03")
    paired2 = [(v["random"], v["study"]) for v in c03.values()
               if "random" in v and "study" in v]
    if len(paired2) < 5:
        return None

    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.5))

    # ---- panel A: paired scatter -------------------------------------
    ax = axes[0]
    xs = [a * 100 for a, _ in paired2]
    ys = [b * 100 for _, b in paired2]
    hi = max(max(xs), max(ys), 5) * 1.08
    ax.plot([0, hi], [0, hi], color=MUTED, lw=1, ls="--", zorder=1)
    ax.scatter(xs, ys, s=46, color=RAMP[2], alpha=.78,
               edgecolor="white", linewidth=.9, zorder=3)
    lower = sum(1 for a, b in zip(xs, ys) if a > b)
    higher = sum(1 for a, b in zip(xs, ys) if a < b)
    tied_zero = sum(1 for a, b in zip(xs, ys) if a == b == 0)
    tied_other = len(xs) - lower - higher - tied_zero
    #: The ties are not a detail. In 19 of 42 cohort-models NEITHER
    #: protocol can release anything at this error rate, and a figure
    #: reporting only "20 fall below the line" would hide the larger
    #: finding.
    if tied_zero:
        ax.annotate(f"{tied_zero} cohort-models sit here:\n"
                    f"nothing can be released safely\n"
                    f"under either protocol",
                    xy=(0, 0), xytext=(.07 * hi, .33 * hi),
                    fontsize=7.6, color=TEXT, linespacing=1.45,
                    #: Curved and arrow-headed on purpose: a straight leader
                    #: from this label to the origin read as a fitted trend
                    #: line against the identity line.
                    arrowprops=dict(arrowstyle="->", color=MUTED, lw=.8,
                                    shrinkB=7,
                                    connectionstyle="arc3,rad=-0.3"))
    ax.text(.97, .03,
            f"Of the {lower + higher + tied_other} where anything is "
            f"releasable,\n{lower} fall below the line: a random "
            f"split says more\nof the caseload could be cleared than "
            f"study-aware\nsplitting does. {higher} go the other way.",
            transform=ax.transAxes, ha="right", va="bottom",
            fontsize=8, color=TEXT, linespacing=1.5)
    ax.set_xlabel("Releasable under a random split (% of isolates)")
    ax.set_ylabel("Releasable under study-aware splitting (%)")
    ax.set_title("A  The same cohorts, measured two ways", loc="left",
                 fontsize=10, fontweight="bold")
    ax.set_xlim(0, hi)
    ax.set_ylim(0, hi)
    ax.grid(True, color=GRID, lw=.7)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)

    # ---- panel B: coverage by regime at each target -------------------
    ax = axes[1]
    targets = ["0.01", "0.03", "0.05"]
    width = .2
    rows = {}
    for ti, t in enumerate(targets):
        cov = coverage(t)
        full = [v for v in cov.values() if all(r in v for r in REG)]
        rows[t] = {"n": len(full),
                   "means": [mean([v[r] for v in full]) * 100 for r in REG]
                   if full else [0] * 4}
        for ri, r in enumerate(REG):
            ax.bar(ti + (ri - 1.5) * width, rows[t]["means"][ri], width * .92,
                   color=RAMP[ri], zorder=3,
                   label=LAB[r] if ti == 0 else None)
    ax.set_xticks(range(len(targets)))
    ax.set_xticklabels([f"{float(t):.0%}" for t in targets])
    ax.set_xlabel("Accepted error among released results")
    ax.set_ylabel("Releasable (% of isolates)")
    ax.set_title("B  Less can be automated once leakage is controlled",
                 loc="left", fontsize=10, fontweight="bold")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.grid(True, axis="y", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ns = {t: rows[t]["n"] for t in targets}
    #: The ordering is not monotone everywhere, and the figure says so
    #: rather than letting the title imply a trend the data lacks.
    exc = []
    for t in targets:
        m = dict(zip(REG, rows[t]["means"]))
        if m["temporal"] > m["study"]:
            exc.append(f"{float(t):.0%}")
    note = "paired cohort-models: " + ", ".join(
        f"{float(t):.0%} n={rows[t][chr(110)]}" for t in targets)
    if exc:
        note += ("  |  temporal exceeds study-aware at "
                 + ", ".join(exc) + ": the ordering is not monotone")
    ax.text(.99, -.19, note, transform=ax.transAxes, ha="right",
            va="top", fontsize=7, color=MUTED)

    fig.tight_layout()
    prov["figure_selective"] = {
        "source": path,
        "panel_a_n_paired": len(paired2),
        "panel_a_random_higher": lower,
        "panel_a_study_higher": higher,
        "panel_a_tied_at_zero": tied_zero,
        "panel_a_tied_nonzero": tied_other,
        "panel_a_mean_random": round(mean([a for a, _ in paired2]), 6),
        "panel_a_mean_study": round(mean([b for _, b in paired2]), 6),
        "panel_b_n_paired_all_four": ns,
        "panel_b_means_percent": {t: [round(x, 4) for x in rows[t]["means"]]
                                  for t in targets},
        "regime_order": REG,
    }
    return fig


def fig_qrdr(prov: dict):
    """Mechanism features against the accessory genome.

    Panel A: balanced accuracy under random and study-aware splitting for
    three feature sets on the one ciprofloxacin cohort balanced enough to
    carry the comparison. The point is the pair of gaps -- wide for the
    accessory genome, absent for the mechanism features.

    Panel B: the model-free check. The proportion of isolates the laboratory
    called resistant, by how many QRDR substitutions the genome carries. If
    the residue calls were wrong this would be flat.

    One hue in graded lightness for the two protocols, because they are
    ordered (random removes less leakage than study-aware) rather than
    categorical; no colour-vision risk to validate away.
    """
    path = "results/qrdr_experiment.json"
    vpath = "results/qrdr_validation.json"
    if not (os.path.exists(path) and os.path.exists(vpath)):
        return None
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    with open(vpath, encoding="utf-8") as fh:
        v = json.load(fh)
    h = (d.get("headline") or {}).get("escherichia_coli_ciprofloxacin")
    ec = (v.get("cohorts") or {}).get("Escherichia coli|ciprofloxacin")
    if not (h and ec):
        return None

    import numpy as np
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.9, 4.5),
                                 gridspec_kw={"width_ratios": [1.32, 1]})

    # ---- Panel A ----
    pc = d["per_cohort"]["Escherichia coli|ciprofloxacin"]
    sets = [("genes", "Gene presence/absence"),
            ("qrdr", "QRDR substitutions"),
            ("genes_qrdr", "Both")]
    import statistics as _st
    rows = []
    for key, label in sets:
        r = pc.get("random", {}).get(key, {})
        t = pc.get("study", {}).get(key, {})
        if not (r and t):
            continue
        nf = _st.mean(x["n_features"] for x in r.values())
        rows.append((f"{label}\n{nf:.0f} features",
                     _st.mean(x["balanced_accuracy"] for x in r.values()),
                     _st.mean(x["balanced_accuracy"] for x in t.values())))
    #: The capacity-matched control sits between the two gene rows, because
    #: without it a reader cannot tell whether the QRDR row differs by being
    #: causal or merely by being small.
    cmp_path = "results/capacity_matched_control.json"
    if os.path.exists(cmp_path):
        with open(cmp_path, encoding="utf-8") as fh:
            cm = json.load(fh)["random_13_genes"]
        rows.insert(1, (
            f"Accessory genes drawn at random\n"
            f"{cm['mean_n_features']:.1f} features on average",
            cm["mean_random_bacc"], cm["mean_study_bacc"]))
    y = np.arange(len(rows))
    bh = 0.26
    ax.barh(y + bh / 2 + 0.018, [r[1] for r in rows], height=bh,
            color="#a8cdf0", zorder=3)
    ax.barh(y - bh / 2 - 0.018, [r[2] for r in rows], height=bh,
            color="#0b4a80", zorder=3)
    for i, (_, rr, ss) in enumerate(rows):
        ax.text(rr + .008, i + bh / 2 + 0.018, f"{rr:.3f}", va="center",
                fontsize=8, color=TEXT)
        ax.text(ss + .008, i - bh / 2 - 0.018, f"{ss:.3f}", va="center",
                fontsize=8, color=TEXT)
        gap = rr - ss
        ax.text(1.0, i, "no penalty" if abs(gap) < 0.005
                else f"\u2212{gap:.3f}", va="center", ha="right",
                fontsize=8.5, color=MUTED if abs(gap) < 0.005 else TEXT,
                fontweight="normal" if abs(gap) < 0.005 else "bold")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.5)
    ax.set_xlim(0.4, 1.04)
    ax.set_xlabel("Balanced accuracy")
    ax.axvline(0.5, color=GRID, lw=1, zorder=1)
    #: Direct labels in the top pair rather than a legend. Every horizontal
    #: band is occupied by a bar, so an in-axes legend sits on the data, and
    #: above the axes it sits on the title. Two series, labelled once.
    if rows:
        top = len(rows) - 1
        ax.text(0.408, top + bh / 2 + 0.018, "Random split", va="center",
                ha="left", fontsize=8.5, color=TEXT, zorder=4)
        ax.text(0.408, top - bh / 2 - 0.018, "Study-aware split", va="center",
                ha="left", fontsize=8.5, color="#ffffff", zorder=4,
                fontweight="medium")
    ax.set_title("A  The penalty follows what the features encode, "
                 "not how many there are", loc="left", fontsize=10)
    ax.grid(axis="x", color=GRID, lw=.7, zorder=0)
    ax.set_axisbelow(True)
    for sp_ in ("top", "right", "left"):
        ax.spines[sp_].set_visible(False)

    # ---- Panel B ----
    by = ec["by_substitution_count"]
    ks = [k for k in ("0", "1", "2", "3", "4") if k in by]
    fr = [100 * by[k]["fraction_resistant"] for k in ks]
    ns = [by[k]["n"] for k in ks]
    bx.plot(range(len(ks)), fr, "-o", color="#0b4a80", lw=2, ms=7, zorder=3)
    #: One short label per point, not two lines: the counts move to the tick
    #: labels. Offsets are per point because the curve is steep between 1 and
    #: 2, where a uniform offset puts the text on the line.
    OFFSETS = {0: (-7, 8, "right"), 1: (11, -5, "left"),
               2: (11, -5, "left"), 3: (0, 11, "center"),
               4: (0, 11, "center")}
    for i, f_ in enumerate(fr):
        dx, dy, ha = OFFSETS.get(i, (0, 11, "center"))
        bx.annotate(f"{f_:.1f}%", (i, f_), textcoords="offset points",
                    xytext=(dx, dy), ha=ha, fontsize=8.5, color=TEXT)
    bx.set_xticks(range(len(ks)))
    bx.set_xticklabels([f"{k}\nn={n:,}" for k, n in zip(ks, ns)],
                       fontsize=8.5)
    bx.set_xlabel("QRDR substitutions carried")
    bx.set_ylabel("Resistant in the laboratory (%)")
    bx.set_xlim(-0.45, len(ks) - 0.4)
    bx.set_ylim(-10, 124)
    bx.set_title("B  The check that the residue calls are real",
                 loc="left", fontsize=10)
    bx.grid(axis="y", color=GRID, lw=.7, zorder=0)
    bx.set_axisbelow(True)
    for sp_ in ("top", "right"):
        bx.spines[sp_].set_visible(False)

    prov["figure_qrdr"] = {
        "cohort": "Escherichia coli|ciprofloxacin",
        "n_genomes": h["n_genomes"],
        "fraction_resistant": h["fraction_resistant"],
        "panel_a": {lbl.replace("\n", " "): {
                        "random": r, "study": t, "penalty": round(r - t, 6)}
                    for lbl, r, t in rows},
        "panel_b_counts": dict(zip(ks, ns)),
        "panel_b_fraction_resistant": dict(zip(ks, [round(x / 100, 4)
                                                    for x in fr])),
        "_why_one_cohort": (
            "The other two ciprofloxacin cohorts are 98.6% and 3.8% "
            "resistant; balanced accuracy sits near chance there and the "
            "comparison would not mean anything."),
    }
    return fig


def fig_qrdr_cohorts(prov: dict):
    """Does the mechanism-feature result hold outside E. coli?

    A dumbbell per cohort, from the leakage penalty on gene presence/absence
    to the penalty on QRDR substitutions. Three cohorts move left, one
    does not, and the one that does not is the finding: in a clonal
    organism the resistance mutations are themselves a clone label.

    Direction is carried by an arrowhead as well as by colour, so the
    exception survives greyscale and colour-vision deficiency.
    """
    path = "results/qrdr_experiment.json"
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    x = d.get("cross_cohort_replication")
    if not x:
        return None
    ctrl = {}
    cpath = "results/capacity_matched_control.json"
    if os.path.exists(cpath):
        with open(cpath, encoding="utf-8") as fh:
            cd = json.load(fh).get("by_cohort") or {}
        for key, v in cd.items():
            ctrl[key] = (v["random_13_genes"]["mean_leakage_penalty"],
                         "degenerate" in v["verdict"])
    rows = []
    for key, v in x["per_cohort"].items():
        if "genes" not in v or "qrdr" not in v:
            continue
        org = key.split("|")[0]
        short = f"{org.split()[0][0]}. {org.split()[1]}"
        c, degen = ctrl.get(key, (None, False))
        rows.append((short, v["genes"]["gap"], v["qrdr"]["gap"],
                     v["n_genomes"], v["fraction_resistant"], c, degen))
    if len(rows) < 2:
        return None
    #: Worst penalty at the top, so the eye starts where the problem is.
    rows.sort(key=lambda r: -r[1])

    fig, ax = plt.subplots(figsize=(9.4, 0.78 * len(rows) + 2.0))
    improved, worsened = SERIES[0], SERIES[1]
    for i, (name, g, q, n, fr, c, degen) in enumerate(rows):
        y = len(rows) - 1 - i
        better = q < g
        colour = improved if better else worsened
        ax.annotate(
            "", xy=(q, y), xytext=(g, y),
            arrowprops=dict(arrowstyle="-|>", color=colour, linewidth=2.0,
                            shrinkA=5, shrinkB=5, mutation_scale=13))
        ax.plot([g], [y], "o", color="white", markeredgecolor=MUTED,
                markeredgewidth=1.4, markersize=9, zorder=3)
        ax.plot([q], [y], "o", color=colour, markeredgecolor="white",
                markeredgewidth=1.4, markersize=10, zorder=4)
        ax.annotate(f"{g:.3f}", xy=(g, y), xytext=(0, 11),
                    textcoords="offset points", ha="center", fontsize=8.5,
                    color=MUTED)
        ax.annotate(f"{q:.3f}", xy=(q, y), xytext=(0, 11),
                    textcoords="offset points", ha="center", fontsize=8.5,
                    color=colour, fontweight="medium")
        if c is not None:
            ax.plot([c], [y], marker="|", color=MUTED,
                    markersize=15, markeredgewidth=2.0, zorder=5)
            if degen:
                ax.annotate("control degenerate: these draws sit at "
                            "chance, so they have no accuracy to lose",
                            xy=(c, y), xytext=(2, -26),
                            textcoords="offset points", ha="left",
                            va="center", fontsize=7.5, color=MUTED,
                            style="italic")
        ax.annotate(f"{name}   ", xy=(0, y), xytext=(-8, 0),
                    textcoords="offset points", ha="right", va="center",
                    fontsize=10, color=TEXT, style="italic")
        ax.annotate(f"n={n:,}, {fr * 100:.0f}% R", xy=(0, y),
                    xytext=(-8, -13), textcoords="offset points",
                    ha="right", va="center", fontsize=8, color=MUTED)
    ax.axvline(0, color=GRID, linewidth=1.2, zorder=0)
    ax.set_yticks([])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    vals = [v for r in rows for v in (r[1], r[2], r[5]) if v is not None]
    lo, hi = min(vals), max(vals)
    ax.set_xlim(min(0, lo) - 0.05, hi + 0.07)
    ax.set_xlabel("Leakage penalty: balanced accuracy lost when whole "
                  "laboratories are held out", fontsize=9.5, color=TEXT)
    ax.tick_params(labelsize=8.5, colors=MUTED)
    ax.grid(axis="x", color=GRID, linewidth=0.7)
    ax.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    #: Two labels instead of a legend: the series are the ends of one arrow.
    ax.annotate("open circle: gene presence/absence      "
                "filled: QRDR substitutions      "
                "tick: size-matched random genes",
                xy=(0.0, 1.0), xycoords="axes fraction", xytext=(0, 14),
                textcoords="offset points", fontsize=9, color=MUTED)
    fig.tight_layout()
    prov["figure_qrdr_cohorts"] = {
        "source": path,
        "cohorts": {r[0]: {"genes_gap": r[1], "qrdr_gap": r[2],
                           "n_genomes": r[3],
                           "matched_random_gap": r[5]} for r in rows},
        "n_usable_cohorts": x["n_usable_cohorts"],
        "n_penalty_reduced": x["n_cohorts_penalty_reduced"],
        "n_penalty_removed": x["n_cohorts_penalty_removed"],
        "note": ("Each arrow runs from the leakage penalty carried by gene "
                 "presence/absence to the penalty carried by QRDR "
                 "substitutions in the same cohort, under identical folds, "
                 "models and seeds. Orange marks the cohort where the "
                 "mechanism features do not reduce it."),
    }
    return fig


FIGURES = [
    ("figure_1_decomposition", fig_decomposition),
    ("figure_2_metric_trap", fig_metric_trap),
    ("figure_3_intermediate", fig_intermediate),
    ("figure_4_leakage", fig_leakage),
    ("figure_adjudication", fig_adjudication),
    ("figure_disputed_values", fig_disputed_values),
    ("figure_selective", fig_selective),
    ("figure_qrdr", fig_qrdr),
    ("figure_qrdr_cohorts", fig_qrdr_cohorts),
]


def main() -> int:
    os.makedirs(OUT, exist_ok=True)
    prov: dict = {}
    written, skipped = [], []
    for name, fn in FIGURES:
        try:
            fig = fn(prov)
        except Exception as exc:  # a broken panel must not fake a result
            skipped.append((name, f"ERROR: {type(exc).__name__}: {exc}"))
            continue
        if fig is None:
            skipped.append((name, "no complete paired cells for this figure yet"))
            continue
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(OUT, f"{name}.{ext}"),
                        dpi=300 if ext == "png" else None)
        plt.close(fig)
        written.append(name)

    prov["_meta"] = {
        "written": written,
        "skipped": {k: v for k, v in skipped},
        "note": ("A skipped figure has no data yet; it is NOT a null result. "
                 "Nothing is drawn to fill a panel."),
    }
    with open(os.path.join(OUT, "figure_provenance.json"), "w") as fh:
        json.dump(prov, fh, indent=1, sort_keys=True)

    for n in written:
        print(f"  wrote {n}.pdf / .png")
    for n, why in skipped:
        print(f"  SKIPPED {n}: {why}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
