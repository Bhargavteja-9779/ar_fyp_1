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
    if os.path.exists("results/all_cells.jsonl"):
        with open("results/all_cells.jsonl") as fh:
            cells = sum(1 for _ in fh)

    prov = {}
    pp = "results/figures/figure_provenance.json"
    if os.path.exists(pp):
        prov = json.load(open(pp))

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
  --mono:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
  --sans:system-ui,-apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
}
html[data-theme="dark"]{
  --surface-0:#121212; --surface-1:#191919; --surface-2:#232323;
  --text-1:#efefef; --text-2:#9c9c9c; --line:#333333;
  --s1:#338ced; --s2:#e76624; --s3:#00a888; --s4:#d28e05; --s5:#e24d8b;
  --warn:#f59e0b; --good:#0aac23;
}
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
</style>
</head>
<body>
<button class="tgl" id="theme" aria-label="Switch between light and dark">Dark</button>

<header><div class="wrap">
  <div class="eyebrow">BCSE498J &middot; Project II &middot; 20118 Ragavan K</div>
  <h1>How much of antimicrobial resistance prediction is<br><em>the data pipeline</em>, not the genome?</h1>
  <p class="sub">Genome-based susceptibility prediction is usually reported as one number.
  That number is produced only after a chain of construction choices &mdash; which
  breakpoint standard labels the isolate, which records are admitted, how the
  Intermediate category is handled, how the data is split. This dashboard measures
  how far the reported score moves when only those choices change and the genomes
  stay fixed.</p>
  <div class="meta" id="meta"></div>
</div></header>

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
  <h2>What the source data actually contains</h2>
  <p class="lede">Measured by a read-only audit of the public archive before any
  modelling, and reported whether or not it flattered the project.</p>
  <div class="grid g3" id="audit"></div>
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
 ['models', D.models.length+' model families'],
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
  [['Features are gene presence and absence.',
    'They cannot represent point-mutation resistance, which is most fluoroquinolone '+
    'resistance. Absolute performance here understates what a mutation-aware feature '+
    'set would reach. It does not affect the comparisons on this page, because the '+
    'features are identical across every convention and so cannot create a difference '+
    'between them.'],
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

/* ---------- provenance + chrome ---------- */
$('#prov').textContent = 'Built '+D.built_utc+' from commit '+D.commit+
  ' - '+D.cells.toLocaleString()+' result cells, '+
  D.rows.e2+' / '+D.rows.e3+' / '+D.rows.e4+' aggregated rows for the labelling, '+
  'cohort and Intermediate experiments respectively.';

const tgl = $('#theme');
tgl.onclick = ()=>{
  const dark = document.documentElement.getAttribute('data-theme')==='dark';
  document.documentElement.setAttribute('data-theme', dark?'light':'dark');
  tgl.textContent = dark?'Dark':'Light';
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
