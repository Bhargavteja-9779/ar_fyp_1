#!/usr/bin/env python3
"""
ResistNet -- Phase A table generator.

Turns the raw timeline JSON produced by scripts/journal_timeline_audit.py and
scripts/epmc_timeline_audit.py into the machine-generated evidence tables used
by journal_selection/journal_comparison.md.

No number in journal_comparison.md is typed by hand: all timeline figures come
from these CSVs.

Usage:
    python3 scripts/make_journal_tables.py \
        --pubmed journal_selection/evidence/pubmed_timelines.json \
        [--epmc journal_selection/evidence/epmc_timelines.json] \
        --out journal_selection/evidence/
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

COLS = ["journal", "publisher", "source", "n", "median_days", "mean_days", "q1_days",
        "q3_days", "min_days", "max_days", "pct_le_45d", "pct_le_72d", "pct_le_120d"]


def rows_from(path: Path, source_label: str, pub_lookup: dict[str, str]) -> list[dict]:
    doc = json.loads(path.read_text())
    out = []
    for res in doc["results"]:
        st = res.get("submission_to_acceptance")
        name = res["journal"]
        row = {"journal": name,
               "publisher": res.get("publisher") or pub_lookup.get(name, ""),
               "source": source_label}
        if st:
            row.update({"n": st["n"], "median_days": st["median"], "mean_days": st["mean"],
                        "q1_days": st["q1"], "q3_days": st["q3"], "min_days": st["min"],
                        "max_days": st["max"], "pct_le_45d": st["pct_le_45"],
                        "pct_le_72d": st["pct_le_72"],
                        "pct_le_120d": st.get("pct_le_120", "")})
        else:
            err = res.get("error")
            row.update({k: "" for k in COLS if k not in row})
            row["n"] = 0
            row["median_days"] = "NO_DATA" if not err else "ERROR"
        out.append(row)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pubmed", required=True)
    ap.add_argument("--epmc")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    outdir = Path(a.out)
    outdir.mkdir(parents=True, exist_ok=True)

    pub_lookup: dict[str, str] = {}
    rows = rows_from(Path(a.pubmed), "PubMed History dates", pub_lookup)
    for r in rows:
        pub_lookup[r["journal"]] = r["publisher"]
    if a.epmc and Path(a.epmc).exists():
        rows += rows_from(Path(a.epmc), "PMC JATS history + PubMed pubtype join (PARTIAL)",
                          pub_lookup)

    csv_path = outdir / "submission_to_acceptance.csv"
    with csv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLS})

    # Markdown table, sorted by median (measured journals first)
    measured = [r for r in rows if isinstance(r.get("median_days"), (int, float))]
    unmeasured = [r for r in rows if not isinstance(r.get("median_days"), (int, float))]
    measured.sort(key=lambda r: r["median_days"])

    lines = [
        "| Journal | Publisher | n | Median sub→acc (d) | IQR (d) | % ≤45d | % ≤72d | Evidence source |",
        "| --- | --- | ---: | ---: | :---: | ---: | ---: | --- |",
    ]
    for r in measured:
        lines.append(
            f"| {r['journal']} | {r['publisher']} | {r['n']} | **{r['median_days']:.0f}** | "
            f"{r['q1_days']:.0f}–{r['q3_days']:.0f} | {r['pct_le_45d']} | {r['pct_le_72d']} | {r['source']} |"
        )
    for r in unmeasured:
        lines.append(f"| {r['journal']} | {r['publisher']} | — | {r['median_days']} | — | — | — | {r['source']} |")

    (outdir / "submission_to_acceptance.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {csv_path} ({len(rows)} rows; {len(measured)} measured)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
