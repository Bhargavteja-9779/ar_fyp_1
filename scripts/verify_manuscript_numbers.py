#!/usr/bin/env python3
"""Check that numbers asserted in the manuscripts appear in generated results.

The project rule is that no number enters a manuscript unless code produced it.
This script is the mechanical half of enforcing that. It extracts every numeric
literal from each manuscript and asks whether that number appears anywhere in
the generated artefacts under results/.

WHAT THIS CAN AND CANNOT DO. A match means the number occurs in a results file;
it does not prove the manuscript uses it to mean the same thing. A miss does not
prove fabrication either -- a derived quantity such as a difference between two
reported means is legitimate and will not appear verbatim. So the output is a
WORKLIST, not a verdict: every miss has to be explained, and the explanations
belong in the review record rather than in this script's exit code.

Numbers that are not claims are filtered out: years, section and table numbers,
small integers used as counts in prose, and the project-record fields.

Usage: python3 -I scripts/verify_manuscript_numbers.py
"""
from __future__ import annotations

import glob
import json
import os
import re

MANUSCRIPTS = sorted(glob.glob("manuscripts/*/manuscript.md"))
RESULT_GLOBS = ["results/*.json", "results/*.csv", "results/tables/*.json",
                "results/tables/*.csv", "results/figures/*.json"]

NUM = re.compile(r"(?<![\w.])(\d[\d,]*(?:\.\d+)?)(?![\w])")
# Years, ordinals and structural numbers are not empirical claims.
IGNORE_EXACT = {
    "0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12",
    "15", "16", "20", "23", "100", "150", "1000",
    "2011", "2018", "2021", "2022", "2024", "2025", "2026", "2027",
    "20118", "498", "5", "36",
}


#: Numbers that are legitimately derived from a stored value rather than being
#: stored themselves. Each needs an explanation a reader can check, and each is
#: re-examined whenever the pipeline changes -- an entry here is a claim about
#: arithmetic, not a licence to assert anything.
DERIVED = {
    "0.4002": "round(0.400185, 4) -- paired_construction_effects.json, "
              "intermediate/very_major_error/lightgbm/exclude",
    "44.8":   "0.448 x 100 -- paired_regime_analysis.json, "
              "test_coverage/temporal/mean_fraction_of_cohort_tested",
    "65.1":   "(889 + 474) / 2095 x 100 -- coverage_audit.json, "
              "breakpoint_resolution_depth/by_depth",
    "28,561": "21577 + 6502 + 482 -- method_field_adjudication.json, "
              "records_by_verdict",
    "3.62":   "0.036214 x 100 -- inversion_quantification.json, "
              "groups/disputed/rate_S_called_R",
    "7.79":   "0.077919 x 100 -- inversion_quantification.json, "
              "groups/control_true_mic/rate_S_called_R",
    "75.5":   "21577 / 28561 x 100 -- method_field_adjudication.json",
    "54.4":   "0.54386 x 100 -- novelty_evidence.json, "
              "calibration_vs_published_benchmark/share_at_or_above/random",
    "42.1":   "0.421053 x 100 -- novelty_evidence.json, "
              "calibration_vs_published_benchmark/share_at_or_above/lineage",
    "15.8":   "0.157895 x 100 -- novelty_evidence.json, "
              "calibration_vs_published_benchmark/share_at_or_above/study",
    "28.4":   "0.284367 x 100 -- novelty_evidence.json, "
              "interaction_with_label_convention/"
              "paired_difference_as_fraction_of_gap",
    "0.1453": "round(0.145274, 4) -- paired_regime_analysis.json, "
              "species_clustered_sensitivity/by_model/random_forest",
    "30.9":   "0.309 x 100 -- paired_construction_effects.json, "
              "intermediate_genome_audit/resistant_denominator/"
              "merge_to_r_inflation_vs_exclude",
    "22.8":   "6502 / 28561 x 100 -- method_field_adjudication.json",
}


def load_haystack() -> str:
    parts = []
    for pattern in RESULT_GLOBS:
        for path in sorted(glob.glob(pattern)):
            try:
                with open(path, encoding="utf-8", errors="replace") as fh:
                    parts.append(fh.read())
            except OSError:
                continue
    return "\n".join(parts)


def variants(tok: str) -> list[str]:
    """A number may be written 28,960 in prose and 28960 in JSON."""
    bare = tok.replace(",", "")
    out = {tok, bare}
    if "." in bare:
        # 13.96 may be stored as 0.139638 or 13.9638
        out.add(bare.rstrip("0").rstrip("."))
    return [v for v in out if v]


def main() -> int:
    hay = load_haystack()
    if not hay:
        print("no results files found; run the pipeline first")
        return 1
    report = {}
    total_missing = 0
    for ms in MANUSCRIPTS:
        with open(ms, encoding="utf-8") as fh:
            text = fh.read()
        # Skip the project-record table and fenced code.
        text = re.sub(r"```.*?```", "", text, flags=re.S)
        #: The reference list is bibliographic metadata, not a claim about
        #: this work's data: its years, volumes, pages and DOI fragments have
        #: no business being traced to results/. Likewise the bracketed
        #: citation markers in the body, which are pointers to that list.
        #: Both were being read as untraced numeric claims once the
        #: bibliography grew, which is a false positive, not a finding.
        if "## References" in text:
            text = text[:text.index("## References")]
        text = re.sub(r"\[\d+(?:\s*,\s*\d+)*\]", "", text)
        text = re.sub(r"\bdoi:\S+", "", text, flags=re.I)
        #: The affiliation block is address metadata, not a claim about this
        #: work: a postcode has nothing to trace to. Dropped by line so that
        #: nothing else on the page is exempted by accident.
        text = "\n".join(
            ln for ln in text.split("\n")
            if not ln.lstrip().startswith(("**Affiliation:**", "Vellore,"))
            and "Vellore Institute of Technology" not in ln)
        found, missing = [], []
        for tok in sorted(set(NUM.findall(text))):
            if tok in IGNORE_EXACT:
                continue
            if any(v in hay for v in variants(tok)) or tok in DERIVED:
                found.append(tok)
            else:
                missing.append(tok)
        report[ms] = {"n_checked": len(found) + len(missing),
                      "n_traced": len(found),
                      "untraced": missing,
                      "derived_with_explanation": {k: v for k, v in DERIVED.items()
                                                   if k in found}}
        total_missing += len(missing)
        print(f"\n{ms}")
        print(f"  numeric claims checked : {len(found) + len(missing)}")
        print(f"  traced to results/     : {len(found)}")
        print(f"  NOT found verbatim     : {len(missing)}")
        if missing:
            print(f"    {', '.join(missing)}")
    os.makedirs("REVIEW", exist_ok=True)
    with open("REVIEW/number_trace.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1)
    print(f"\nwrote REVIEW/number_trace.json")
    print("A miss is a worklist item, not a verdict: derived quantities and "
          "figures quoted from cited literature will not appear verbatim.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
