#!/usr/bin/env python3
"""Check the generated manuscripts' citations and reference lists.

Written after finding that one manuscript listed eleven references and cited
four of them in its text, and the other listed nine and cited none. A
bibliography of works the paper never engages is worse than a short one: it
claims an engagement with the field that the text does not contain.

The source manuscripts now cite by handle and the lists are generated from
those handles, so this checks the generated output actually holds:

  1. every bracketed number in the body resolves to a listed reference;
  2. every listed reference is cited somewhere in the body;
  3. numbering runs 1..n with no gaps and no repeats;
  4. every listed DOI appears in the verified bibliography, so no entry was
     hand-edited into the list without going through verification.
"""
from __future__ import annotations

import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIB = os.path.join(ROOT, "data", "reference", "bibliography.json")
MANUSCRIPTS = [
    "manuscripts/paper1_frontiers_microbiology/manuscript.md",
    "manuscripts/paper2_frontiers_bioinformatics/manuscript.md",
]
OUT = os.path.join(ROOT, "REVIEW", "citation_check.json")


def check(path, known_dois):
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    if "## References" not in text:
        return {"error": "no reference list"}, 1
    body, reflist = text.split("## References", 1)
    body = re.sub(r"```.*?```", "", body, flags=re.S)

    cited = set()
    for m in re.finditer(r"\[(\d+(?:\s*,\s*\d+)*)\]", body):
        for n in m.group(1).split(","):
            cited.add(int(n.strip()))

    entries = re.findall(r"^(\d+)\.\s+(.*)$", reflist, flags=re.M)
    listed = {int(n) for n, _ in entries}
    dois = {n: (re.search(r"doi:(\S+)", t).group(1).rstrip(".")
                if re.search(r"doi:(\S+)", t) else None)
            for n, t in ((int(a), b) for a, b in entries)}

    problems = []
    for n in sorted(cited - listed):
        problems.append(f"cited [{n}] but not listed")
    for n in sorted(listed - cited):
        problems.append(f"reference {n} listed but never cited")
    if listed and sorted(listed) != list(range(1, max(listed) + 1)):
        problems.append("numbering is not contiguous from 1")
    for n, d in sorted(dois.items()):
        if d is None:
            problems.append(f"reference {n} carries no DOI")
        elif d.lower() not in known_dois:
            problems.append(f"reference {n} DOI {d} is not in the verified "
                            "bibliography")

    return {"n_listed": len(listed), "n_cited": len(cited),
            "problems": problems}, len(problems)


def main() -> int:
    with open(BIB, encoding="utf-8") as fh:
        bib = json.load(fh)["entries"]
    known = {v["doi"].lower() for v in bib.values()}

    report, bad = {}, 0
    for rel in MANUSCRIPTS:
        r, n = check(os.path.join(ROOT, rel), known)
        report[rel] = r
        bad += n
        print(f"{rel}")
        if "error" in r:
            print(f"  ERROR: {r['error']}")
            continue
        print(f"  listed {r['n_listed']}, cited {r['n_cited']}")
        for pb in r["problems"]:
            print(f"  PROBLEM: {pb}")
        if not r["problems"]:
            print("  every reference is cited and every citation resolves")
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump({"_description": ("Citation/reference consistency check. "
                                    "Problems are defects, not warnings."),
                   "verified_bibliography_entries": len(bib),
                   "manuscripts": report}, fh, indent=1, sort_keys=True)
    print(f"\nwrote {OUT}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
