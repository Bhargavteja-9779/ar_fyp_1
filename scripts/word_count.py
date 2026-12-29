#!/usr/bin/env python3
"""Count each manuscript the way the publisher says it counts.

Frontiers' author guidelines state that manuscript length "includes only the
main body of the text, footnotes, and all citations within it" and "excludes
the abstract, section titles, figure and table captions, contents of tables
and boxes, funding statement, acknowledgments, and references in the
bibliography". Original Research is capped at 12,000 words.

So the naive count of the file is the wrong number in both directions, and
the number to report on the first page of the submission is this one.
"""
from __future__ import annotations

import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "word_counts.json")
LIMIT = 12000

MANUSCRIPTS = {
    "paper1_frontiers_microbiology": "Frontiers in Microbiology",
    "paper2_frontiers_bioinformatics": "Frontiers in Bioinformatics",
}
#: Headings whose whole section is excluded from the counted length.
DROP_SECTIONS = re.compile(
    r"^##\s+(References|Figure caption|Abstract|Data and code availability|"
    r"Data availability|Author contributions|Acknowledg)", re.I)


def count(path):
    with open(path, encoding="utf-8") as fh:
        raw = fh.read()
    text = re.sub(r"<!--.*?-->", "", raw, flags=re.S)
    text = re.sub(r"```.*?```", "", text, flags=re.S)

    kept, drop = [], False
    for line in text.split("\n"):
        if line.startswith("## "):
            drop = bool(DROP_SECTIONS.match(line))
            continue                      # section titles are excluded
        if line.startswith("### ") or line.startswith("#### "):
            continue                      # subsection titles likewise
        if drop:
            continue
        if line.startswith("|"):
            continue                      # contents of tables are excluded
        if re.match(r"^\*\*(Figure|Table)\s+\d+\.", line.strip()):
            continue                      # captions are excluded
        kept.append(line)
    body = "\n".join(kept)
    return {
        "counted_words": len(body.split()),
        "whole_file_words": len(text.split()),
    }


def main() -> int:
    rep = {
        "_description": ("Manuscript length as Frontiers defines it: main "
                         "body, footnotes and in-text citations only."),
        "_rule": ("Frontiers author guidelines: length 'includes only the "
                  "main body of the text, footnotes, and all citations "
                  "within it' and 'excludes the abstract, section titles, "
                  "figure and table captions, contents of tables and boxes, "
                  "funding statement, acknowledgments, and references in the "
                  "bibliography'."),
        "limit_original_research": LIMIT,
        "manuscripts": {},
    }
    over = False
    for folder, journal in MANUSCRIPTS.items():
        path = os.path.join(ROOT, "manuscripts", folder, "manuscript.md")
        if not os.path.exists(path):
            continue
        c = count(path)
        c["journal"] = journal
        c["within_limit"] = c["counted_words"] <= LIMIT
        c["headroom"] = LIMIT - c["counted_words"]
        rep["manuscripts"][folder] = c
        over = over or not c["within_limit"]
        print(f"{folder}")
        print(f"  counted (Frontiers rule) : {c['counted_words']:,}")
        print(f"  whole file               : {c['whole_file_words']:,}")
        print(f"  limit {LIMIT:,} -> {'OK' if c['within_limit'] else 'OVER'}, "
              f"headroom {c['headroom']:,}")
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, sort_keys=True)
    print(f"\nwrote {OUT}")
    return 1 if over else 0


if __name__ == "__main__":
    sys.exit(main())
