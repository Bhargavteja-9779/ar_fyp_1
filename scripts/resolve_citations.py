#!/usr/bin/env python3
"""Turn {@handle} markers in a manuscript source into numbered citations.

Each manuscript is authored as manuscript.src.md, citing works by handle:
{@pyseer} or {@hu,hicks}. This assigns numbers from order of first appearance,
rewrites the markers, and regenerates the reference list from the verified
bibliography, then writes manuscript.md.

Consequences worth stating, because they are the point:
  * A reference cannot be listed without being cited; the list IS the set of
    cited handles.
  * A citation cannot point at a work that was never verified; an unknown
    handle stops the build.
  * Renumbering after an edit is automatic, so inserting a citation mid-paper
    cannot silently misnumber the ones after it.
"""
from __future__ import annotations

import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIB = os.path.join(ROOT, "data", "reference", "bibliography.json")
MARKER = re.compile(r"\{@([a-z0-9_]+(?:,[a-z0-9_]+)*)\}")

PAPERS = [
    "manuscripts/paper1_frontiers_microbiology",
    "manuscripts/paper2_frontiers_bioinformatics",
]

PREAMBLE = (
    "Every entry below was resolved from its title to a DOI by machine, "
    "against Europe PMC or CrossRef; the retrieval route for each is recorded "
    "in `data/reference/bibliography.json` and "
    "`results/benchmark/references_resolved.json`. No identifier is inferred "
    "from a title, and no entry appears here that is not cited in the text "
    "above: the reference list is generated from the citations rather than "
    "maintained alongside them."
)


def main() -> int:
    with open(BIB, encoding="utf-8") as fh:
        bib = json.load(fh)["entries"]

    failed = False
    for rel in PAPERS:
        src = os.path.join(ROOT, rel, "manuscript.src.md")
        dst = os.path.join(ROOT, rel, "manuscript.md")
        if not os.path.exists(src):
            print(f"  no source for {rel}, skipping")
            continue
        with open(src, encoding="utf-8") as fh:
            text = fh.read()

        order: list[str] = []
        unknown: set[str] = set()
        for m in MARKER.finditer(text):
            for h in m.group(1).split(","):
                if h not in bib:
                    unknown.add(h)
                elif h not in order:
                    order.append(h)
        if unknown:
            print(f"  {rel}: UNKNOWN HANDLES {sorted(unknown)}")
            failed = True
            continue
        num = {h: i + 1 for i, h in enumerate(order)}

        def sub(m):
            hs = m.group(1).split(",")
            return "[" + ",".join(str(num[h]) for h in hs) + "]"

        body = MARKER.sub(sub, text)

        lines = [f"{num[h]}. {bib[h]['formatted']}" for h in order]
        refs = "## References\n\n" + PREAMBLE + "\n\n" + "\n".join(lines) + "\n"
        if "## References" in body:
            body = body[:body.index("## References")] + refs
        else:
            body = body.rstrip() + "\n\n" + refs

        with open(dst, "w", encoding="utf-8") as fh:
            fh.write(body)
        print(f"  {os.path.basename(rel)}: {len(order)} references, "
              f"{len(MARKER.findall(text))} citation markers")

    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
