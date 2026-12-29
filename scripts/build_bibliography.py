#!/usr/bin/env python3
"""Assemble a verified bibliography keyed by short handles.

Every entry traces to a machine retrieval: Europe PMC for the biomedical
literature (exact-title match, recorded in
results/benchmark/references_resolved.json) or CrossRef for the few venues
Europe PMC does not index. Entries already present in the manuscripts are
carried over with their existing formatting and their DOI.

The handle, not the number, is what the manuscript cites. Numbers are assigned
at the end from order of first appearance, which makes an uncited reference
impossible to produce by accident -- the defect this script was written after
finding, when seven of eleven references in one manuscript turned out to
appear in the list and nowhere in the text.
"""
from __future__ import annotations

import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EPMC = os.path.join(ROOT, "results", "benchmark", "references_resolved.json")
OUT = os.path.join(ROOT, "data", "reference", "bibliography.json")

#: DOI -> handle, for the entries resolved from Europe PMC.
HANDLES = {
    "10.1093/jac/dkaa345": "resfinder4",
    "10.1093/nar/gkz935": "card2020",
    "10.1038/s41598-021-91456-0": "amrfinderplus",
    "10.1093/jac/dkx217": "pointfinder",
    "10.1038/ncomms10063": "mykrobe2015",
    "10.12688/wellcomeopenres.15603.1": "mykrobe2019",
    "10.1038/s41467-021-24448-3": "kleborate",
    "10.1093/nar/gkac1003": "bvbrc",
    "10.1038/srep27930": "patricrast",
    "10.1093/bib/bbab313": "vanoeffelen",
    "10.1038/s41598-017-18972-w": "insilicomic",
    "10.1128/jcm.01260-18": "salmonellamic",
    "10.1038/s41598-019-40561-2": "kover",
    "10.3389/fmicb.2016.01887": "pesesky",
    "10.1093/jac/dkt180": "stoesser",
    "10.1038/s41467-018-06634-y": "kavvas",
    "10.1099/mgen.0.000335": "doyle",
    "10.1186/s12859-018-2403-z": "mahekmer",
    "10.1038/s41576-021-00434-9": "pitfalls",
    "10.1093/bioinformatics/bty539": "pyseer",
    "10.1038/nmicrobiol.2016.41": "lineage",
    "10.1093/nar/gku1196": "gubbins",
    "10.12688/wellcomeopenres.14826.1": "pubmlst",
    "10.1186/1758-2946-6-10": "cvpitfalls",
    "10.1186/1471-2105-7-91": "varmasimon",
    "10.1016/j.jclinepi.2019.02.004": "christodoulou",
    "10.1038/bjc.2014.639": "tripod",
    "10.1016/j.cmi.2019.03.007": "cusack",
    "10.1038/sdata.2019.21": "metadataquality",
    #: NOT the 2019 Addendum, which is what an exact-title search returns
    #: first. The principles paper is the 2016 one.
    "10.1038/sdata.2016.18": "fair",
    "10.1109/tnnls.2013.2292894": "labelnoise",
}

#: Verified against CrossRef in this session; Europe PMC does not index these.
EXTRA = {
    "leakage": {
        "formatted": ("Kaufman S, Rosset S, Perlich C, Stitelman O. Leakage "
                      "in data mining: formulation, detection, and "
                      "avoidance. *ACM Transactions on Knowledge Discovery "
                      "from Data*. 2012;6(4):1–21. doi:10.1145/2020408.2020496"),
        "doi": "10.1145/2020408.2020496", "verified_via": "CrossRef"},
    "wilcoxon": {
        "formatted": ("Wilcoxon F. Individual comparisons by ranking methods. "
                      "*Biometrics Bulletin*. 1945;1(6):80–83. "
                      "doi:10.2307/3001968"),
        "doi": "10.2307/3001968", "verified_via": "CrossRef"},
    "chow": {
        "formatted": ("Chow CK. On optimum recognition error and reject "
                      "tradeoff. *IEEE Transactions on Information Theory*. "
                      "1970;16(1):41–46. doi:10.1109/tit.1970.1054406"),
        "doi": "10.1109/tit.1970.1054406", "verified_via": "CrossRef"},
    "popstructure": {
        "formatted": ("Collins C, Didelot X. Population structure and "
                      "relatedness for genome-wide association studies. In: "
                      "*Methods in Molecular Biology*. 2022;2493:189–197. "
                      "doi:10.1007/978-1-0716-2237-7_12"),
        "doi": "10.1007/978-1-0716-2237-7_12", "verified_via": "CrossRef"},
    "fair": {
        "formatted": ("Wilkinson MD, Dumontier M, Aalbersberg IJ, Appleton G, "
                      "Axton M, Baak A, et al. The FAIR Guiding Principles "
                      "for scientific data management and stewardship. "
                      "*Scientific Data*. 2016;3:160018. "
                      "doi:10.1038/sdata.2016.18"),
        "doi": "10.1038/sdata.2016.18",
        "verified_via": "Europe PMC (exact title, original not the Addendum)"},
    "benchpractice": {
        "formatted": ("Architectural good practices for reproducible "
                      "benchmarking in protein machine learning. *Frontiers "
                      "in Bioinformatics*. 2026;6:1925740. "
                      "doi:10.3389/fbinf.2026.1925740"),
        "doi": "10.3389/fbinf.2026.1925740", "verified_via": "CrossRef"},
    "gnncarbapenem": {
        "formatted": ("A comparative analysis of graph neural networks and "
                      "classical machine learning for carbapenem resistance "
                      "prediction. *Frontiers in Bioinformatics*. "
                      "2026;6:1885813. doi:10.3389/fbinf.2026.1885813"),
        "doi": "10.3389/fbinf.2026.1885813", "verified_via": "CrossRef"},
}

#: Entries already in the manuscripts, carried over verbatim.
EXISTING = {
    "hu": ("Hu K, Meyer F, Deng Z, Asgari E, Kuo T, Münch PC, et al. "
           "Assessing computational predictions of antimicrobial resistance "
           "phenotypes from microbial genomes. *Briefings in "
           "Bioinformatics*. 2024;25(3). doi:10.1093/bib/bbae206",
           "10.1093/bib/bbae206"),
    "moradigaravand": ("Moradigaravand D, Palm M, Farewell A, Mustonen V, "
                       "Warringer J, Parts L. Prediction of antibiotic "
                       "resistance in *Escherichia coli* from large-scale "
                       "pan-genome data. *PLOS Computational Biology*. "
                       "2018;14(12):e1006258. "
                       "doi:10.1371/journal.pcbi.1006258",
                       "10.1371/journal.pcbi.1006258"),
    "hicks": ("Hicks AL, Wheeler N, Sánchez-Busó L, Rakeman JL, Harris SR, "
              "Grad YH. Evaluation of parameters affecting performance and "
              "reliability of machine learning-based antibiotic "
              "susceptibility testing from whole genome sequencing data. "
              "*PLOS Computational Biology*. 2019;15(9):e1007349. "
              "doi:10.1371/journal.pcbi.1007349",
              "10.1371/journal.pcbi.1007349"),
    "jaillard": ("Jaillard M, Palmieri M, van Belkum A, Mahé P. Interpreting "
                 "*k*-mer-based signatures for antibiotic resistance "
                 "prediction. *GigaScience*. 2020;9(10). "
                 "doi:10.1093/gigascience/giaa110",
                 "10.1093/gigascience/giaa110"),
    "ren": ("Ren Y, Chakraborty T, Doijad S, Falgenhauer L, Falgenhauer J, "
            "Goesmann A, et al. Prediction of antimicrobial resistance based "
            "on whole-genome sequencing and machine learning. "
            "*Bioinformatics*. 2022;38(2):325–334. "
            "doi:10.1093/bioinformatics/btab681",
            "10.1093/bioinformatics/btab681"),
    "su": ("Su M, Satola SW, Read TD. Genome-based prediction of bacterial "
           "antibiotic resistance. *Journal of Clinical Microbiology*. "
           "2019;57(3). doi:10.1128/jcm.01405-18", "10.1128/jcm.01405-18"),
    "verschuuren": ("Verschuuren T, Bosch T, Mascaro V, Willems R, Kluytmans "
                    "J. External validation of WGS-based antimicrobial "
                    "susceptibility prediction tools, KOVER-AMR and "
                    "ResFinder 4.1. *Clinical Microbiology and Infection*. "
                    "2022;28(11):1465–1470. doi:10.1016/j.cmi.2022.05.024",
                    "10.1016/j.cmi.2022.05.024"),
    "luftinger": ("Lüftinger L, Májek P, Beisken S, Rattei T, Posch AE. "
                  "Learning from limited data: towards best practice "
                  "techniques for antimicrobial resistance prediction from "
                  "whole genome sequencing data. *Frontiers in Cellular and "
                  "Infection Microbiology*. 2021;11:610348. "
                  "doi:10.3389/fcimb.2021.610348",
                  "10.3389/fcimb.2021.610348"),
    "wan": ("Wan F, Tong W, Wu W, Liu J, Huang H, Zhang P, et al. Utilizing "
            "whole genome sequencing data for machine learning driven "
            "prediction of antibiotic resistance. *Frontiers in "
            "Microbiology*. 2026;17. doi:10.3389/fmicb.2026.1842717",
            "10.3389/fmicb.2026.1842717"),
}


def fmt_authors(authors):
    """Frontiers style: up to six, then 'et al.'

    Returns the list WITHOUT a trailing period; the caller adds the separator.
    An earlier version ended with 'et al.' and the caller appended '. ',
    producing 'et al..' throughout both bibliographies.
    """
    if not authors:
        return ""
    shown = authors[:6]
    s = ", ".join(shown)
    if len(authors) > 6:
        s += ", et al"
    return s


def main() -> int:
    with open(EPMC, encoding="utf-8") as fh:
        resolved = json.load(fh)["references"]

    bib = {}
    for r in resolved:
        if r.get("_check") != "ok":
            continue
        h = HANDLES.get(r["doi"])
        if not h:
            print(f"  no handle for {r['doi']} ({r['title'][:40]})")
            continue
        title = r["title"].replace("&lt;i&gt;", "*").replace("&lt;/i&gt;", "*")
        vol = r.get("volume") or ""
        pages = r.get("pages") or ""
        loc = f"{r['year']};{vol}" if vol else f"{r['year']}"
        if pages:
            loc += f":{pages}"
        bib[h] = {
            "formatted": (f"{fmt_authors(r.get('authors'))}. {title}. "
                          f"*{r['journal']}*. {loc}. doi:{r['doi']}"),
            "doi": r["doi"],
            "verified_via": f"Europe PMC ({r['route']})",
            "pmid": r.get("pmid"),
        }
    for h, v in EXTRA.items():
        bib[h] = dict(v)
    for h, (text, doi) in EXISTING.items():
        bib[h] = {"formatted": text, "doi": doi,
                  "verified_via": "already in manuscript; DOI from CrossRef"}

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump({"_description": ("Verified bibliography keyed by handle. "
                                    "Manuscripts cite {@handle}; numbers are "
                                    "assigned from order of first appearance "
                                    "by scripts/resolve_citations.py."),
                   "n_entries": len(bib), "entries": bib}, fh, indent=1,
                  sort_keys=True)
    print(f"wrote {OUT} with {len(bib)} entries")
    dois = [v["doi"] for v in bib.values()]
    dup = {d for d in dois if dois.count(d) > 1}
    print(f"duplicate DOIs: {dup or 'none'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
