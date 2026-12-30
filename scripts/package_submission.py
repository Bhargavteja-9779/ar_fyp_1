#!/usr/bin/env python3
"""Assemble the submission package.

Everything here is produced from files already in the repository. The script
copies, converts and manifests; it does not author content and it does not
compute any new number. Run it after the manuscripts and figures are final.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "submission")

PAPERS = {
    "paper1_frontiers_microbiology": {
        "journal": "Frontiers in Microbiology",
        "figures": ["figure_1_decomposition", "figure_2_metric_trap",
                    "figure_3_intermediate", "figure_4_leakage",
                    "figure_selective", "figure_qrdr", "figure_qrdr_cohorts"],
    },
    "paper2_frontiers_bioinformatics": {
        "journal": "Frontiers in Bioinformatics",
        "figures": ["figure_adjudication", "figure_disputed_values"],
    },
}

#: Files that accompany BOTH submissions as supplementary material. A reviewer
#: cannot reach the private repository, so anything the manuscripts rely on for
#: their claims travels with them.
SHARED = [
    ("experiments/PREREGISTRATION.md", "supplementary/S1_preregistration.md"),
    ("REVIEW/protocol_deviations.md", "supplementary/S2_protocol_deviations.md"),
    ("REVIEW/number_trace.json", "supplementary/S3_number_trace.json"),
    ("results/literature_matrix.csv", "supplementary/S4_literature_matrix.csv"),
    ("REVIEW/baselines_status.md", "supplementary/S5_baselines_status.md"),
    # The accession list is what lets a stranger rebuild the cohort without the
    # repository, so it travels with the submission rather than on request.
    ("data/accessions/genome_ids.txt", "supplementary/S6_genome_accessions.txt"),
    ("data/accessions/ast_records_manifest.json",
     "supplementary/S7_ast_records_manifest.json"),
    # Section 3.9's per-cohort operating points. The means in the text hide a
    # bimodal distribution, so the per-cohort values travel with the paper
    # rather than being available only on request.
    ("results/selective_prediction.json",
     "supplementary/S8_selective_prediction.json"),
    # Paper 2's robustness checks: cutoff sensitivity, the symmetric metadata
    # error, what the inversion test measured, and the phenotype signature.
    ("results/adjudication_robustness.json",
     "supplementary/S9_adjudication_robustness.json"),
    # The answer to "the effect is an artefact of weak models", including the
    # trend the experiment is NOT powered to claim and why.
    ("results/capacity_ladder.json",
     "supplementary/S10_capacity_ladder.json"),
    # Every reference resolved from title to DOI by machine, with the
    # retrieval route for each, so the bibliography is checkable.
    ("data/reference/bibliography.json",
     "supplementary/S11_bibliography_verified.json"),
    ("REVIEW/citation_check.json",
     "supplementary/S12_citation_check.json"),
    # The mutation-aware experiment of Section 3.11: 720 cells, with the
    # class balance of all three cohorts so a reader can see for themselves
    # that only one of them can carry the comparison.
    ("results/qrdr_experiment.json",
     "supplementary/S13_mutation_features.json"),
    # The model-free check on the residue calls, and the called
    # substitutions per genome, so the calling can be audited without
    # re-running anything.
    ("results/qrdr_validation.json",
     "supplementary/S14_qrdr_validation.json"),
    ("data/interim/qrdr_calls.jsonl",
     "supplementary/S15_qrdr_calls.jsonl"),
    # The control that separates "causal features" from "few features",
    # including the gene membership of every draw so it can be repeated.
    ("results/capacity_matched_control.json",
     "supplementary/S16_capacity_matched_control.json"),
    # S15 holds E. coli alone. The cross-cohort result in Section 3.11
    # cannot be reproduced without the residue calls for the other three
    # organisms, whose wild-type references differ.
    ("data/interim/qrdr_multi/neisseria_gonorrhoeae_calls.jsonl",
     "supplementary/S17_qrdr_calls_n_gonorrhoeae.jsonl"),
    ("data/interim/qrdr_multi/staphylococcus_aureus_calls.jsonl",
     "supplementary/S18_qrdr_calls_s_aureus.jsonl"),
    ("data/interim/qrdr_multi/pseudomonas_aeruginosa_calls.jsonl",
     "supplementary/S19_qrdr_calls_p_aeruginosa.jsonl"),
]


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def to_docx(md: str, docx: str) -> bool:
    """Convert with pandoc. A failure is reported, never silently swallowed."""
    try:
        subprocess.run(
            ["pandoc", md, "-f", "markdown", "-t", "docx", "-o", docx,
             "--standalone"],
            check=True, capture_output=True, text=True)
        return True
    except (subprocess.CalledProcessError, FileNotFoundError) as exc:
        detail = getattr(exc, "stderr", str(exc))
        print(f"    DOCX FAILED for {os.path.basename(md)}: {detail[:200]}")
        return False


def main() -> int:
    if os.path.isdir(OUT):
        shutil.rmtree(OUT)
    manifest: dict = {"papers": {}, "shared": [], "missing": []}

    for key, meta in PAPERS.items():
        dest = os.path.join(OUT, key)
        os.makedirs(os.path.join(dest, "figures"), exist_ok=True)
        files = []

        md = os.path.join(ROOT, "manuscripts", key, "manuscript.md")
        if not os.path.exists(md):
            manifest["missing"].append(md)
            continue
        shutil.copy2(md, os.path.join(dest, "manuscript.md"))
        files.append("manuscript.md")
        if to_docx(md, os.path.join(dest, "manuscript.docx")):
            files.append("manuscript.docx")

        cl = os.path.join(ROOT, "manuscripts", key, "cover_letter.md")
        if os.path.exists(cl):
            shutil.copy2(cl, os.path.join(dest, "cover_letter.md"))
            files.append("cover_letter.md")
            if to_docx(cl, os.path.join(dest, "cover_letter.docx")):
                files.append("cover_letter.docx")
        else:
            manifest["missing"].append(cl)

        for stem in meta["figures"]:
            for ext in (".png", ".pdf"):
                src = os.path.join(ROOT, "results/figures", stem + ext)
                if os.path.exists(src):
                    shutil.copy2(src, os.path.join(dest, "figures", stem + ext))
                    files.append(f"figures/{stem}{ext}")
                else:
                    manifest["missing"].append(src)
        prov = os.path.join(ROOT, "results/figures/figure_provenance.json")
        if meta["figures"] and os.path.exists(prov):
            shutil.copy2(prov, os.path.join(dest, "figures",
                                            "figure_provenance.json"))
            files.append("figures/figure_provenance.json")

        manifest["papers"][key] = {
            "journal": meta["journal"],
            "files": [{"path": f,
                       "sha256": sha256(os.path.join(dest, f)),
                       "bytes": os.path.getsize(os.path.join(dest, f))}
                      for f in files],
        }

    os.makedirs(os.path.join(OUT, "supplementary"), exist_ok=True)
    for src_rel, dst_rel in SHARED:
        src = os.path.join(ROOT, src_rel)
        if not os.path.exists(src):
            manifest["missing"].append(src)
            continue
        dst = os.path.join(OUT, dst_rel)
        shutil.copy2(src, dst)
        manifest["shared"].append({"path": dst_rel, "from": src_rel,
                                   "sha256": sha256(dst)})

    with open(os.path.join(OUT, "MANIFEST.json"), "w") as fh:
        json.dump(manifest, fh, indent=1, sort_keys=True)

    for k, v in manifest["papers"].items():
        print(f"  {k}: {len(v['files'])} files -> {v['journal']}")
    print(f"  shared supplementary: {len(manifest['shared'])} files")
    if manifest["missing"]:
        print(f"  MISSING ({len(manifest['missing'])}):")
        for m in manifest["missing"]:
            print(f"    {os.path.relpath(m, ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
