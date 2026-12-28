# Compute strategy: would a GPU strengthen this paper?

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

The student offered a Google Colab Pro T4 GPU to run more data and strengthen the paper.
This records the answer and the reasoning, because "we were offered a GPU and declined it"
is a decision a reviewer or examiner may reasonably ask about.

## 1. The current workload is not GPU-bound, and a T4 would not accelerate it

The grid fits elastic-net logistic regression, random forests and gradient boosting to binary
gene-presence vectors of roughly 1,500 features, on cohorts of 1,471 to 9,588 genomes.

| Model | GPU support | Effect of a T4 here |
| --- | --- | --- |
| `sklearn` LogisticRegression (saga) | none | zero: there is no CUDA path |
| `sklearn` RandomForest | none | zero: there is no CUDA path |
| LightGBM | yes, optional | negligible at this size; kernel-launch and host-device transfer overhead dominate on a matrix this small |

The binding resource is CPU cores. The container has four, and the grid already saturates all
four through deterministic sharding. Colab Pro typically allocates 2–8 vCPUs, so even using it
purely as a CPU machine the gain would be between negative and about 2x, against real costs:
the session disconnects, the filesystem is ephemeral, and an eight-hour job would have to be
babysat.

There is also a workflow constraint worth stating plainly: this agent cannot drive a Colab
notebook. Work there would mean handing the student a notebook, having them run it, and having
them bring results back by hand. That is acceptable for one self-contained job and a poor fit
for an iterative grid.

**Conclusion: the offer was declined for the current experiments, on the merits.**

## 2. What actually strengthened the paper instead, at zero cost

Checking the question properly exposed a real and much larger gain that needed no hardware at
all. Pair selection had been capped at **12 pairs** because that was the number passed on the
command line during debugging, not because only 12 qualified. With the breakpoint taxonomy
defect fixed (`protocol_deviations.md`, D-003), **23 pairs meet the same pre-registered
threshold, across all 8 species** rather than 4.

| | Before | After |
| --- | --- | --- |
| Species-antibiotic pairs | 12 | **23** |
| Species | 4 | **8** |
| Added species | — | *S. aureus*, *P. aeruginosa*, *N. gonorrhoeae*, *A. baumannii* |

Generalisation across eight species is a substantially stronger claim than across four, and it
is the single largest improvement available to this paper. It cost nothing but CPU time, and
every already-computed cell is reused because a cell's identity is a hash of its own
parameters.

The lesson is the same one the compute budget recorded: before reaching for more hardware, check
whether the existing resource is actually being used, and check whether a limit is real or just
a number someone typed once.

## 3. Where a GPU would genuinely help, if the student wants to pursue it

The paper's most serious limitation is stated in its own Methods: **gene presence and absence
cannot represent point-mutation resistance**, which accounts for most fluoroquinolone
resistance. A reviewer is likely to press on exactly this, in the form "your very major error
is high because your features are weak, so your comparisons may not survive better features."

There are two routes to answering that, and only one of them wants a GPU.

**Route A — point-mutation features. Higher value, and NOT GPU work.** Calling resistance
mutations in *gyrA*, *parC*, *rpoB*, *katG* and similar targets would address the limitation
directly and in the terms the field already uses. The cost is downloading genome assemblies
(on the order of 85 GB for the full cohort) and running alignment and variant calling. That is
disk, network and CPU work. A T4 contributes nothing to it. This is the better scientific
answer and could be done for a subset of species rather than all eight.

**Route B — genomic language model embeddings. Genuinely GPU-bound.** Embedding assemblies
with DNABERT-2, a Nucleotide Transformer or ESM-2 is real GPU work and a T4 would carry it for
a subset of a few thousand genomes.

Route B carries a caveat that must not be glossed. The Phase B novelty review closed "another
deep model on bacterial genomes" as an occupied direction, so these embeddings cannot be the
paper's contribution. They would enter only as a **robustness arm**: evidence that the
construction effects persist under a materially stronger feature set. That is a legitimate and
useful role, and it answers the likely reviewer objection head-on — but it is a supporting
experiment, not a second contribution, and presenting it as novelty would be a false claim.

## 4. Recommendation

1. **Done, no hardware needed:** expand to 23 pairs across 8 species. This is running.
2. **If more is wanted, prefer Route A** (point mutations on a subset). It fixes the real
   limitation and needs no GPU, only disk and time.
3. **Route B is where the T4 would earn its place**, as a robustness arm only, and is worth
   doing if the student wants the strongest possible answer to the feature-quality objection.
   It would be delivered as a standalone notebook for the student to run, with the embeddings
   brought back as a file.

Nothing here is blocked on the GPU. The offer is genuinely useful only for Route B, and the
paper is publishable without it.
