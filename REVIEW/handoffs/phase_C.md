# Phase C handoff — Real data sourcing and leakage audit

**Model:** Opus 5, high reasoning. **Status:** complete.

## Data actually obtained

**367,346 laboratory-evidence AST records across 66,589 unique genomes**, for 37
species-antibiotic pairs over 8 species, from BV-BRC. Accessions and a manifest are version
controlled under `data/accessions/`; the 56 MB record table is gitignored and regenerable by
`scripts/fetch_ast_records.py`. Features and metadata were fetched for **all 17,449 cohort
genomes**; 3,645 (21 %) have zero AMR genes called.

*M. tuberculosis* is **deliberately excluded** (critical concentrations rather than breakpoints,
zero intermediate records, often no testing standard).

## Two silent-failure modes found in the data path

1. **BV-BRC RQL treats `/` as a path separator.** Unencoded values such as `mg/L` or
   `piperacillin/tazobactam` match **nothing, silently**, rather than erroring. The first scoping
   run reported zero mg/L records everywhere. After adding `rql_value()` the corrected run
   recovered **934,898** mg/L laboratory records and pairs such as `piperacillin/tazobactam`
   (8,790). Any query built by string interpolation against this API is suspect.
2. **Truncated pages return silently.** `paginate()` now verifies the row count against
   `Content-Range` and raises rather than return a short result.

## Cross-check against published counts — passed

*K. pneumoniae* meropenem returns **9,618 records from 8,595 genomes**, matching the counts an
independent 2026 reanalysis reports for its own export. After the breakpoint fix the cohort gives
5,796 CLSI / 5,771 EUCAST genomes against its 5,355 / 5,330, consistent with a later export.

## Metadata coverage (all 17,449 genomes)

`collection_year` **73.8 %** (1989–2025, so **temporal splitting is viable**), `mlst` **98.8 %**,
`isolation_country` 96.9 %, `sra_accession` 93.5 %, `biosample_accession` 61.6 %,
`bioproject_accession` **57.4 %**, `assembly_accession` 13.7 %, QC fields 100 %. An earlier warning
that dating was too sparse came from an unrepresentative 120-genome smoke test and was **wrong**;
it is corrected here.

## Leakage controls implemented

Random, lineage (MLST), study (BioProject), temporal forward-chaining, and leave-one-group-out, in
`src/splits/regimes.py`. Group splits partition **whole groups**; missing group labels become
singletons rather than being pooled into one giant group. `_stable_hash` uses sha256 because
Python's `hash()` is salted per process and would silently change the folds between runs.

Early signal: under `random` split a pair scored bACC 0.6002 and under `lineage` 0.5454 — the
random-to-lineage drop is the real clonal-leakage effect.

## First real measurement — partly negative, reported as such

Concordance between deposited labels and uniform re-derivation is **high: 97.59 % under CLSI 2026
(7,669/7,858) and 92.58 % under EUCAST 2026 (6,178/6,673)**. The naive form of the hypothesis is
**not supported** and this is stated plainly.

Disagreement is concentrated where it matters. Of 733 deposited-Intermediate records, uniform
EUCAST keeps only **374 (51 %)** as I — 188 become S, 171 become R. **Resistant-to-Susceptible
flips run at 6.4 % (115/1,801) under CLSI and 8.7 % (106/1,224) under EUCAST**, the VME direction.

**Limitation:** only **12.4 %** of dual-labelled records were comparable; the dominant exclusion is
52,766 `no_breakpoint_for_convention`.

## Known feature-set limitation (carried into the manuscript)

CARD returns housekeeping genes (`gyrB`, `fusA`, `tuf`, `ileS`, `ddl`) because it holds
protein-variant models for them; their presence is near-universal and carries little signal, and
**presence/absence cannot represent point-mutation resistance**, which is most fluoroquinolone
resistance. This is acceptable for the pre-registered measurement because features are **identical
across every labelling convention** and so cannot create a difference between them — but absolute
performance understates a mutation-aware feature set, and the manuscript must say so. The high
very major error observed in Phase F (0.39–0.44 under random and lineage) is consistent with this.

## Sources and reachability

BV-BRC 200, NCBI eutils 200, NCBI Pathogen Detection 200, EBI ENA 302, Figshare 200. FTP is blocked
(the proxy is HTTPS-only). `eucast.org` returns **HTTP 403 to every request from this
environment**, and CLSI M100 is paywalled, so breakpoints come from the AMR R package's
third-party encoding — a limitation stated verbatim in the provenance JSON.
