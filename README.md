# Ostorhinchus chrysopomus LCWGS cross-contamination and relatedness

This repository investigates whether unexpectedly elevated pairwise relatedness among *Ostorhinchus chrysopomus* samples is associated with shared or adjacent handling during tissue subsampling, DNA extraction, plate processing, library preparation, indexing, sequencing, or downstream file organization.

NGSremix was used to estimate pairwise identity-by-descent coefficients (`k0`, `k1`, and `k2`). The workflow derives:

```text
relatedness = 0.5 × k1 + k2
kinship     = 0.25 × k1 + 0.5 × k2
```

Elevated relatedness near a laboratory or informatic boundary is evidence for follow-up, not proof of contamination. Genuine biological relatives, population structure, uncertainty from low-coverage sequencing, sample duplication, and sample misassignment remain alternative explanations.

## Workflow status

| Task | Analysis | Status |
|---|---|---|
| 01 | Build master relatedness metadata | Complete |
| 02 | Calculate pairwise relatedness and kinship | Complete |
| 03 | Test tissue-subsampling order | Complete |
| 04 | Test extraction order | Complete |
| 05 | Test extraction-plate adjacency | Complete; duplicate-well records require review |
| 06 | Test library-plate adjacency | Complete; 609 of 616 neighboring pairs had relatedness data |
| 07 | Test dilution-plate adjacency | Complete; all 403 neighboring pairs had relatedness data |
| 08 | Check i5+i7 index-pair integrity | Complete; no duplicates or missing index pairs detected |
| 09 | Check sequencing-name integrity | Complete; no duplicate or missing names detected in evaluated contexts |
| 10 | Check decode files against metadata | Complete; four unmatched and four corresponding missing mappings detected |
| 11 | Check GenErode symlink integrity | Complete; no mismatches detected |
| 12 | Synthesize screening evidence | Complete; exploratory candidate prioritization produced |

See `RESULTS.md` for a concise findings summary and `TODO.md` for follow-up work.

## Active scripts

Run scripts from the repository root in numerical order:

```r
source("scripts/01_build_relatedness_metadata_table.R")
source("scripts/02_calculate_relatedness_metrics.R")
source("scripts/03_tissue_subsampling_relatedness_tests.R")
source("scripts/04_extraction_order_relatedness_tests.R")
source("scripts/05_extraction_plate_adjacency_relatedness.R")
source("scripts/06_library_plate_relatedness_adjacency.R")
source("scripts/07_dilution_plate_relatedness_adjacency.R")
source("scripts/08_index_integrity_checks_updated_for_relatedness.R")
source("scripts/09_seq_name_integrity_checks_updated_for_relatedness.R")
source("scripts/10_decode_file_checks_updated_for_relatedness.R")
source("scripts/11_generode_symlink_checks_updated_for_relatedness.R")
source("scripts/12_contamination_evidence_summary_updated_for_relatedness.R")
```

Task 12 depends on outputs from the preceding tasks. The task 06–07 identifier matching has been corrected and the updated plate results are included in the current synthesis.

## Repository structure

- `data/ngsRemix/`: NGSremix results, ancestry coefficients, and BAM-order mapping.
- `data/`: extraction, library, sample, lot, sequencing, and provenance metadata.
- `scripts/`: active relatedness scripts and retained legacy admixture scripts.
- `PLANS/`: task-specific methods, implementation status, outputs, and findings.
- `output/relatedness/`: master metadata and pairwise relatedness tables.
- `output/TODO-*/`: task-specific tables, diagnostics, permutation results, and figures.
- `RESULTS.md`: high-level findings and limitations.
- `output/README.md`: output-file guide.

## Interpretation and statistical cautions

- The values `0.125` and `0.25` are descriptive relationship references, not contamination thresholds.
- Current permutation p-values are unadjusted across multiple groups and metrics. Treat `p < 0.05` flags as exploratory until a multiple-testing strategy and primary metrics are specified.
- Candidate flags in task 12 combine several screening signals. They do not classify an individual as contaminated.
- Task 12 now prioritizes 272 of 278 individuals, largely because library-plate evidence applies to all individuals. This near-universal candidate rate limits screening specificity and must not be interpreted as contamination prevalence.

## Known implementation issues

- Task 06 has seven neighboring pairs without relatedness data; task 07 has complete neighbor-pair coverage.
- Task 07 reports 127 metadata records with missing or unparsed dilution-plate coordinates.
- Task 05 reports 77 duplicate extraction-plate well records that require review.
- Scripts 01–02 reference their generated files directly under `output/`, whereas later scripts and the stored files use `output/relatedness/`.
- Active and legacy scripts currently coexist with similar names. Consult `scripts/README.md` before running a task.
