# Scripts

Run scripts from the repository root. The current relatedness workflow is implemented through task 04. Scripts for tasks 05–12 were inherited from the admixture project and require conversion before use for the objectives in this repository.

## Current relatedness workflow

### Task 01 — master metadata

Script: `01_build_relatedness_metadata_table.R`

Maps the ordered BAM list to specimen identifiers and joins extraction and library metadata. Produces the master sample-level metadata used by downstream relatedness analyses.

Expected output: `output/relatedness/relatedness_master_metadata.csv`.

### Task 02 — pairwise metrics

Script: `02_calculate_relatedness_metrics.R`

Reads the NGSremix pairwise coefficients, maps numeric indices to samples, and calculates relatedness and kinship statistics.

Expected output: `output/relatedness/ngsremix_relatedness_pairs.csv`.

Note: scripts 01–02 currently reference these filenames directly under `output/`, whereas scripts 03–04 and the existing generated files use `output/relatedness/`. The code paths must be harmonized before a clean end-to-end rerun.

### Task 03 — tissue-subsampling order

Script: `03_tissue_subsampling_relatedness_tests.R`

Tests whether samples adjacent in the documented tissue-subsampling order have greater pairwise relatedness than expected under within-event permutations. It reports observed adjacent pairs, group-level metrics, permutation summaries, distributions, and diagnostic plots.

The values `0.125` and `0.25` are used descriptively as approximate relationship levels; they are not contamination thresholds.

### Task 04 — extraction order

Script: `04_extraction_order_relatedness_tests.R`

Tests whether samples adjacent in the documented extraction order have greater pairwise relatedness than expected under within-event permutations. It produces the analogous extraction-order tables and figures.

## Legacy admixture scripts

The following scripts came from the earlier admixture-focused repository:

- `01_admixture_summary.R`
- `02_build_key_table.R`
- `03_tissue_subsampling_tests.R`
- `04_extraction_order_tests.R`
- `05_extraction_plate_adjacency.R`
- `06_library_plate_adjacency.R`
- `07_dilution_plate_adjacency.R`
- `08_index_integrity_checks.R`
- `09_seq_name_integrity_checks.R`
- `10_decode_file_checks.R`
- `11_generode_symlink_checks.R`
- `12_contamination_evidence_summary.R`

The duplicate task 01–04 scripts are superseded by the relatedness versions listed above. Scripts 05–12 contain useful inherited logic, but their inputs, metrics, joins, outputs, and interpretations may still depend on admixture summaries. Convert and validate them against the corresponding `PLANS/TODO-*.md` file before treating them as part of the relatedness workflow.

## Implementation expectations for tasks 05–12

- Use the master sample metadata and undirected pairwise-relatedness table as primary inputs.
- Preserve original identifiers alongside normalized join keys.
- Retain unmatched samples and missing pair estimates in diagnostic outputs.
- Use within-event or within-plate permutation baselines where appropriate.
- Connect identifier-integrity problems to affected samples and relatedness pairs.
- Do not label elevated relatedness as contamination without corroborating technical evidence.
