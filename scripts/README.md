# Scripts

Run scripts from the repository root. The location/era-stratified variants are preferred for tasks 03, 04, and 12; pooled variants are retained for sensitivity analyses.

## Workflow

| Task | Preferred script | Supporting pooled script | Output |
|---|---|---|---|
| 01 | `01_build_relatedness_metadata_table.R` | — | `output/relatedness/relatedness_master_metadata.csv` |
| 02 | `02_calculate_relatedness_metrics.R` | — | `output/relatedness/ngsremix_relatedness_pairs.csv` |
| 03 | `03_tissue_subsampling_relatedness_location_era_stratified.R` | `03_tissue_subsampling_relatedness_tests.R` | `output/TODO-03-location-era-stratified/`; `output/TODO-03/` |
| 04 | `04_extraction_order_relatedness_location_era_stratified.R` | `04_extraction_order_relatedness_tests.R` | `output/TODO-04-location-era-stratified/`; `output/TODO-04/` |
| 05 | `05_extraction_plate_adjacency_relatedness.R` | — | `output/TODO-05/` |
| 06 | `06_library_plate_relatedness_adjacency.R` | — | `output/TODO-06/` |
| 07 | `07_dilution_plate_relatedness_adjacency.R` | — | `output/TODO-07/` |
| 08 | `08_index_integrity_checks_updated_for_relatedness.R` | — | `output/TODO-08/` |
| 09 | `09_seq_name_integrity_checks_updated_for_relatedness.R` | — | `output/TODO-09/` |
| 10 | `10_decode_file_checks_updated_for_relatedness.R` | — | `output/TODO-10/` |
| 11 | `11_generode_symlink_checks_updated_for_relatedness.R` | — | `output/TODO-11/` |
| 12 | `12_contamination_evidence_summary_location_era_integrated.R` | `12_contamination_evidence_summary_updated_for_relatedness.R` | `output/TODO-12-location-era-integrated/`; `output/TODO-12/` |

## Stratified-analysis behavior

- Era and location are taken from metadata when available and otherwise derived from recognized specimen codes.
- Observed adjacent pairs must belong to the same era and location.
- Permutations preserve processing batch, era, and location.
- Batch-stratum enrichment p-values receive Benjamini–Hochberg FDR correction.
- Person-by-location/era summary tables aggregate evidence across batches while retaining the stratum.
- The integrated task 12 uses the stratified task 03 and 04 outputs plus tasks 05–11.

## Execution notes

- Scripts 01–02 currently reference generated filenames directly under `output/`, while stored files and downstream scripts use `output/relatedness/`.
- Task 05 reports 77 duplicate well records that require review.
- Task 06 has relatedness for 609 of 616 neighboring pairs; task 07 has all 403.
- Task 12 prioritizes 272 of 278 individuals because plate evidence is widespread. Treat this as a specificity warning, not a contamination prevalence estimate.
- Set and document shared random seeds for reproducible permutations.

## Historical scripts

Earlier admixture-based scripts are retained in `scripts/duplicate_scripts/` for provenance. They are not part of the active relatedness workflow.
