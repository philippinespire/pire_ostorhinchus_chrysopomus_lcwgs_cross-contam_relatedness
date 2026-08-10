# Scripts

Run scripts from the repository root. The location/era-stratified variants are preferred for tasks 03–06; pooled variants are retained for sensitivity analyses. Task 12 integrates the stratified task 03–06 results.

## Quick start

Install the required R packages once:

```r
install.packages(c("tidyverse", "readxl", "janitor"))
```

Then run one of the workflow profiles from the repository root:

| Profile | Command | Purpose |
|---|---|---|
| Preferred | `Rscript scripts/run_relatedness_workflow.R` | Run the complete preferred analysis, integrity checks, synthesis, context analysis, and neighboring-well histograms. |
| Core | `Rscript scripts/run_relatedness_workflow.R --profile=core` | Build the master metadata and pairwise relatedness tables only. |
| Integrity | `Rscript scripts/run_relatedness_workflow.R --profile=integrity` | Run tasks 08–11 only, using the repository's existing inputs. |
| Full | `Rscript scripts/run_relatedness_workflow.R --profile=full` | Run the preferred workflow and the pooled task 03–06 and task 12 sensitivity analyses. |

The driver stops with a useful message when it is launched outside the repository root, a required package is missing, or a workflow script cannot be found. Each script runs in a separate R environment. The preferred and full profiles include 10,000-permutation analyses and can take substantially longer than the core or integrity profiles.

## Workflow

| Task | Preferred script | Supporting pooled script | Output |
|---|---|---|---|
| 01 | `01_build_relatedness_metadata_table.R` | — | `output/relatedness/relatedness_master_metadata.csv` |
| 02 | `02_calculate_relatedness_metrics.R` | — | `output/relatedness/ngsremix_relatedness_pairs.csv` |
| 03 | `03_tissue_subsampling_relatedness_location_era_stratified.R` | `03_tissue_subsampling_relatedness_tests.R` | `output/TODO-03-location-era-stratified/`; `output/TODO-03/` |
| 04 | `04_extraction_order_relatedness_location_era_stratified.R` | `04_extraction_order_relatedness_tests.R` | `output/TODO-04-location-era-stratified/`; `output/TODO-04/` |
| 05 | `05_extraction_plate_relatedness_location_era_stratified.R` | `05_extraction_plate_adjacency_relatedness.R` | `output/TODO-05-location-era-stratified/`; `output/TODO-05/` |
| 04/05 extension | `04_extraction_plate_tube_stuffer_2d_adjacency.R` | — | `output/TODO-04-plate-effect/` |
| 06 | `06_library_plate_relatedness_location_era_stratified.R` | `06_library_plate_relatedness_adjacency.R` | `output/TODO-06-location-era-stratified/`; `output/TODO-06/` |
| 07 | `07_dilution_plate_relatedness_adjacency.R` | — | `output/TODO-07/` |
| 08 | `08_index_integrity_checks_updated_for_relatedness.R` | — | `output/TODO-08/` |
| 09 | `09_seq_name_integrity_checks_updated_for_relatedness.R` | — | `output/TODO-09/` |
| 10 | `10_decode_file_checks_updated_for_relatedness.R` | — | `output/TODO-10/` |
| 11 | `11_generode_symlink_checks_updated_for_relatedness.R` | — | `output/TODO-11/` |
| 12 | `12_contamination_evidence_summary_location_era_integrated.R` | `12_contamination_evidence_summary_updated_for_relatedness.R` | `output/TODO-12-location-era-integrated/`; `output/TODO-12/` |
| 13 | `13_historical_vs_contemporary_relatedness.R` | — | `output/TODO-13/` |
| 14 | `14_plate_neighbor_relatedness_histograms.R` | — | `output/plate-neighbor-relatedness-histograms/` |

## Stratified-analysis behavior

- Era and location are taken from metadata when available and otherwise derived from recognized specimen codes.
- Observed adjacent pairs must belong to the same era and location.
- Task 03 establishes adjacency from all 350 tissues in `data/och_extractions_only.xlsx` before restricting to sequenced individuals, so omitted tissues cannot be bridged.
- Task 03 treats observed minus permuted mean lag-1 relatedness as its primary effect, applies BH across the 12 testable batch-level mean tests, and labels median/maximum results as sensitivity summaries. It does not calculate threshold proportions.
- Permutations preserve processing batch, era, and location.
- All active task 03–07 analyses use 10,000 permutations and the shared random seed `123`.
- Batch-stratum enrichment p-values receive Benjamini–Hochberg FDR correction.
- Person-by-location/era summary tables aggregate evidence across batches while retaining the stratum.
- Task 03 and 04 observed-versus-permuted figures facet by era/location and color points by processing person. Observed-pair figures show a solid panel permutation mean and a shaded 2.5th-to-97.5th-percentile null band, with the underlying summaries exported as CSV files.
- Plate analyses preserve plate identity while testing neighboring wells within location/era strata. Task 05 also exports each well's valid-neighbor count plus minimum, mean, and maximum relatedness, and displays the three metrics in plate/era/location-labeled heatmaps with a shared `0` to `0.4` scale.
- The Issue 7 task 04/05 extension must run after stratified task 05. It holds the observed tube-stuffer-by-well layout fixed, permutes specimen identities within plate/era/location/date, and applies BH to the primary same-stuffer neighbor mean across seven multi-stuffer strata. A separate label permutation tests spatial clustering.
- Both task 12 variants use only task 03's primary mean FDR result for tissue-subsampling evidence; the integrated task 12 otherwise uses stratified task 03–06 outputs plus pooled task 07 and tasks 08–11.

## Historical-versus-contemporary behavior

- Task 13 derives marginal K = 3 ancestry proportions from the NGSremix paired-ancestry coefficients.
- The primary test is restricted to TUM K2, the only location-by-dominant-ancestry group containing both eras.
- Relatedness is adjusted for continuous pairwise ancestry distance before individual era labels are permuted 10,000 times.
- The CAT/TUM model is retained as sensitivity evidence because CAT ancestry affiliation and era do not overlap.
- BUR and CAN are displayed descriptively and excluded from inferential era contrasts.

## Execution notes

- Scripts 01–02 create and use the canonical `output/relatedness/` directory for the master metadata and pairwise relatedness tables.
- Stratified task 05 reports 77 duplicate well records and 1,065 records without usable plate coordinates; both require review.
- The Issue 7 plate-effect extension uses all 397 task 05 neighbor pairs, including 373 same-stuffer and 24 different-stuffer pairs. It is not integrated into task 12 because it overlaps task 05 evidence.
- Stratified task 06 has relatedness for all 587 reconstructed neighboring pairs; task 07 has all 403.
- Corrected task 03 retains 241 physical sequenced adjacencies and prevents 24 post-filter bridges.
- Task 12 prioritizes 272 of 278 individuals because plate evidence is widespread. Treat this as a specificity warning, not a contamination prevalence estimate.
- The 10,000-permutation outputs were regenerated with the documented shared seed `123`.

## Historical scripts

Earlier admixture-based scripts are retained in `scripts/duplicate_scripts/` for provenance. They are not part of the active relatedness workflow.
