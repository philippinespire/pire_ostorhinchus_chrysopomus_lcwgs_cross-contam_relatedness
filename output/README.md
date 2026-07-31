# Output guide

All files in this directory are generated analysis products. Interpret them with `RESULTS.md` and the corresponding plan in `PLANS/`.

## `relatedness/`

- `relatedness_master_metadata.csv`: specimen metadata indexed to the BAM order used by NGSremix.
- `ngsremix_relatedness_pairs.csv`: named pairwise `k0`, `k1`, `k2`, relatedness, and kinship estimates.

## `TODO-03/` and `TODO-04/`

Tissue-subsampling and extraction-order analyses:

- `*_observed_adjacent_pairs.csv`: relatedness for pairs adjacent in the documented processing order.
- `*_relatedness_adjacency_metrics.csv`: observed group-level statistics.
- `*_relatedness_permutation_summary.csv`: observed values, null summaries, and empirical p-values.
- `*_relatedness_permutation_distributions.csv`: full permutation results.
- `*.png`: observed-versus-null and adjacent-pair visualizations.

## `TODO-05/`, `TODO-06/`, and `TODO-07/`

Extraction-, library-, and dilution-plate analyses:

- `*_observed_neighbor_pairs.csv`: four-neighbor well pairs and matched relatedness.
- `*_relatedness_adjacency_metrics.csv`: observed plate-level statistics and pair coverage.
- `*_relatedness_permutation_summary.csv`: observed values and empirical p-values.
- `*_relatedness_permutation_distributions.csv`: full permutation results.
- `*_counts.csv` and `*_diagnostics.csv`: plate coverage and coordinate problems.
- `*.png`: plate heatmaps, pair distributions, and observed-versus-null plots.

Task 06 and task 07 outputs currently contain zero neighboring pairs with matched relatedness. Their `NA` statistics indicate unavailable data, not evidence of no association.

## `TODO-08/`

Index-pair integrity:

- `index_pair_duplicate_summary.csv`: missing and duplicate counts by pool and run.
- `index_pair_duplicates_by_pool.csv` and `index_pair_duplicates_by_run.csv`: conflict details.
- `index_pair_duplicate_summary.png`: rendered summary.

## `TODO-09/`

Sequencing-name integrity:

- `seq_name_duplicate_summary.csv`: missing and duplicate counts by field and context.
- `seq_name_duplicates_by_pool.csv` and `seq_name_duplicates_by_run.csv`: conflict details.

## `TODO-10/`

Decode-file integrity:

- `decode_file_comparison_summary.csv`: run-level comparison counts.
- `decode_file_unmatched_decode_entries.csv`: mappings present only in decode files.
- `decode_file_missing_expected_entries.csv`: mappings expected from metadata but absent from decode files.
- Duplicate and parsing tables provide additional diagnostics.

## `TODO-11/`

GenErode symlink integrity:

- `generode_symlink_summary.csv`: counts and mismatch rates by era.
- Mismatch, duplicate-link, and unparsed-line tables provide record-level diagnostics.

## `TODO-12/`

Combined screening evidence:

- `contamination_evidence_by_individual.csv`: evidence flags and relatedness summaries for all individuals.
- `contamination_evidence_candidates.csv`: prioritized screening candidates.
- `contamination_evidence_summary.csv`: counts by evidence source.
- `contamination_relatedness_group_tests.csv`: processing groups and plate-level permutation flags.
- `contamination_relatedness_observed_pairs.csv`: contributing observed pairs.
- `contamination_dataset_qc_summary.csv`: integrity-check pass/fail summary.

The term `contamination` in these filenames reflects the screening objective. These outputs are not confirmed contamination classifications.
