# Output guide

All files in this directory are generated analysis products. Interpret them with `RESULTS.md`, the corresponding plan in `PLANS/`, and each output subdirectory's README.

## `relatedness/`

- `relatedness_master_metadata.csv`: specimen metadata indexed to the BAM order used by NGSremix.
- `ngsremix_relatedness_pairs.csv`: named pairwise `k0`, `k1`, `k2`, relatedness, and kinship estimates.

## `TODO-03/` and `TODO-04/`

Tissue-subsampling and extraction-order analyses. Each directory contains observed adjacent pairs, group metrics, permutation summaries/distributions, figures, and a README.

## `TODO-05/`, `TODO-06/`, and `TODO-07/`

Extraction-, library-, and dilution-plate analyses. Each directory contains four-neighbor pairs, plate metrics, permutation summaries/distributions, coordinate diagnostics, figures, and a README.

- Task 06 contains relatedness for 609 of 616 neighboring pairs.
- Task 07 contains relatedness for all 403 neighboring pairs.
- Updated task 06–07 permutation results feed into task 12.

## `TODO-08/` through `TODO-11/`

Index-pair, sequencing-name, decode-file, and GenErode-symlink integrity checks. See each subdirectory README for findings and table descriptions.

## `TODO-12/`

Combined screening evidence:

- `contamination_evidence_by_individual.csv`: evidence flags and relatedness summaries for all individuals.
- `contamination_evidence_candidates.csv`: prioritized screening candidates.
- `contamination_evidence_summary.csv`: counts by evidence source.
- `contamination_relatedness_group_tests.csv`: processing groups and plate-level permutation flags.
- `contamination_relatedness_observed_pairs.csv`: contributing observed pairs.
- `contamination_dataset_qc_summary.csv`: integrity-check pass/fail summary.

The current synthesis prioritizes 272 of 278 individuals. This near-universal rate indicates limited screening specificity and is not an estimate of contamination prevalence.
