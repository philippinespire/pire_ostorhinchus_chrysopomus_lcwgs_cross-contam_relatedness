# Task 03 plan — tissue-subsampling order

Status: complete. Implemented in `scripts/03_tissue_subsampling_relatedness_tests.R`.

## Goal

Test whether specimens adjacent in tissue-subsampling order have greater pairwise relatedness than expected under random ordering within the same event.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`

## Method

1. Group samples by subsampling date and subsampler.
2. Reconstruct the documented order without inventing an order for missing identifiers.
3. Look up relatedness for each adjacent pair.
4. Compare observed summaries with at least 1,000 within-event permutations.
5. Export observed pairs, metrics, null distributions, empirical p-values, and plots.

Values near `0.125` and `0.25` may be displayed as approximate relationship references but are not contamination thresholds.

## Output location

- `output/TODO-03/`

Small groups, missing pair estimates, duplicate identifiers, and unmatched samples must remain visible in diagnostics.

## Observed result

At least two subsampling groups had unadjusted two-sided permutation p-values below 0.05 for a relatedness metric: `2022-02-14|Hunter_Martin` and `2022-09-22|John_Schaefer`. These are exploratory because multiple groups and metrics were tested.
