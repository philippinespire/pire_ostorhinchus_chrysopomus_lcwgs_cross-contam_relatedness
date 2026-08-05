# Task 04 plan — extraction order

Status: complete. Implemented in `scripts/04_extraction_order_relatedness_tests.R`.

## Goal

Test whether specimens adjacent in DNA-extraction order have greater pairwise relatedness than expected under random ordering within the same extraction event.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`

## Method

1. Group samples by extraction date and tube stuffer.
2. Reconstruct the documented extraction order.
3. Look up relatedness for adjacent pairs.
4. Compare observed summaries with 10,000 within-event permutations using the fixed seed `123`.
5. Export observed pairs, metrics, null distributions, empirical p-values, and plots.

Values near `0.125` and `0.25` are descriptive relationship references, not contamination thresholds.

## Output location

- `output/TODO-04/`

Preserve small groups, missing estimates, duplicate identifiers, and unmatched samples in diagnostics.

## Observed result

At least three extraction groups had unadjusted two-sided permutation p-values below 0.05 for a relatedness metric: `2022-09-27|Chandy_Jablonski`, `2022-10-05|Chandy_Jablonski`, and `2022-11-09|John_Schaefer`. These are exploratory because multiple groups and metrics were tested.
