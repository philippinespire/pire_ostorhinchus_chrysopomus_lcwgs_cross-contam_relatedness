# Task 04 plan — extraction order

Status: implemented in `scripts/04_extraction_order_relatedness_tests.R`.

## Goal

Test whether specimens adjacent in DNA-extraction order have greater pairwise relatedness than expected under random ordering within the same extraction event.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`

## Method

1. Group samples by extraction date and tube stuffer.
2. Reconstruct the documented extraction order.
3. Look up relatedness for adjacent pairs.
4. Compare observed summaries with at least 1,000 within-event permutations.
5. Export observed pairs, metrics, null distributions, empirical p-values, and plots.

Values near `0.125` and `0.25` are descriptive relationship references, not contamination thresholds.

## Output location

- `output/TODO-04/`

Preserve small groups, missing estimates, duplicate identifiers, and unmatched samples in diagnostics.
