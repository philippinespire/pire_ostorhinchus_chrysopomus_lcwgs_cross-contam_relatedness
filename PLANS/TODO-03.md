# Task 03 plan — tissue-subsampling order

Status: complete. Implemented in `scripts/03_tissue_subsampling_relatedness_tests.R`.

## Goal

Test whether specimens adjacent in tissue-subsampling order have greater pairwise relatedness than expected under random ordering within the same event.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`
- `data/och_extractions_only.xlsx`

## Method

1. Reconstruct specimen-number order within date, subsampler, and population groups from the complete 350-tissue source table.
2. Define physical adjacency before restricting to sequenced individuals, so an omitted tissue breaks adjacency rather than joining its neighbors.
3. Retain only source-adjacent pairs whose endpoints both have relatedness data.
4. Compare observed summaries with 10,000 within-event permutations using the fixed seed `123`.
5. Export observed pairs, metrics, null distributions, empirical p-values, and plots.

Values near `0.125` and `0.25` may be displayed as approximate relationship references but are not contamination thresholds.

## Output location

- `output/TODO-03/`

Small groups, missing pair estimates, duplicate identifiers, and unmatched samples must remain visible in diagnostics.

## Observed result

The corrected analysis retains 241 physically adjacent sequenced pairs and excludes 24 pairs that previously bridged one or more unsequenced tissues. At least two subsampling groups have unadjusted two-sided permutation p-values below 0.05 for a relatedness metric: `2022-02-14|Hunter_Martin` and `2022-09-22|John_Schaefer`. These are exploratory because multiple groups and metrics were tested.
