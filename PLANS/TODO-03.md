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
4. Use mean lag-1 relatedness residual (observed mean minus permutation mean) as the primary statistic.
5. Apply BH correction across the 12 testable batch-level primary mean tests.
6. Retain median and maximum relatedness as sensitivity summaries without primary FDR claims.
7. Do not calculate, test, or plot proportions above `0.125` or `0.25`.
8. Export observed pairs, metrics, null distributions, empirical p-values, primary q-values, and plots.

## Output location

- `output/TODO-03/`

Small groups, missing pair estimates, duplicate identifiers, and unmatched samples must remain visible in diagnostics.

## Observed result

The corrected analysis retains 241 physically adjacent sequenced pairs and excludes 24 pairs that previously bridged one or more unsequenced tissues. Two of the 12 testable primary mean tests were FDR significant: `2022-02-14|Hunter_Martin` (`q = 0.01440`) and `2022-09-22|John_Schaefer` (`q = 0.01080`).
