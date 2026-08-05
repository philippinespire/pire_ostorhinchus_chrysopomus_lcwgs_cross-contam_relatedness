# Task 05 — extraction-plate adjacency by location and era

This preferred analysis tests whether specimens in neighboring extraction-plate wells are more related than expected across 10,000 placement permutations within the same plate, era, and location using the fixed seed `123`. Benjamini–Hochberg q-values control the false discovery rate across tested strata for each metric.

## Result summary

Eight plate/location/era strata were tested. Six contained at least one FDR-significant enrichment:

- `Mix-A_005 | historical | CAN`: mean and median.
- `Mix-C_005 | contemporary | TUM`: mean and median.
- `Mix-C_008 | contemporary | TUM`: median.
- `Mix-C_010 | contemporary | CAT`: median.
- `Och-A_001 | historical | CAT`: mean and median.
- `Och-A_001 | historical | TUM`: median.

`Och-C_001 | contemporary | BUR` and `Och-C_002 | contemporary | CAT` were not FDR significant. The `Och-A_001 | historical | TUM` mean result remained nominally significant, but its q-value increased from `0.04995` to `0.05639`.

Diagnostics report no missing era/location assignments or plate individuals absent from the relatedness data. They also identify 77 duplicate well records and 1,065 metadata records without usable plate coordinates. Results apply to the reconstructed plate subset and should not be interpreted as contamination prevalence.

## Figures

### Observed versus permuted relatedness

![Extraction-plate observed and permuted relatedness](extraction_plate_location_era_observed_vs_permuted.png)

### Neighbor-pair relatedness

![Extraction-plate neighbor-pair relatedness](extraction_plate_location_era_neighbor_pair_relatedness.png)

### Maximum-neighbor heatmap

![Extraction-plate maximum-neighbor relatedness heatmap](extraction_plate_location_era_max_neighbor_heatmap.png)

## Tables

- `extraction_plate_location_era_permutation_summary.csv`: observed metrics, null expectations, p-values, q-values, and flags.
- `extraction_plate_location_era_adjacency_metrics.csv`: descriptive metrics by stratum.
- `extraction_plate_location_era_observed_neighbor_pairs.csv`: reconstructed neighboring pairs and relatedness.
- `extraction_plate_location_era_permutation_distributions.csv`: permutation distributions.
- `extraction_plate_location_era_counts.csv`: specimen counts by stratum.
- `extraction_plate_location_era_diagnostics.csv`: missing coordinates, duplicate wells, missing strata, and match diagnostics.
