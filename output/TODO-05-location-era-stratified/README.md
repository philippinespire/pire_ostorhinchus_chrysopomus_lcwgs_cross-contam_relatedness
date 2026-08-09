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

The revised well-level diagnostics summarize every extraction well's minimum, mean, and maximum relatedness to valid same-location and same-era orthogonal neighbors. Well B3 (`CCAT037`) on `Och-C_002|1 | contemporary | CAT` has three valid neighbors: minimum `0.285165`, mean `0.340844`, and maximum `0.381784`. Elevated values also occur among other wells in the early plate rows, so this descriptive pattern is not confined to B3. This manual-review observation does not change the permutation result for the stratum and does not establish B3 as the driver of an admixture pattern.

## Figures

### Observed versus permuted relatedness

![Extraction-plate observed and permuted relatedness](extraction_plate_location_era_observed_vs_permuted.png)

### Neighbor-pair relatedness

![Extraction-plate neighbor-pair relatedness](extraction_plate_location_era_neighbor_pair_relatedness.png)

The arbitrary `0.125` and `0.25` horizontal reference lines were removed. Points are the observed relatedness values for valid neighboring pairs.

### Maximum-neighbor heatmap

![Extraction-plate maximum-neighbor relatedness heatmap](extraction_plate_location_era_max_neighbor_heatmap.png)

### Mean-neighbor heatmap

![Extraction-plate mean-neighbor relatedness heatmap](extraction_plate_location_era_mean_neighbor_heatmap.png)

### Minimum-neighbor heatmap

![Extraction-plate minimum-neighbor relatedness heatmap](extraction_plate_location_era_min_neighbor_heatmap.png)

All three heatmaps are faceted by `plate | era | location` and use the same fixed `0` to `0.4` fill scale, allowing direct comparison among the minimum, mean, and maximum summaries.

## Tables

- `extraction_plate_location_era_permutation_summary.csv`: observed metrics, null expectations, p-values, q-values, and flags.
- `extraction_plate_location_era_adjacency_metrics.csv`: descriptive metrics by stratum.
- `extraction_plate_location_era_observed_neighbor_pairs.csv`: reconstructed neighboring pairs and relatedness.
- `extraction_plate_location_era_well_neighbor_summary.csv`: valid-neighbor count and minimum, mean, and maximum neighbor relatedness for each reconstructed extraction well.
- `extraction_plate_location_era_permutation_distributions.csv`: permutation distributions.
- `extraction_plate_location_era_counts.csv`: specimen counts by stratum.
- `extraction_plate_location_era_diagnostics.csv`: missing coordinates, duplicate wells, missing strata, and match diagnostics.
