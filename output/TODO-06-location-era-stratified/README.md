# Task 06 — library-plate adjacency by location and era

This preferred analysis tests whether specimens in neighboring library-plate wells are more related than expected across 10,000 placement permutations within the same plate, era, and location using the fixed seed `123`. Benjamini–Hochberg q-values control the false discovery rate across tested strata for each metric.

## Result summary

Eight plate/location/era strata were tested. Six contained at least one FDR-significant enrichment:

- `Och-ACan_LCWGS-libraries | historical | CAN`.
- `Och-A_RedoLibraries | historical | CAT`.
- `Och-A_RedoLibraries | historical | TUM`.
- `Och-CBur_LCWGS-libraries | contemporary | BUR`.
- `PIRE-C_Libraries-Apr2023-1 | contemporary | CAT`.
- `PIRE-C_LibrariesforCapture_Jan2023-2 | contemporary | TUM`.

The historical CAT and TUM strata from `PIRE-A_LibrariesforCapture_Jan2023-2` were not FDR significant.

All 587 reconstructed neighboring pairs had relatedness data. Diagnostics report no missing coordinates, duplicate wells, missing era/location assignments, or plate individuals absent from the relatedness data. The observed associations are evidence for follow-up, not proof of contamination.

## Figures

### Observed versus permuted relatedness

![Library-plate observed and permuted relatedness](library_plate_location_era_observed_vs_permuted.png)

### Neighbor-pair relatedness

![Library-plate neighbor-pair relatedness](library_plate_location_era_neighbor_pair_relatedness.png)

### Maximum-neighbor heatmap

![Library-plate maximum-neighbor relatedness heatmap](library_plate_location_era_max_neighbor_heatmap.png)

## Tables

- `library_plate_location_era_permutation_summary.csv`: observed metrics, null expectations, p-values, q-values, and flags.
- `library_plate_location_era_adjacency_metrics.csv`: descriptive metrics by stratum.
- `library_plate_location_era_observed_neighbor_pairs.csv`: reconstructed neighboring pairs and relatedness.
- `library_plate_location_era_permutation_distributions.csv`: permutation distributions.
- `library_plate_location_era_counts.csv`: specimen counts by stratum.
- `library_plate_location_era_diagnostics.csv`: coordinate, duplicate, stratum, and relatedness-match diagnostics.
