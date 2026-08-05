# Task 06 plan — library-plate adjacency

Status: complete pooled sensitivity analysis after specimen-key correction. Implemented in `scripts/06_library_plate_relatedness_adjacency.R`; the preferred extension is documented in `PLANS/TODO-06-location-era-stratified.md`.

## Goal

Test whether specimens in neighboring library-plate wells have greater pairwise relatedness than expected from their arrangement on the same plate.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`
- `data/Och_SSLibrariesforCapture_metadata.xlsx`

## Method

1. Standardize library-plate identifiers and coordinates.
2. Reconcile library specimens to the sample keys used in the pairwise relatedness table.
3. Diagnose invalid, missing, and duplicate wells.
4. Define four-neighbor adjacency within each plate.
5. Compare observed neighbor relatedness with 10,000 within-plate permutations using the fixed seed `123`.
6. Export observed pairs, metrics, null distributions, empirical p-values, diagnostics, and plate maps.

## Output location

- `output/TODO-06/`

## Observed result

Six plates and 616 neighboring well pairs were reconstructed. Relatedness was available for 609 pairs: four pairs were missing on `PIRE-C_Libraries-Apr2023-1` and three on `PIRE-C_LibrariesforCapture_Jan2023-2`.

Every plate had at least one unadjusted two-sided permutation p-value below 0.05. Mean and/or median neighbor relatedness was elevated on all six plates. `PIRE-C_Libraries-Apr2023-1` also had an elevated proportion of neighbor pairs with relatedness at or above 0.25.

These results are exploratory because multiple plates and metrics were tested without adjustment. Interpret plate-level associations alongside extraction history and pair-level evidence.
