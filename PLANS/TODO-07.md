# Task 07 plan — dilution-plate adjacency

Status: executed but not evaluable. Implemented in `scripts/07_dilution_plate_relatedness_adjacency.R`.

## Goal

Test whether specimens in neighboring dilution-plate wells have greater pairwise relatedness than expected from their arrangement on the same plate.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`
- `data/Och_SSLibrariesforCapture_metadata.xlsx`

## Method

1. Standardize dilution-plate identifiers and coordinates.
2. Diagnose invalid, missing, and duplicate wells.
3. Define four-neighbor adjacency within each plate.
4. Compare observed neighbor relatedness with within-plate permutations.
5. Export observed pairs, metrics, null distributions, empirical p-values, diagnostics, and plate maps.

## Output location

- `output/TODO-07/`

Because libraries should already be indexed at normalization, a dilution-plate association may point to an upstream issue rather than contamination introduced during dilution.

## Observed result

Three plates and 403 neighboring well pairs were reconstructed, but zero pairs matched the pairwise relatedness table. All relatedness and permutation statistics are therefore `NA`. Diagnostics also report 127 records with missing or unparsed dilution-plate coordinates.
