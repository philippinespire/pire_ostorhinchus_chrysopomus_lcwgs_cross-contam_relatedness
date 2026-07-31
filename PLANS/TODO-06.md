# Task 06 plan — library-plate adjacency

Status: executed but not evaluable. Implemented in `scripts/06_library_plate_relatedness_adjacency.R`.

## Goal

Test whether specimens in neighboring library-plate wells have greater pairwise relatedness than expected from their arrangement on the same plate.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`
- `data/Och_SSLibrariesforCapture_metadata.xlsx`

## Method

1. Standardize `Library Plate`, row, and column fields.
2. Diagnose invalid, missing, and duplicate wells.
3. Define four-neighbor adjacency within each plate.
4. Compare observed neighbor relatedness with within-plate permutations.
5. Export observed pairs, per-plate metrics, null distributions, empirical p-values, diagnostics, and plate maps.

## Output location

- `output/TODO-06/`

Interpret any signal with extraction history and index assignments to identify the most plausible processing stage.

## Observed result

Six plates and 616 neighboring well pairs were reconstructed, but zero pairs matched the pairwise relatedness table. All relatedness and permutation statistics are therefore `NA`. Reconcile the library-metadata identifiers with the relatedness keys and rerun this task.
