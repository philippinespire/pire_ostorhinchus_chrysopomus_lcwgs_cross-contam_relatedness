# Task 07 plan — dilution-plate adjacency

Status: complete and evaluable after specimen-key correction. Implemented in `scripts/07_dilution_plate_relatedness_adjacency.R`.

## Goal

Test whether specimens in neighboring dilution-plate wells have greater pairwise relatedness than expected from their arrangement on the same plate.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`
- `data/Och_SSLibrariesforCapture_metadata.xlsx`

## Method

1. Standardize dilution-plate identifiers and coordinates.
2. Reconcile library specimens to the sample keys used in the pairwise relatedness table.
3. Diagnose invalid, missing, and duplicate wells.
4. Define four-neighbor adjacency within each plate.
5. Compare observed neighbor relatedness with 10,000 within-plate permutations using the fixed seed `123`.
6. Export observed pairs, metrics, null distributions, empirical p-values, diagnostics, and plate maps.

## Output location

- `output/TODO-07/`

## Observed result

Three plates and 403 neighboring well pairs were reconstructed, and all pairs had relatedness data.

- `Och-Mixed_Dilution Plate` had elevated mean and median neighbor relatedness (both unadjusted two-sided `p = 0.00010`).
- `Och-TL2-DilutionPlate` had elevated mean (`p = 0.00010`) and median (`p = 0.04280`) neighbor relatedness and an elevated proportion of pairs at or above 0.125 (`p = 0.00010`).
- `Och-C_DilutionPlate` had a one-sided enrichment p-value of `0.03560` for mean relatedness, but its two-sided p-value was `0.06679`.

Diagnostics still report 127 metadata records with missing or unparsed dilution-plate coordinates. Because libraries should already be indexed at normalization, any spatial association may reflect an upstream process. Results are exploratory pending multiple-testing correction.
