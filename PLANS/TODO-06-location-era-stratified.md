# Task 06 extension — library-plate adjacency by location and era

Status: complete. Implemented in `scripts/06_library_plate_relatedness_location_era_stratified.R`.

## Goal

Test whether neighboring library-plate wells have greater pairwise relatedness than expected while reducing confounding from location- and era-associated biological structure.

## Method

1. Standardize plate identifiers, specimen keys, and well coordinates.
2. Assign era and location from metadata or recognized specimen codes.
3. Construct four-neighbor pairs within each plate and location/era stratum.
4. Attach pairwise relatedness and calculate mean, median, maximum, and threshold proportions.
5. Run 10,000 specimen-placement permutations within each plate/location/era stratum using the fixed seed `123`.
6. Calculate empirical enrichment p-values and Benjamini–Hochberg FDR-adjusted q-values.
7. Export observed pairs, null distributions, diagnostics, summaries, and figures.

## Outputs

- `output/TODO-06-location-era-stratified/`

## Interpretation

Six of eight tested plate/location/era strata contained at least one FDR-significant metric. All 587 reconstructed neighboring pairs had relatedness data, and the diagnostics reported no missing coordinates, duplicate wells, missing strata, or individuals absent from the relatedness table. Plate associations remain screening evidence rather than causal proof.
