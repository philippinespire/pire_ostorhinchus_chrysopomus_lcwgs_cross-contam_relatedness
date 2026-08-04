# Task 05 extension — extraction-plate adjacency by location and era

Status: complete. Implemented in `scripts/05_extraction_plate_relatedness_location_era_stratified.R`.

## Goal

Test whether neighboring extraction-plate wells have greater pairwise relatedness than expected while reducing confounding from location- and era-associated biological structure.

## Method

1. Reshape extraction-plate metadata into specimen-well records and validate coordinates.
2. Assign era and location from metadata or recognized specimen codes.
3. Construct four-neighbor pairs within each plate and location/era stratum.
4. Attach pairwise relatedness and calculate mean, median, maximum, and threshold proportions.
5. Permute specimen placement within each plate/location/era stratum.
6. Calculate empirical enrichment p-values and Benjamini–Hochberg FDR-adjusted q-values.
7. Export observed pairs, null distributions, diagnostics, summaries, and figures.

## Outputs

- `output/TODO-05-location-era-stratified/`

## Interpretation

Six of eight tested plate/location/era strata contained at least one FDR-significant metric. These spatial associations are screening evidence, not proof of contamination. The 77 duplicate wells and 1,065 records without usable plate coordinates must be understood before final interpretation.
