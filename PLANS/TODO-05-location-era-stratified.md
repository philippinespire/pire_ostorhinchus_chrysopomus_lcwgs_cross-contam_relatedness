# Task 05 extension — extraction-plate adjacency by location and era

Status: complete. Implemented in `scripts/05_extraction_plate_relatedness_location_era_stratified.R`.

## Goal

Test whether neighboring extraction-plate wells have greater pairwise relatedness than expected while reducing confounding from location- and era-associated biological structure.

## Method

1. Reshape extraction-plate metadata into specimen-well records and validate coordinates.
2. Assign era and location from metadata or recognized specimen codes.
3. Construct four-neighbor pairs within each plate and location/era stratum.
4. Attach pairwise relatedness and calculate mean, median, maximum, and threshold proportions.
5. Run 10,000 specimen-placement permutations within each plate/location/era stratum using the fixed seed `123`.
6. Calculate empirical enrichment p-values and Benjamini–Hochberg FDR-adjusted q-values.
7. Summarize each reconstructed well's valid-neighbor count and minimum, mean, and maximum neighbor relatedness.
8. Export observed pairs, null distributions, diagnostics, summaries, and figures. Well heatmaps are faceted by plate, era, and location and share a fixed `0` to `0.4` fill scale.

## Outputs

- `output/TODO-05-location-era-stratified/`

## Interpretation

Six of eight tested plate/location/era strata contained at least one FDR-significant metric. The `Och-A_001 | historical | TUM` median remained significant, while its mean q-value increased from `0.04995` to `0.05639`. These spatial associations are screening evidence, not proof of contamination. The 77 duplicate wells and 1,065 records without usable plate coordinates must be understood before final interpretation.

The minimum, mean, and maximum well-level heatmaps are descriptive diagnostics and do not add inferential tests. On `Och-C_002|1 | contemporary | CAT`, B3 (`CCAT037`) has three valid neighbors with minimum `0.285165`, mean `0.340844`, and maximum `0.381784` relatedness. Other elevated values in the early plate rows show that the local pattern is not confined to B3.
