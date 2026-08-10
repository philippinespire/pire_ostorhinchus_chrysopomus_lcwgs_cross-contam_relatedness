# Task 04 extension — location/era-stratified extraction order

Status: complete. Implemented in `scripts/04_extraction_order_relatedness_location_era_stratified.R`.

The complementary two-dimensional extraction-plate/tube-stuffer analysis requested in Issue 7 is documented in `PLANS/TODO-04-plate-effect.md`.

## Rationale

Relatedness may differ naturally among locations and eras. Restricting adjacency comparisons and permutations to a shared location/era stratum reduces the chance that population structure is mistaken for an extraction-order effect.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`

## Method

1. Use metadata era/location fields when available; otherwise derive them from recognized specimen codes.
2. Group specimens by extraction date and tube stuffer.
3. Retain physically adjacent pairs only when both specimens share an era and location.
4. Run 10,000 order permutations within each batch and location/era stratum using the fixed seed `123`.
5. Calculate empirical enrichment and two-sided p-values.
6. Apply Benjamini–Hochberg correction to enrichment p-values.
7. Aggregate tube-stuffer effects within location/era strata. Calculate each pooled observed value before summing its pair-count weight so multi-batch person/stratum groups retain valid weighted means.
8. Aggregate every permutation across batches within era/location using the number of usable adjacent pairs as weights. Export the panel permutation mean and central 95% null interval.
9. Panel observed-versus-permuted results by era/location and color points by tube stuffer. Replace the arbitrary `0.125` and `0.25` lines in the observed-pair figure with the panel null mean and 95% interval.

## Outputs

- `output/TODO-04-location-era-stratified/`

## Result

All 278 individuals had complete extraction date, tube-stuffer, era, and location assignments.

The only FDR-significant batch stratum was `2022-11-09 | John_Schaefer | historical | TUM` for mean adjacent relatedness (`q = 0.02720`). It remained significant after correcting all 15 pooled tube-stuffer/location/era combinations (`q = 0.02550`).

The `2022-10-05 | Chandy_Jablonski | historical | CAN` mean result remained nominally significant (`p = 0.00970`) but its q-value increased from `0.04795` with 1,000 permutations to `0.07759` with 10,000.
