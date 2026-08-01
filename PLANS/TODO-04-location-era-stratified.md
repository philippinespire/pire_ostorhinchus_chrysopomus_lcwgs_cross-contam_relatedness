# Task 04 extension — location/era-stratified extraction order

Status: complete. Implemented in `scripts/04_extraction_order_relatedness_location_era_stratified.R`.

## Rationale

Relatedness may differ naturally among locations and eras. Restricting adjacency comparisons and permutations to a shared location/era stratum reduces the chance that population structure is mistaken for an extraction-order effect.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`

## Method

1. Use metadata era/location fields when available; otherwise derive them from recognized specimen codes.
2. Group specimens by extraction date and tube stuffer.
3. Retain physically adjacent pairs only when both specimens share an era and location.
4. Permute order within batch and location/era stratum.
5. Calculate empirical enrichment and two-sided p-values.
6. Apply Benjamini–Hochberg correction to enrichment p-values.
7. Aggregate tube-stuffer effects within location/era strata and generate diagnostic figures.

## Outputs

- `output/TODO-04-location-era-stratified/`

## Result

All 278 individuals had complete extraction date, tube-stuffer, era, and location assignments.

FDR-significant batch strata were:

- `2022-10-05 | Chandy_Jablonski | historical | CAN`: mean adjacent relatedness (`q = 0.04795`).
- `2022-11-09 | John_Schaefer | historical | TUM`: mean adjacent relatedness (`q = 0.01598`).

Both effects remained significant in the pooled tube-stuffer-by-location/era summaries.
