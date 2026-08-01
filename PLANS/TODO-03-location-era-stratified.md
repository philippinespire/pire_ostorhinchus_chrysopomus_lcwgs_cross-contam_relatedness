# Task 03 extension — location/era-stratified tissue subsampling

Status: complete. Implemented in `scripts/03_tissue_subsampling_relatedness_location_era_stratified.R`.

## Rationale

Relatedness may differ naturally among locations and eras. Restricting adjacency comparisons and permutations to a shared location/era stratum reduces the chance that population structure is mistaken for a processing-order effect.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`

## Method

1. Use metadata era/location fields when available; otherwise derive them from recognized specimen codes.
2. Group specimens by subsampling date and subsampler.
3. Retain physically adjacent pairs only when both specimens share an era and location.
4. Permute order within batch and location/era stratum.
5. Calculate empirical enrichment and two-sided p-values.
6. Apply Benjamini–Hochberg correction to enrichment p-values.
7. Aggregate subsampler effects within location/era strata and generate diagnostic figures.

## Outputs

- `output/TODO-03-location-era-stratified/`

## Result

All 278 individuals had complete subsampling date, subsampler, era, and location assignments.

FDR-significant batch strata were:

- `2022-02-14 | Hunter_Martin | contemporary | TUM`: mean (`q = 0.02997`) and median (`q = 0.02398`) adjacent relatedness.
- `2022-09-22 | John_Schaefer | historical | CAN`: mean adjacent relatedness (`q = 0.01199`).

In the pooled subsampler-by-location/era summary, `John_Schaefer | historical | CAN` remained FDR significant.
