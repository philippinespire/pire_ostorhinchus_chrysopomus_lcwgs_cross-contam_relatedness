# Task 03 extension — location/era-stratified tissue subsampling

Status: complete. Implemented in `scripts/03_tissue_subsampling_relatedness_location_era_stratified.R`.

## Rationale

Relatedness may differ naturally among locations and eras. Restricting adjacency comparisons and permutations to a shared location/era stratum reduces the chance that population structure is mistaken for a processing-order effect.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`
- `data/och_extractions_only.xlsx`

## Method

1. Reconstruct specimen-number order within date, subsampler, and population groups from the complete 350-tissue source table.
2. Define adjacency before restricting to sequenced individuals, so an omitted tissue breaks adjacency.
3. Retain source-adjacent sequenced pairs only when both specimens share an era and location.
4. Permute order within batch and location/era stratum.
5. Calculate empirical enrichment and two-sided p-values.
6. Apply Benjamini–Hochberg correction to enrichment p-values.
7. Aggregate subsampler effects within location/era strata and generate diagnostic figures.

## Outputs

- `output/TODO-03-location-era-stratified/`

## Result

All 278 individuals had complete subsampling date, subsampler, era, location, and source-order assignments. Of 350 tissues in the complete source, 72 were omitted from the sequenced analysis. Preserving those source positions excludes 24 post-filter bridges and retains 241 physical sequenced adjacencies.

FDR-significant batch strata were:

- `2022-02-14 | Hunter_Martin | contemporary | TUM`: mean and median adjacent relatedness (both `q = 0.02398`).
- `2022-09-22 | John_Schaefer | historical | CAN`: mean adjacent relatedness (`q = 0.01199`).

In the pooled subsampler-by-location/era summary, `John_Schaefer | historical | CAN` remained FDR significant.
