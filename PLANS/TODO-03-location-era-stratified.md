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
4. Run 10,000 order permutations within each batch and location/era stratum using the fixed seed `123`.
5. Use mean lag-1 relatedness residual as the primary statistic and calculate its empirical enrichment and two-sided p-values.
6. Apply Benjamini–Hochberg correction across the 12 testable batch-level primary mean tests.
7. Retain median and maximum relatedness as sensitivity summaries without primary q-values; omit threshold proportions.
8. Aggregate primary mean effects within location/era strata. Calculate each pooled observed value before summing its pair-count weight so multi-batch person/stratum groups retain valid weighted means.
9. Aggregate every permutation across batches within era/location using the number of usable adjacent pairs as weights. Export the panel permutation mean and central 95% null interval.
10. Panel observed-versus-permuted results by era/location and color points by subsampler. Display the panel null mean and 95% interval on the observed-pair figure instead of arbitrary biological-relatedness cutoffs.

## Outputs

- `output/TODO-03-location-era-stratified/`

## Result

All 278 individuals had complete subsampling date, subsampler, era, location, and source-order assignments. Of 350 tissues in the complete source, 72 were omitted from the sequenced analysis. Preserving those source positions excludes 24 post-filter bridges and retains 241 physical sequenced adjacencies.

FDR-significant primary mean batch strata were:

- `2022-02-14 | Hunter_Martin | contemporary | TUM`: mean residual `0.01697` (`q = 0.01440`).
- `2022-09-22 | John_Schaefer | historical | CAN`: mean residual `0.01990` (`q = 0.01080`).

The `2022-02-14 | Hunter_Martin` median result remains a sensitivity result (`p = 0.00160`) without a primary q-value.

After correcting multi-batch weighting, all eight valid subsampler/location/era combinations have pooled estimates. `Hunter_Martin | contemporary | TUM` and `John_Schaefer | historical | CAN` are FDR significant (both `q = 0.00600`).
