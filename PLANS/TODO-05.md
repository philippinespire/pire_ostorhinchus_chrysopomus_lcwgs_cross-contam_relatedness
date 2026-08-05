# Task 05 plan — extraction-plate adjacency

Status: complete pooled sensitivity analysis. Implemented in `scripts/05_extraction_plate_adjacency_relatedness.R`; the preferred extension is documented in `PLANS/TODO-05-location-era-stratified.md`.

## Goal

Test whether specimens in neighboring extraction-plate wells have greater pairwise relatedness than expected from their arrangement on the same plate.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`
- `data/och_extractions_only.xlsx`

## Method

1. Reshape `elution1`–`elution4` plate, row, and column fields into one row per specimen-well record.
2. Validate plate coordinates and report duplicated or missing wells.
3. Define four-neighbor adjacency within each plate.
4. Attach pairwise relatedness to observed neighboring specimens.
5. Run 10,000 specimen-placement permutations within each plate using the fixed seed `123`.
6. Report per-plate observed statistics, empirical p-values, adjacent pairs, diagnostics, and heatmaps.

## Output location

- `output/TODO-05/`

Plate association is supporting evidence only; genuine relatives placed near one another remain a possible explanation.

## Observed result

All seven extraction plates had relatedness values for their observed neighboring pairs. Five plates had an unadjusted enrichment p-value below 0.05 for at least one metric: `Mix-A_005`, `Mix-C_005`, `Mix-C_008`, `Mix-C_010`, and `Och-A_001`.

Diagnostics report 77 duplicate well records. Resolve whether these represent valid repeated records or join duplication before final interpretation.
