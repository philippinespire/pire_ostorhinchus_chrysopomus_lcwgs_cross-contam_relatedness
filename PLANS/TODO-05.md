# Task 05 plan — extraction-plate adjacency

Status: planned. The existing task 05 script is admixture-based and requires conversion.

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
5. Shuffle specimen placement within each plate to form a permutation baseline.
6. Report per-plate observed statistics, empirical p-values, adjacent pairs, diagnostics, and heatmaps.

## Planned output location

- `output/TODO-05/`

Plate association is supporting evidence only; genuine relatives placed near one another remain a possible explanation.
