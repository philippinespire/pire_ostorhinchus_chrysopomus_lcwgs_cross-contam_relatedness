# Task 04 plate-effect extension — tube stuffer and 2D adjacency

Status: complete. Implemented in `scripts/04_extraction_plate_tube_stuffer_2d_adjacency.R`.

## Rationale

The primary task 04 analysis tests one-dimensional adjacency in inferred extraction order. Task 05 tests two-dimensional orthogonal adjacency on extraction plates but does not test whether that signal aligns with tube-stuffer assignments. This extension combines the audited task 05 neighbor graph with task 04 tube-stuffer metadata.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`
- `output/TODO-05-location-era-stratified/extraction_plate_location_era_observed_neighbor_pairs.csv`

Task 05 must therefore be completed before this extension is run.

## Method

1. Reuse the 397 same-location and same-era orthogonal neighbor pairs reconstructed by task 05, preserving its duplicate-well resolution.
2. Attach extraction date and tube-stuffer identity to both endpoints of every pair.
3. Treat mean relatedness among same-stuffer neighbors as the primary genetic metric.
4. Hold the observed plate geometry and tube-stuffer-by-well layout fixed while permuting specimen identities within plate, era, location, and extraction date 10,000 times using seed `123`.
5. Apply Benjamini–Hochberg correction across the seven multi-stuffer plate/location/era strata. Retain the single-stuffer stratum descriptively, but exclude it from the Issue 7 testing family.
6. As secondary analyses, compare same- versus different-stuffer mean relatedness and permute tube-stuffer labels to test spatial clustering of the processing-person layout.
7. Calculate person-specific same-stuffer effects and apply BH across person/plate strata with at least two within-person edges on multi-stuffer plates.

## Results

All 397 task 05 neighbor pairs had complete tube-stuffer and extraction-date metadata. Of these, 373 (`93.95%`) joined wells handled by the same person and 24 crossed tube-stuffer boundaries.

Two of seven multi-stuffer strata had FDR-significant primary same-stuffer neighbor enrichment:

- `Mix-A_005|1 | historical | CAN`: observed mean `0.11097`, permutation mean `0.09814`, `p = 0.01020`, `q = 0.03570`.
- `Och-A_001|1 | historical | CAT`: observed mean `0.05897`, permutation mean `0.05095`, `p = 0.00590`, `q = 0.03570`.

`Och-A_001|1 | historical | TUM` was nominally enriched (`p = 0.02520`) but did not pass FDR correction (`q = 0.05879`).

Tube-stuffer assignments were strongly spatially clustered in all seven multi-stuffer strata (`q = 0.00010` for each): observed same-stuffer adjacency proportions ranged from `0.9032` to `0.9565`, compared with permutation means from `0.3248` to `0.5189`.

No same-minus-different-stuffer relatedness contrast and no person-specific effect passed FDR correction. Because only 24 edges crossed tube-stuffer boundaries, those comparisons are low-powered. The extension remains separate from task 12 because it overlaps the extraction-plate evidence already contributed by task 05.

## Outputs

- `output/TODO-04-plate-effect/`

## Limitations

The analysis inherits task 05's reconstructed plate subset and its diagnostics: 77 duplicate well records and 1,065 metadata records without usable plate coordinates. The spatial clustering result primarily documents how work was divided across plates; it is not itself evidence of contamination.
