# Output guide

All files in this directory are generated analysis products. Each output directory should be interpreted with its README and corresponding plan.

## Core relatedness data

- `relatedness/`: master specimen metadata and named NGSremix pairwise relatedness/kinship estimates.

## Processing-order analyses

- `TODO-03-location-era-stratified/`: preferred tissue-subsampling analysis, stratified by era and location with FDR correction and panel-level permutation reference summaries.
- `TODO-03/`: pooled tissue-subsampling sensitivity analysis.
- `TODO-04-location-era-stratified/`: preferred extraction-order analysis, stratified by era and location with FDR correction and panel-level permutation reference summaries.
- `TODO-04/`: pooled extraction-order sensitivity analysis.

## Plate analyses

- `TODO-04-plate-effect/`: Issue 7 extension linking tube-stuffer identity to two-dimensional extraction-plate adjacency with constrained identity and label permutations.
- `TODO-05-location-era-stratified/`: preferred extraction-plate adjacency analysis within location/era strata with FDR correction, an auditable well-neighbor summary, and comparable minimum/mean/maximum well heatmaps.
- `TODO-05/`: pooled extraction-plate sensitivity analysis.
- `TODO-06-location-era-stratified/`: preferred library-plate adjacency analysis within location/era strata with FDR correction.
- `TODO-06/`: pooled library-plate sensitivity analysis.
- `TODO-07/`: dilution-plate adjacency.

## Integrity checks

- `TODO-08/`: i5+i7 index-pair integrity.
- `TODO-09/`: sequencing-name integrity.
- `TODO-10/`: decode-file integrity.
- `TODO-11/`: GenErode symlink integrity.

## Evidence synthesis

- `TODO-12-location-era-integrated/`: preferred synthesis using stratified task 03–06 results and FDR-aware source summaries.
- `TODO-12/`: pooled sensitivity synthesis.

The integrated synthesis prioritizes 272 of 278 individuals. This near-universal rate indicates limited screening specificity and is not an estimate of contamination prevalence.

## Biological relatedness context

- `TODO-13/`: historical-versus-contemporary background-relatedness comparison with location, NGSremix ancestry, and pair-dependence controls.
