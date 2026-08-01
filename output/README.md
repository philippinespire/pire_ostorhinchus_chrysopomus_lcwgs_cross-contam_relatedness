# Output guide

All files in this directory are generated analysis products. Each output directory should be interpreted with its README and corresponding plan.

## Core relatedness data

- `relatedness/`: master specimen metadata and named NGSremix pairwise relatedness/kinship estimates.

## Processing-order analyses

- `TODO-03-location-era-stratified/`: preferred tissue-subsampling analysis, stratified by era and location with FDR correction.
- `TODO-03/`: pooled tissue-subsampling sensitivity analysis.
- `TODO-04-location-era-stratified/`: preferred extraction-order analysis, stratified by era and location with FDR correction.
- `TODO-04/`: pooled extraction-order sensitivity analysis.

## Plate analyses

- `TODO-05/`: extraction-plate adjacency.
- `TODO-06/`: library-plate adjacency.
- `TODO-07/`: dilution-plate adjacency.

## Integrity checks

- `TODO-08/`: i5+i7 index-pair integrity.
- `TODO-09/`: sequencing-name integrity.
- `TODO-10/`: decode-file integrity.
- `TODO-11/`: GenErode symlink integrity.

## Evidence synthesis

- `TODO-12-location-era-integrated/`: preferred synthesis using stratified task 03 and 04 results and FDR-aware source summaries.
- `TODO-12/`: pooled sensitivity synthesis.

The preferred integrated synthesis prioritizes 272 of 278 individuals. This near-universal rate indicates limited screening specificity and is not an estimate of contamination prevalence.
