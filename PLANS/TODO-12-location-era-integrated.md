# Task 12 extension — location/era-integrated synthesis

Status: complete. Implemented in `scripts/12_contamination_evidence_summary_location_era_integrated.R`.

## Goal

Integrate the location/era-stratified task 03 and 04 results with plate analyses, integrity checks, relatedness thresholds, and laboratory notes.

## Inputs

- `output/relatedness/`
- `output/TODO-03-location-era-stratified/`
- `output/TODO-04-location-era-stratified/`
- `output/TODO-05/` through `output/TODO-11/`

## Method

1. Use stratified, FDR-aware processing-order results.
2. Combine pairwise and group-level evidence with extraction, library, and dilution-plate results.
3. Map index, sequencing-name, decode, symlink, and laboratory-note evidence to individuals.
4. Generate individual evidence, candidate, group-test, pair, source-summary, and QC tables.

## Outputs

- `output/TODO-12-location-era-integrated/`

## Result

The integrated synthesis includes 278 individuals, prioritizes 272 candidates, and labels 161 as high priority. Compared with the pooled synthesis, tissue-subsampling evidence decreases from 83 to 65 individuals, extraction-order evidence decreases from 74 to 15, and high-priority candidates decrease from 175 to 161.

The source summary reports 2 FDR-significant tissue strata, 1 extraction-order stratum, 6 extraction-plate strata, 6 library-plate strata, and 3 dilution plates.

Because plate evidence is widespread, the 272-candidate result has limited specificity and must not be interpreted as contamination prevalence.
