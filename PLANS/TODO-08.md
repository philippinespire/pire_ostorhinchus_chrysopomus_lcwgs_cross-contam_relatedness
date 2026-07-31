# Task 08 plan — index-pair integrity

Status: complete. Implemented in `scripts/08_index_integrity_checks_updated_for_relatedness.R`.

## Goal

Identify duplicate or missing i5+i7 index combinations within the same sequencing context and connect conflicts to affected samples and relatedness pairs.

## Inputs

- `data/Och_SSLibrariesforCapture_metadata.xlsx`
- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`

## Method

1. Preserve original library, pool, run, i5, and i7 values.
2. Define the applicable test-lane and full-lane sequencing contexts.
3. Detect duplicate index pairs within each context.
4. Report missing indexes separately from duplicates.
5. Map affected libraries to specimens and retrieve pairwise relatedness among conflicts.

## Output location

- `output/TODO-08/`

A duplicate index pair is a technical conflict; relatedness helps characterize its genetic consequence but is not required for the conflict to be valid.

## Observed result

No missing or duplicate i5+i7 index pairs were detected in the seven evaluated pool/run contexts.
