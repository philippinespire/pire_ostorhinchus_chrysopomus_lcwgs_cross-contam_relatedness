# Task 10 plan — decode-file checks

Status: complete. Implemented in `scripts/10_decode_file_checks_updated_for_relatedness.R`.

## Goal

Verify that each sequencing-run decode file maps Novogene names to the expected PIRE identifiers and identify affected relatedness pairs.

## Inputs

- `data/pire_ostorhinchus_chrysopomus_lcwgs/*/fq_raw/decode_sedlist.txt`
- `data/Och_SSLibrariesforCapture_metadata.xlsx`
- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`

## Method

1. Build the expected name mapping separately for each sequencing run.
2. Parse each decode file without discarding original values.
3. Report unmatched decode entries, missing expected pairs, duplicate mappings, and conflicting mappings.
4. Use the second sequencing-run copy for the first test lane in routine comparisons; retain the first-run artifact for provenance.
5. Map discrepancies to specimens and relatedness pairs.

## Output location

- `output/TODO-10/`

## Observed result

The second test lane matched completely. The first test lane and full lane each had two unmatched decode entries and two corresponding missing expected mappings. The discrepancies involve `OcA0102311B` versus `OcA0102311B1`/`OcA0102311B2` and `OchACat039` versus `OchACat039_1`/`OchACat039_2`.
