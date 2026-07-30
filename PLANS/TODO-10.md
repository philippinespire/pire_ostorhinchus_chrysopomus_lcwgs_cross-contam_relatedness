# Task 10 plan — decode-file checks

Status: planned for the relatedness workflow. The existing task 10 script requires review and integration with relatedness outputs.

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

## Planned output location

- `output/TODO-10/`
