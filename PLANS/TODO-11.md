# Task 11 plan — GenErode symlink checks

Status: planned for the relatedness workflow. The existing task 11 script requires review and integration with relatedness outputs.

## Goal

Verify that modern and historical GenErode symlink names identify the same specimens as their original FASTQ targets.

## Inputs

- `data/pire_ostorhinchus_chrysopomus_lcwgs/GenErode_Och_20k/data/raw_reads_symlinks/modern/generode_cont_symlinks.txt`
- `data/pire_ostorhinchus_chrysopomus_lcwgs/GenErode_Och_20k/data/raw_reads_symlinks/historical/generode_hist_symlinks.txt`
- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`

## Method

1. Parse link and target paths while preserving the originals.
2. Extract and normalize specimen and read-pair identifiers.
3. Report mismatched specimens, malformed names, duplicate targets, broken pair structure, and missing identifiers.
4. Map discrepancies to specimens and relatedness pairs.

## Planned output location

- `output/TODO-11/`
