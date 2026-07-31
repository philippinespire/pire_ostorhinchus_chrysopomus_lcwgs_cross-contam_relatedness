# Task 01 plan — build relatedness metadata

Status: complete. Implemented in `scripts/01_build_relatedness_metadata_table.R`.

## Goal

Create one master sample table that maps NGSremix numeric indices and BAM paths to specimen, extraction, library, and processing metadata.

## Inputs

- `data/ngsRemix/bam_list_all_fullpath.txt`
- `data/och_extractions_only.xlsx`
- `data/Och_SSLibrariesforCapture_metadata.xlsx`

## Method

1. Preserve BAM-list order and assign the NGSremix index.
2. Parse sample identifiers from BAM basenames.
3. Create normalized join keys while retaining original identifiers.
4. Join extraction and library metadata.
5. Diagnose missing, duplicated, and one-to-many joins.

## Output

- `output/relatedness/relatedness_master_metadata.csv`

No sample should be silently removed because metadata are missing.

## Observed result

The generated master table is stored at `output/relatedness/relatedness_master_metadata.csv` and is used by the pairwise and processing-order analyses.
