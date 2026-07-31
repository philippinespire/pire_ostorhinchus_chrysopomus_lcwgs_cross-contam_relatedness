# Task 09 plan — sequencing-name integrity

Status: complete. Implemented in `scripts/09_seq_name_integrity_checks_updated_for_relatedness.R`.

## Goal

Find sequencing names that are missing or assigned to multiple libraries where uniqueness is expected, then connect conflicts to samples and relatedness pairs.

## Inputs

- `data/Och_SSLibrariesforCapture_metadata.xlsx`
- `output/relatedness/relatedness_master_metadata.csv`
- `output/relatedness/ngsremix_relatedness_pairs.csv`

## Method

1. Evaluate `Test Lane Seq Name`, `NovoGeneSeqID`, `Full seq Name`, and other applicable fields.
2. Test uniqueness within the correct pool and run.
3. Distinguish legitimate reuse across separate contexts from conflicts within one context.
4. Map each conflict to libraries, specimens, and available relatedness estimates.
5. Preserve original names and normalized comparison keys.

## Output location

- `output/TODO-09/`

## Observed result

No missing or duplicate sequencing-name values were detected in the 28 evaluated field-by-context groups.
