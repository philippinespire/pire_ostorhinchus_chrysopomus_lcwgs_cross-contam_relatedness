# Task 12 plan — evidence synthesis

Status: complete as an exploratory screening analysis. Implemented in `scripts/12_contamination_evidence_summary_updated_for_relatedness.R`.

## Goal

Combine pairwise relatedness with laboratory proximity, metadata-integrity checks, provenance checks, and notes to prioritize individuals for review without equating elevated relatedness with contamination.

## Inputs

- `output/relatedness/ngsremix_relatedness_pairs.csv`
- `output/relatedness/relatedness_master_metadata.csv`
- Relatedness results from tasks 03–07
- Integrity-check results from tasks 08–11
- Laboratory notes and library metadata

## Implemented method

1. Summarize relatedness and technical evidence at the individual level.
2. Add evidence from tissue/extraction order and extraction/library/dilution plates.
3. Add index, sequencing-name, decode-file, symlink, and laboratory-note flags.
4. Count independent evidence sources.
5. Apply rule-based candidate and priority labels using evidence counts and descriptive relatedness levels.
6. Export contributing group tests, observed pairs, candidate records, and dataset-level QC.

## Outputs

- `output/TODO-12/contamination_evidence_by_individual.csv`
- `output/TODO-12/contamination_evidence_candidates.csv`
- `output/TODO-12/contamination_evidence_summary.csv`
- `output/TODO-12/contamination_relatedness_group_tests.csv`
- `output/TODO-12/contamination_relatedness_observed_pairs.csv`
- `output/TODO-12/contamination_dataset_qc_summary.csv`

## Observed result

The analysis includes 278 individuals. It reports 173 with at least one evidence flag, 134 prioritized candidates, and 62 high-priority candidates. Thirteen individuals participate in a pair with relatedness at or above 0.25.

The candidate rules are exploratory. They currently depend on unadjusted permutation p-values, unavailable task 06–07 relatedness results, and unresolved task 05 duplicate-well records.

Task 10 reports four decode mapping discrepancies, but task 12 reports zero individuals with a decode-mismatch flag. Reconcile that mapping before using the combined evidence table for final inference.
