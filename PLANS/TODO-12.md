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
4. Count evidence sources.
5. Apply rule-based candidate and priority labels using evidence counts and descriptive relatedness levels.
6. Export group tests, observed pairs, candidate records, and dataset-level QC.

## Outputs

- `output/TODO-12/contamination_evidence_by_individual.csv`
- `output/TODO-12/contamination_evidence_candidates.csv`
- `output/TODO-12/contamination_evidence_summary.csv`
- `output/TODO-12/contamination_relatedness_group_tests.csv`
- `output/TODO-12/contamination_relatedness_observed_pairs.csv`
- `output/TODO-12/contamination_dataset_qc_summary.csv`

## Updated result

The analysis includes 278 individuals. All 278 have at least one evidence flag, 272 are prioritized candidates, and 172 are high-priority candidates. A total of 155 individuals participate in a pair with relatedness at or above 0.125, and 21 participate in a pair at or above 0.25. These pair-level categories are separate from the threshold-proportion statistics removed from task 03.

Evidence counts include library-plate evidence for 278 individuals, dilution-plate evidence for 230, extraction-plate evidence for 173, tissue-subsampling evidence for 65, extraction-order evidence for 74, laboratory-note evidence for 50, and decode-mismatch evidence for 3. Tissue evidence now uses only the primary FDR-controlled mean statistic.

The candidate rules are exploratory and depend on unadjusted permutation p-values. Because plate-level flags now apply to nearly the entire dataset, prioritizing 272 of 278 individuals provides little discrimination. Refine the rules to emphasize pair-level or local evidence instead of automatically propagating a significant plate result to every individual on that plate.

The task 10 decode discrepancies now map to three individuals in the synthesis.
