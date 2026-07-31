# Results summary

## Scope

This file summarizes the generated outputs from tasks 01–12. Results are screening evidence for possible cross-contamination, sample duplication, or sample misassignment. They do not establish that any specimen is contaminated.

## Processing-order tests

Tissue-subsampling and extraction-order analyses found several groups with unadjusted permutation p-values below 0.05 for at least one relatedness metric. These include:

- Tissue subsampling: `2022-02-14|Hunter_Martin` and `2022-09-22|John_Schaefer`.
- Extraction order: `2022-09-27|Chandy_Jablonski`, `2022-10-05|Chandy_Jablonski`, and `2022-11-09|John_Schaefer`.

Task 12 also flags `2022-02-11|Hunter_Martin` because one enrichment p-value is below 0.05, although its reported two-sided p-value is above 0.05.

These tests cover multiple groups and metrics and currently use unadjusted p-values. The flagged groups should be treated as exploratory until primary metrics and a multiple-testing procedure are specified.

## Plate-adjacency tests

### Extraction plates

All seven evaluated extraction plates had relatedness data for their observed neighboring pairs. Five plates had an enrichment p-value below 0.05 for at least one metric:

- `Mix-A_005`
- `Mix-C_005`
- `Mix-C_008`
- `Mix-C_010`
- `Och-A_001`

The extraction-plate diagnostics also report 77 duplicate well records, with `Och-A_001` shown as an example. The source and interpretation of these duplicates should be resolved before final inference.

### Library plates

Six library plates were reconstructed, but none of their 616 observed neighboring pairs matched the relatedness table. Relatedness statistics and permutation results are therefore `NA`. This task was executed but the biological hypothesis was not evaluated.

### Dilution plates

Three dilution plates were reconstructed, but none of their 403 observed neighboring pairs matched the relatedness table. Relatedness statistics and permutation results are therefore `NA`. The diagnostics also report 127 records with missing or unparsed dilution-plate coordinates.

## Metadata-integrity checks

### Index pairs

No missing or duplicate i5+i7 index pairs were detected in the seven evaluated pool/run contexts.

### Sequencing names

No missing or duplicate sequencing-name values were detected in the 28 evaluated field-by-context groups.

### Decode files

The second test lane matched completely. The first test lane and full lane each had two unmatched decode entries and two corresponding expected entries that were missing:

- `OcA0102311B` appears in the decode file where metadata expect the differentiated names `OcA0102311B1` and `OcA0102311B2`.
- `OchACat039` appears in the decode file where metadata expect `OchACat039_1` and `OchACat039_2`.

These eight rows represent four mapping discrepancies viewed from both sides of the comparison, not necessarily eight independent events.

### GenErode symlinks

All 416 historical and 642 modern symlink records matched their parsed FASTQ target identifiers. No unparsed lines, duplicate link paths, or mismatches were reported.

## Evidence synthesis

Task 12 reports:

| Summary | Individuals |
|---|---:|
| Total | 278 |
| At least one evidence flag | 173 |
| Pairwise relatedness at or above 0.125 | 143 |
| Pairwise relatedness at or above 0.25 | 13 |
| Prioritized candidates | 134 |
| High-priority candidates | 62 |

Evidence-source counts include 74 individuals flagged by tissue-subsampling results, 74 by extraction-order results, 173 by extraction-plate results, and 50 with laboratory-note evidence. No individuals were flagged from library-plate, dilution-plate, index-duplicate, sequencing-name-duplicate, decode-mismatch, or GenErode-mismatch fields in the task 12 individual summary.

The absence of task 12 decode-mismatch flags should be reconciled with the four decode mapping discrepancies reported by task 10.

## Limitations

- Candidate counts are exploratory and depend on unadjusted permutation p-values and rule-based evidence thresholds.
- Multiple metrics are tested within multiple processing groups and plates.
- Tasks 06–07 currently have no matched pairwise relatedness data.
- Task 05 contains duplicate-well records that may affect adjacency interpretation.
- Task 12 summarizes evidence primarily per individual, even though many underlying signals are pairwise.
- Relationship-reference values are not diagnostic thresholds for contamination.
