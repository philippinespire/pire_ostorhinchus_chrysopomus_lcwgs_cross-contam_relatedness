# Results summary

## Scope

This file summarizes outputs from tasks 01–12. Results are screening evidence for possible cross-contamination, sample duplication, or sample misassignment. They do not establish that any specimen is contaminated.

## Processing-order tests

Tissue-subsampling and extraction-order analyses found several groups with unadjusted permutation p-values below 0.05 for at least one relatedness metric. The two-sided results include:

- Tissue subsampling: `2022-02-14|Hunter_Martin` and `2022-09-22|John_Schaefer`.
- Extraction order: `2022-09-27|Chandy_Jablonski`, `2022-10-05|Chandy_Jablonski`, and `2022-11-09|John_Schaefer`.

These tests cover multiple groups and metrics and currently use unadjusted p-values.

## Plate-adjacency tests

### Extraction plates

All seven evaluated extraction plates had relatedness data for their observed neighboring pairs. Five plates had a one-sided enrichment p-value below 0.05 for at least one metric: `Mix-A_005`, `Mix-C_005`, `Mix-C_008`, `Mix-C_010`, and `Och-A_001`.

Diagnostics report 77 duplicate well records. Resolve their source before final inference.

### Library plates

Six library plates and 616 neighboring pairs were reconstructed. Relatedness was available for 609 pairs. Every plate had at least one unadjusted two-sided p-value below 0.05:

- `Och-ACan_LCWGS-libraries`: elevated mean and median neighbor relatedness.
- `Och-A_RedoLibraries`: elevated mean and median neighbor relatedness.
- `Och-CBur_LCWGS-libraries`: elevated mean and median neighbor relatedness.
- `PIRE-A_LibrariesforCapture_Jan2023-2`: elevated mean and median neighbor relatedness.
- `PIRE-C_Libraries-Apr2023-1`: elevated mean relatedness and proportion of neighbor pairs at or above 0.25.
- `PIRE-C_LibrariesforCapture_Jan2023-2`: elevated mean and median neighbor relatedness.

### Dilution plates

Three dilution plates and 403 neighboring pairs were reconstructed, all with relatedness data.

- `Och-Mixed_Dilution Plate` had elevated mean and median neighbor relatedness.
- `Och-TL2-DilutionPlate` had elevated mean and median neighbor relatedness and an elevated proportion of pairs at or above 0.125.
- `Och-C_DilutionPlate` had a one-sided enrichment result for mean relatedness (`p = 0.04296`), but its two-sided p-value was `0.07992`.

Diagnostics still report 127 metadata records with missing or unparsed dilution-plate coordinates.

All plate results are exploratory because multiple plates and metrics were tested without adjustment.

## Metadata-integrity checks

- No missing or duplicate i5+i7 index pairs were detected in seven evaluated contexts.
- No missing or duplicate sequencing names were detected in 28 evaluated field-by-context groups.
- Four decode mapping discrepancies were identified involving `OcA0102311B` and `OchACat039` naming variants.
- All 416 historical and 642 modern GenErode symlink records matched their parsed FASTQ target identifiers.

## Updated evidence synthesis

| Summary | Individuals |
|---|---:|
| Total | 278 |
| At least one evidence flag | 278 |
| Pairwise relatedness at or above 0.125 | 156 |
| Pairwise relatedness at or above 0.25 | 21 |
| Prioritized candidates | 272 |
| High-priority candidates | 172 |

Evidence-source counts include 278 individuals with library-plate evidence, 230 with dilution-plate evidence, 173 with extraction-plate evidence, 74 each with tissue-subsampling and extraction-order evidence, 50 with laboratory-note evidence, and 3 with decode-mismatch evidence.

The updated synthesis resolves the previous absence of task 06–07 and decode evidence, but it introduces a major specificity problem: nearly every individual is now flagged and 97.8% are prioritized. These counts should not be interpreted as contamination prevalence. Plate-level significance is currently propagated broadly to all individuals associated with a flagged plate.

## Limitations

- Candidate rules are exploratory and use unadjusted permutation p-values and fixed evidence thresholds.
- Multiple metrics are tested within multiple groups and plates.
- Task 05 contains unresolved duplicate-well records.
- Task 07 contains incomplete coordinate metadata outside the reconstructed plates.
- Task 12 summarizes many pairwise signals at the individual level and may over-propagate group-level evidence.
- Relationship-reference values are not diagnostic thresholds for contamination.
