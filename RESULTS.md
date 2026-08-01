# Results summary

## Scope

These results screen for possible cross-contamination, sample duplication, or sample misassignment. They do not establish that any specimen is contaminated. Location/era-stratified analyses are treated as primary; pooled analyses are retained as sensitivity results.

## Primary tissue-subsampling analysis

The stratified analysis included all 278 individuals with no missing subsampling date, subsampler, era, or location assignments. Comparisons and permutations were constrained within batch, era, and location.

FDR-significant batch strata were:

- `2022-02-14 | Hunter_Martin | contemporary | TUM`: mean (`q = 0.02997`) and median (`q = 0.02398`) adjacent relatedness.
- `2022-09-22 | John_Schaefer | historical | CAN`: mean adjacent relatedness (`q = 0.01199`).

In the pooled subsampler-by-location/era summary, `John_Schaefer | historical | CAN` remained FDR significant.

## Primary extraction-order analysis

The stratified analysis included all 278 individuals with no missing extraction date, tube stuffer, era, or location assignments.

FDR-significant batch strata were:

- `2022-10-05 | Chandy_Jablonski | historical | CAN`: mean adjacent relatedness (`q = 0.04795`).
- `2022-11-09 | John_Schaefer | historical | TUM`: mean adjacent relatedness (`q = 0.01598`).

Both effects also remained significant in the pooled tube-stuffer-by-location/era summaries.

## Plate-adjacency analyses

- Extraction plates: five of seven plates had an FDR-significant enrichment result. Diagnostics report 77 duplicate well records.
- Library plates: all six plate groups had an FDR-significant enrichment result. Relatedness was available for 609 of 616 observed pairs.
- Dilution plates: all three plate groups had an FDR-significant enrichment result. All 403 observed pairs had relatedness data, although 127 metadata records lacked parseable dilution-plate coordinates outside the reconstructed set.

Plate results remain exploratory because multiple correlated metrics are evaluated and significant plate-level evidence can be propagated to many individuals.

## Metadata-integrity checks

- No missing or duplicate i5+i7 index pairs were detected in seven contexts.
- No missing or duplicate sequencing-name values were detected in 28 field-by-context groups.
- Four decode mapping discrepancies involve `OcA0102311B` and `OchACat039` naming variants.
- All 416 historical and 642 modern GenErode symlink records matched their parsed FASTQ target identifiers.

## Preferred integrated synthesis

| Summary | Individuals |
|---|---:|
| Total | 278 |
| At least one evidence flag | 278 |
| Pairwise relatedness at or above 0.125 | 156 |
| Pairwise relatedness at or above 0.25 | 21 |
| Prioritized candidates | 272 |
| High-priority candidates | 161 |

Evidence-source counts include 278 individuals with library-plate evidence, 230 with dilution-plate evidence, 173 with extraction-plate evidence, 65 with tissue-subsampling evidence, 27 with extraction-order evidence, 50 with laboratory-note evidence, and 3 with decode-mismatch evidence.

FDR-significant group-stratum counts in the integrated synthesis are:

| Source | Tested | FDR significant |
|---|---:|---:|
| Tissue subsampling | 12 | 2 |
| Extraction order | 16 | 2 |
| Extraction plate | 7 | 5 |
| Library plate | 6 | 6 |
| Dilution plate | 3 | 3 |

## Sensitivity comparison

Relative to the pooled synthesis, location/era integration changes evidence attribution:

- Tissue-subsampling evidence decreases from 74 to 65 individuals.
- Extraction-order evidence decreases from 74 to 27.
- High-priority candidates decrease from 172 to 161.
- Total candidates remain 272 because plate-level evidence is widespread.

The stratified results are preferred because they better separate processing effects from expected location/era structure.

## Limitations

- Candidate rules remain exploratory and prioritize 97.8% of individuals, providing little specificity.
- Plate-level significance is propagated broadly and should be replaced or supplemented with local pair-level evidence.
- Task 05 contains unresolved duplicate-well records.
- Era and location can be derived from specimen identifiers when explicit metadata are unavailable; derivation assumptions must be preserved and validated.
- Relationship-reference values are not diagnostic thresholds for contamination.
