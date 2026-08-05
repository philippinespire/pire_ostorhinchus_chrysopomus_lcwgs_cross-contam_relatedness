# Results summary

## Scope

These results screen for possible cross-contamination, sample duplication, or sample misassignment. They do not establish that any specimen is contaminated. Location/era-stratified analyses are treated as primary; pooled analyses are retained as sensitivity results.

## Primary tissue-subsampling analysis

The stratified analysis included all 278 individuals with no missing subsampling date, subsampler, era, location, or source-order assignments. Adjacency was reconstructed from all 350 tissues in `data/och_extractions_only.xlsx` before restricting to sequenced individuals. Seventy-two source tissues were not sequenced, and preserving their positions prevented 24 post-filter bridges. The corrected analysis retained 241 physically adjacent sequenced pairs. Comparisons and permutations were constrained within batch, era, and location.

FDR-significant batch strata were:

- `2022-02-14 | Hunter_Martin | contemporary | TUM`: mean and median adjacent relatedness (both `q = 0.02398`).
- `2022-09-22 | John_Schaefer | historical | CAN`: mean adjacent relatedness (`q = 0.01199`).

In the pooled subsampler-by-location/era summary, `John_Schaefer | historical | CAN` remained FDR significant.

## Primary extraction-order analysis

The stratified analysis included all 278 individuals with no missing extraction date, tube stuffer, era, or location assignments.

FDR-significant batch strata were:

- `2022-10-05 | Chandy_Jablonski | historical | CAN`: mean adjacent relatedness (`q = 0.04795`).
- `2022-11-09 | John_Schaefer | historical | TUM`: mean adjacent relatedness (`q = 0.01598`).

Both effects also remained significant in the pooled tube-stuffer-by-location/era summaries.

## Primary plate-adjacency analyses

| Analysis | Location/era strata tested | Strata with at least one FDR-significant enrichment |
|---|---:|---:|
| Extraction plate | 8 | 6 |
| Library plate | 8 | 6 |

### Extraction plates

FDR-significant results occurred in `Mix-A_005 | historical | CAN` (mean and median), `Mix-C_005 | contemporary | TUM` (mean and median), `Mix-C_008 | contemporary | TUM` (median), `Mix-C_010 | contemporary | CAT` (median), `Och-A_001 | historical | CAT` (mean and median), and `Och-A_001 | historical | TUM` (mean and median). Neither `Och-C_001 | contemporary | BUR` nor `Och-C_002 | contemporary | CAT` was FDR significant.

The extraction-plate diagnostics report no missing era/location assignments or plate individuals missing from the relatedness data. They also report 77 duplicate well records and 1,065 metadata records without usable plate coordinates, so the reconstructed plate subset and duplicate-well handling require review.

### Library plates

FDR-significant results occurred in `Och-ACan_LCWGS-libraries | historical | CAN`, `Och-A_RedoLibraries | historical | CAT`, `Och-A_RedoLibraries | historical | TUM`, `Och-CBur_LCWGS-libraries | contemporary | BUR`, `PIRE-C_Libraries-Apr2023-1 | contemporary | CAT`, and `PIRE-C_LibrariesforCapture_Jan2023-2 | contemporary | TUM`. The historical CAT and TUM strata from `PIRE-A_LibrariesforCapture_Jan2023-2` were not FDR significant.

All 587 reconstructed within-stratum neighboring pairs had relatedness data. Diagnostics report no missing plate coordinates, duplicate wells, missing era/location assignments, or plate individuals missing from the relatedness data.

The pooled task 05 and 06 analyses are retained as sensitivity analyses. The dilution-plate analysis remains pooled: all three plate groups had an FDR-significant enrichment result and all 403 observed pairs had relatedness data, although 127 metadata records lacked parseable dilution-plate coordinates outside the reconstructed set.

Plate results remain exploratory because multiple correlated metrics are evaluated and significant plate-level evidence can be propagated to many individuals.

## Metadata-integrity checks

- No missing or duplicate i5+i7 index pairs were detected in seven contexts.
- No missing or duplicate sequencing-name values were detected in 28 field-by-context groups.
- Four decode mapping discrepancies involve `OcA0102311B` and `OchACat039` naming variants.
- All 416 historical and 642 modern GenErode symlink records matched their parsed FASTQ target identifiers.

## Preferred integrated synthesis

Task 12 integrates the location/era-stratified task 03–06 results with the pooled dilution-plate analysis and tasks 08–11. Its headline candidate counts remained unchanged after the stratified plate results were incorporated.

| Summary | Individuals |
|---|---:|
| Total | 278 |
| At least one evidence flag | 278 |
| Pairwise relatedness at or above 0.125 | 155 |
| Pairwise relatedness at or above 0.25 | 21 |
| Prioritized candidates | 272 |
| High-priority candidates | 161 |

Evidence-source counts include 278 individuals with library-plate evidence, 230 with dilution-plate evidence, 173 with extraction-plate evidence, 65 with tissue-subsampling evidence, 27 with extraction-order evidence, 50 with laboratory-note evidence, and 3 with decode-mismatch evidence.

FDR-significant group-stratum counts in the integrated synthesis are:

| Source | Tested | FDR significant |
|---|---:|---:|
| Tissue subsampling | 12 | 2 |
| Extraction order | 16 | 2 |
| Extraction plate | 8 | 6 |
| Library plate | 8 | 6 |
| Dilution plate | 3 | 3 |

## Sensitivity comparison

Relative to the pooled synthesis, location/era integration changes evidence attribution:

- Tissue-subsampling evidence decreases from 74 to 65 individuals.
- Extraction-order evidence decreases from 74 to 27.
- High-priority candidates decrease from 172 to 161.
- Total candidates remain 272 because plate-level evidence is widespread.

The stratified results are preferred because they better separate processing effects from expected location/era structure. Incorporating the stratified plate analyses changed the extraction-plate source summary from five significant pooled plates among seven tested groups to six significant plate/location/era strata among eight tested; the library-plate summary is now six significant strata among eight tested.

## Limitations

- Candidate rules remain exploratory and prioritize 97.8% of individuals, providing little specificity.
- Plate-level significance is propagated broadly and should be replaced or supplemented with local pair-level evidence.
- Task 05 contains unresolved duplicate-well records.
- Task 03 assumes specimen-number order within each date, subsampler, and population group, as confirmed in Issue #10; the complete source table is used so unsequenced tissues break adjacency.
- Era and location can be derived from specimen identifiers when explicit metadata are unavailable; derivation assumptions must be preserved and validated.
- Relationship-reference values are not diagnostic thresholds for contamination.
