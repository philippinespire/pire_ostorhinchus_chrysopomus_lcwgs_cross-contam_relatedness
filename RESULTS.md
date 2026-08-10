# Results summary

## Scope

These results screen for possible cross-contamination, sample duplication, or sample misassignment. They do not establish that any specimen is contaminated. Location/era-stratified analyses are treated as primary; pooled analyses are retained as sensitivity results.

All active task 03–07 permutation analyses use 10,000 permutations with `set.seed(123)`. This improves empirical p-value resolution while leaving observed pairs and observed relatedness unchanged.

Task 03 and 04 observed-pair figures now replace arbitrary relatedness cutoffs with panel-specific null references. Within each era/location panel, a solid line marks the mean of the batch-weighted constrained permutations and a shaded band spans the 2.5th to 97.5th percentiles. These guides describe the permutation expectation and are not biological-relatedness thresholds.

## Historical versus contemporary relatedness

Task 13 addresses whether contemporary collections have higher background relatedness after considering location and population affiliation. CAT and TUM contain both eras, but dominant NGSremix ancestry and era have limited overlap: all 63 contemporary CAT individuals are K1, all 41 historical CAT individuals are K2, and TUM K2 is the only location-by-ancestry group represented in both eras.

The primary test therefore used 38 TUM K2 individuals: 13 contemporary and 25 historical. Contemporary mean within-era relatedness was `0.11342`, compared with `0.03816` historically. The raw difference was `0.07525`; after fitting and removing a quadratic effect of continuous pairwise ancestry distance, the contemporary-minus-historical difference was `0.06252`. It exceeded all 10,000 individual-label permutations, giving one-sided and two-sided empirical `p = 0.00010` with the plus-one correction.

The broader CAT/TUM sensitivity model included 190 individuals and 9,011 within-location pairs. After location and quadratic ancestry-distance adjustment, its contemporary coefficient was `0.06437` (`p = 0.00010`). This result supports the direction of the primary finding but is model-dependent because the CAT era contrast requires extrapolation across non-overlapping ancestry affiliations.

Descriptive unadjusted means were higher for contemporary collections at both shared locations: `0.11868` versus `0.05095` at CAT and `0.08392` versus `0.03226` at TUM. BUR and CAN contain only one era and were excluded from inferential contrasts.

## Primary tissue-subsampling analysis

The stratified analysis included all 278 individuals with no missing subsampling date, subsampler, era, location, or source-order assignments. Adjacency was reconstructed from all 350 tissues in `data/och_extractions_only.xlsx` before restricting to sequenced individuals. Seventy-two source tissues were not sequenced, and preserving their positions prevented 24 post-filter bridges. The corrected analysis retained 241 physically adjacent sequenced pairs. Comparisons and permutations were constrained within batch, era, and location.

Mean lag-1 relatedness residual was predeclared as the primary statistic, and BH correction was applied across the 12 testable batch-level mean tests. FDR-significant primary batch strata were:

- `2022-02-14 | Hunter_Martin | contemporary | TUM`: observed mean `0.09867`, permutation mean `0.08171`, residual `0.01697`, and `q = 0.01440`.
- `2022-09-22 | John_Schaefer | historical | CAN`: observed mean `0.11806`, permutation mean `0.09817`, residual `0.01990`, and `q = 0.01080`.

Median and maximum relatedness remain sensitivity summaries without FDR claims. For example, the `2022-02-14 | Hunter_Martin` median sensitivity result had an enrichment `p = 0.00160`, but no q-value is assigned. Proportions above `0.125` and `0.25` were removed from task 03 calculations, permutation outputs, and figures.

After correcting the multi-batch weighted mean, the pooled subsampler-by-location/era summary contains all eight valid combinations. `Hunter_Martin | contemporary | TUM` and `John_Schaefer | historical | CAN` are FDR significant (both `q = 0.00600`).

## Primary extraction-order analysis

The stratified analysis included all 278 individuals with no missing extraction date, tube stuffer, era, or location assignments.

The only FDR-significant batch stratum was `2022-11-09 | John_Schaefer | historical | TUM` for mean adjacent relatedness (`q = 0.02720`). The effect also remained significant in the corrected 15-combination pooled tube-stuffer-by-location/era summary (`q = 0.02550`).

The mean-relatedness result for `2022-10-05 | Chandy_Jablonski | historical | CAN` remained nominally significant (`p = 0.00970`) but no longer passed FDR correction (`q = 0.07759`; previously `q = 0.04795` with 1,000 permutations).

### Two-dimensional tube-stuffer plate extension

The Issue 7 extension combined tube-stuffer metadata with all 397 same-location and same-era orthogonal extraction-plate neighbor pairs from task 05. All pairs had complete tube-stuffer and extraction-date assignments; 373 (`93.95%`) were within the same tube stuffer and 24 crossed tube-stuffer boundaries.

The primary test held the observed plate/person layout fixed and permuted specimen identities within plate, era, location, and extraction date. Two of seven multi-stuffer strata passed BH correction: `Mix-A_005|1 | historical | CAN` (observed mean `0.11097`, permutation mean `0.09814`, `p = 0.01020`, `q = 0.03570`) and `Och-A_001|1 | historical | CAT` (observed mean `0.05897`, permutation mean `0.05095`, `p = 0.00590`, `q = 0.03570`). The single-stuffer `Mix-C_005|1 | contemporary | TUM` stratum was excluded from the Issue 7 testing family.

All seven multi-stuffer layouts had FDR-significant spatial clustering of tube-stuffer labels (`q = 0.00010` each), confirming that people worked in contiguous plate regions. No same-minus-different-stuffer relatedness contrast and no person-specific effect passed FDR correction. Only 24 pairs crossed tube-stuffer boundaries, so those secondary comparisons are low-powered. The extension is not added to task 12 because it overlaps task 05 extraction-plate evidence.

## Primary plate-adjacency analyses

| Analysis | Location/era strata tested | Strata with at least one FDR-significant enrichment |
|---|---:|---:|
| Extraction plate | 8 | 6 |
| Library plate | 8 | 6 |

### Extraction plates

FDR-significant results occurred in `Mix-A_005 | historical | CAN` (mean and median), `Mix-C_005 | contemporary | TUM` (mean and median), `Mix-C_008 | contemporary | TUM` (median), `Mix-C_010 | contemporary | CAT` (median), `Och-A_001 | historical | CAT` (mean and median), and `Och-A_001 | historical | TUM` (median). Neither `Och-C_001 | contemporary | BUR` nor `Och-C_002 | contemporary | CAT` was FDR significant. The `Och-A_001 | historical | TUM` mean result remained nominally significant but its q-value increased from `0.04995` to `0.05639`.

The extraction-plate diagnostics report no missing era/location assignments or plate individuals missing from the relatedness data. They also report 77 duplicate well records and 1,065 metadata records without usable plate coordinates, so the reconstructed plate subset and duplicate-well handling require review.

Revised descriptive heatmaps show each well's minimum, mean, and maximum relatedness to valid same-location and same-era orthogonal neighbors, with facets labeled by plate, era, and location and a common `0` to `0.4` scale. B3 (`CCAT037`) on `Och-C_002|1 | contemporary | CAT` has three valid neighbors (minimum `0.285165`, mean `0.340844`, maximum `0.381784`). Elevated values elsewhere in the early rows indicate that the pattern is not confined to B3; this observation is descriptive and does not change the stratum-level permutation inference.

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

Evidence-source counts include 278 individuals with library-plate evidence, 230 with dilution-plate evidence, 173 with extraction-plate evidence, 65 with tissue-subsampling evidence, 15 with extraction-order evidence, 50 with laboratory-note evidence, and 3 with decode-mismatch evidence.

FDR-significant group-stratum counts in the integrated synthesis are:

| Source | Tested | FDR significant |
|---|---:|---:|
| Tissue subsampling | 12 | 2 |
| Extraction order | 16 | 1 |
| Extraction plate | 8 | 6 |
| Library plate | 8 | 6 |
| Dilution plate | 3 | 3 |

## Sensitivity comparison

Relative to the pooled synthesis, location/era integration changes evidence attribution:

- Tissue-subsampling evidence is 65 individuals in both syntheses after both use the primary FDR-controlled mean statistic.
- Extraction-order evidence decreases from 74 to 15.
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
- The task 13 primary result generalizes to the ancestry-overlapping TUM K2 group. A population-independent effect cannot be identified at CAT because dominant ancestry affiliation is completely separated by era.
