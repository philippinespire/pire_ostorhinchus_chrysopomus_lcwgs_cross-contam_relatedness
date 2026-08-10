# Ostorhinchus chrysopomus LCWGS cross-contamination and relatedness

This repository investigates whether unexpectedly elevated pairwise relatedness among *Ostorhinchus chrysopomus* samples is associated with shared or adjacent handling during tissue subsampling, DNA extraction, plate processing, library preparation, indexing, sequencing, or downstream file organization.

NGSremix was used to estimate pairwise identity-by-descent coefficients (`k0`, `k1`, and `k2`). The workflow derives:

```text
relatedness = 0.5 × k1 + k2
kinship     = 0.25 × k1 + 0.5 × k2
```

Elevated relatedness near a laboratory or informatic boundary is evidence for follow-up, not proof of contamination. Genuine biological relatives, population structure, uncertainty from low-coverage sequencing, sample duplication, and sample misassignment remain alternative explanations.

## Start here

| I want to... | Go to... |
|---|---|
| Understand the main findings | [Results summary](RESULTS.md) |
| Run or reproduce the analysis | [Requirements and quick start](#requirements-and-quick-start) and the [script guide](scripts/README.md) |
| Find a figure or generated table | [Output guide](output/README.md) |
| Understand the input files | [Data guide](data/README.md) |
| Review the scientific questions | [Objectives](OBJECTIVES.md) |
| Read a task-specific method | [Analysis plans](PLANS/) |
| See completed and remaining work | [Analysis status](TODO.md) |

The preferred results use location/era-stratified analyses for tasks 03–06 and the location/era-integrated task 12 synthesis. Pooled analyses are retained as sensitivity analyses, not as the primary results.

## Requirements and quick start

Run the workflow from the repository root with a current installation of R. The active scripts require `tidyverse`, `readxl`, and `janitor`. Packages such as `dplyr`, `ggplot2`, `purrr`, `readr`, `stringr`, and `tidyr` are installed with `tidyverse`.

```r
install.packages(c("tidyverse", "readxl", "janitor"))
```

The workflow driver checks the working directory, required packages, and script files before starting:

```bash
# Complete preferred workflow (default)
Rscript scripts/run_relatedness_workflow.R

# Build only the master metadata and pairwise relatedness tables
Rscript scripts/run_relatedness_workflow.R --profile=core

# Run the identifier and file-integrity checks
Rscript scripts/run_relatedness_workflow.R --profile=integrity

# Include the pooled sensitivity analyses
Rscript scripts/run_relatedness_workflow.R --profile=full
```

The `preferred` and `full` profiles include 10,000-permutation analyses and can take substantially longer than the `core` or `integrity` profiles. Existing generated outputs are included in the repository, so readers can inspect the findings without rerunning the workflow.

## Preferred analysis

The preferred tissue-subsampling, extraction-order, extraction-plate, and library-plate analyses constrain comparisons and permutations by location and era. This reduces the chance that naturally elevated within-population relatedness is mistaken for a laboratory-processing effect. The stratified scripts also report Benjamini–Hochberg false-discovery-rate corrections.

For tasks 03 and 04, observed-versus-permuted figures are paneled by era and location and colored by the responsible processing person. Their observed-pair figures show the panel-specific permutation mean as a solid line and the central 95% null interval as a shaded band; the plotted values are exported in each output directory.

The Issue 7 task 04/05 extension links tube-stuffer identity to the two-dimensional extraction-plate neighbor graph. It runs after task 05 and remains separate from task 12 to avoid counting the same extraction-plate evidence twice.

All active permutation analyses in tasks 03–07 use 10,000 permutations with a fixed random seed. Existing 100,000-permutation sensitivity analyses are not rerun by this workflow.

For task 03, mean lag-1 relatedness residual is the predeclared primary statistic, with Benjamini–Hochberg correction across the 12 testable batches. Median and maximum relatedness are sensitivity summaries only. Proportions above `0.125` and `0.25` are not calculated or tested in task 03.

Task 13 separately tests historical versus contemporary background relatedness. Its primary comparison is restricted to TUM K2, the only location-by-ancestry group represented in both eras, and permutes individual era labels rather than treating relatedness pairs as independent.

The original pooled task 03–06 and task 12 scripts remain available as sensitivity analyses. The preferred integrated task 12 synthesis uses the location/era-stratified task 03–06 evidence together with task 07 and the integrity checks from tasks 08–11. See the [script guide](scripts/README.md) for the manual execution order and behavior of each analysis.

## Primary stratified results

| Analysis | FDR-significant strata |
|---|---|
| Tissue subsampling | `2022-02-14 | Hunter_Martin | contemporary | TUM`; `2022-09-22 | John_Schaefer | historical | CAN` |
| Extraction order | `2022-11-09 | John_Schaefer | historical | TUM` |
| Tube-stuffer 2D plate extension | 2 of 7 multi-stuffer plate/location/era strata |
| Extraction plate | 6 of 8 plate/location/era strata |
| Library plate | 6 of 8 plate/location/era strata |

The integrated task 12 synthesis includes 278 individuals, prioritizes 272 candidates, and labels 161 as high priority. Because library-plate evidence applies to all 278 individuals, this near-universal candidate rate indicates limited screening specificity and must not be interpreted as contamination prevalence.

## Historical versus contemporary relatedness

Within the 38 TUM K2 individuals that provide population-overlap between eras, contemporary mean relatedness was `0.11342` versus `0.03816` historically. The continuous-ancestry-adjusted difference was `0.06252` and exceeded all 10,000 era-label permutations (`p = 0.00010`). A broader CAT/TUM sensitivity model gave a similar adjusted difference (`0.06437`, `p = 0.00010`) but is model-dependent because CAT ancestry affiliation is completely separated by era.

See `RESULTS.md` for full findings and limitations.

## Flagship figures

### Tissue-subsampling effect by location and era

![Tissue-subsampling effects by location and era](output/TODO-03-location-era-stratified/tissue_subsampler_effect_by_location_era.png)

### Extraction effect by location and era

![Extraction effects by location and era](output/TODO-04-location-era-stratified/tube_stuffer_effect_by_location_era.png)

### Extraction-plate effect by location and era

![Extraction-plate observed and permuted relatedness](output/TODO-05-location-era-stratified/extraction_plate_location_era_observed_vs_permuted.png)

### Tube-stuffer layout on extraction plates

![Tube-stuffer layout on extraction plates](output/TODO-04-plate-effect/extraction_plate_tube_stuffer_layout.png)

### Library-plate effect by location and era

![Library-plate observed and permuted relatedness](output/TODO-06-location-era-stratified/library_plate_location_era_observed_vs_permuted.png)

### Historical versus contemporary relatedness

![Historical versus contemporary relatedness](output/TODO-13/historical_contemporary_relatedness_by_location.png)

### Relatedness distributions among neighboring plate wells

![Neighboring-well relatedness by plate stage](output/plate-neighbor-relatedness-histograms/same_location_era_plate_neighbor_relatedness_histograms.png)

See the [neighboring-well histogram guide](output/plate-neighbor-relatedness-histograms/README.md) for the full and location/era-stratified views.

## Workflow status

| Task | Analysis | Status |
|---|---|---|
| 01–02 | Build metadata and pairwise relatedness | Complete |
| 03 | Tissue-subsampling order | Preferred stratified and pooled sensitivity analyses complete |
| 04 | Extraction order | Preferred stratified and pooled sensitivity analyses complete; Issue 7 two-dimensional tube-stuffer plate extension complete |
| 05 | Extraction-plate adjacency | Preferred stratified and pooled sensitivity analyses complete; duplicate-well records require review |
| 06 | Library-plate adjacency | Preferred stratified and pooled sensitivity analyses complete; all 587 stratified neighboring pairs had relatedness data |
| 07 | Dilution-plate adjacency | Complete; all 403 neighboring pairs had relatedness data |
| 08–11 | Identifier and file-integrity checks | Complete |
| 12 | Evidence synthesis | Preferred location/era-integrated and pooled sensitivity analyses complete |
| 13 | Historical versus contemporary relatedness | Complete; primary inference restricted to the ancestry-overlapping TUM K2 population |

## Repository structure

| Path | Contents |
|---|---|
| [`data/`](data/) | Genetic results and laboratory, sample, sequencing, and provenance metadata; see the [data guide](data/README.md). |
| [`scripts/`](scripts/) | Active relatedness scripts and the workflow driver; see the [script guide](scripts/README.md). |
| [`scripts/duplicate_scripts/`](scripts/duplicate_scripts/) | Earlier admixture-based scripts retained for provenance; these are not part of the active workflow. |
| [`PLANS/`](PLANS/) | Task-specific methods and stratified-analysis extensions. |
| [`output/relatedness/`](output/relatedness/) | Master metadata and pairwise relatedness tables. |
| [`output/`](output/) | Pooled, stratified, integrity-check, synthesis, and figure outputs; see the [output guide](output/README.md). |
| [`RESULTS.md`](RESULTS.md) | Primary results, sensitivity context, and limitations. |
| [`TODO.md`](TODO.md) | Completed analyses and recommended follow-up work. |

## Interpretation cautions

- Task 03 does not calculate or test proportions above `0.125` or `0.25`; similarly named Task 12 fields are separate pair-level screening categories, not task 03 test statistics or contamination thresholds.
- FDR correction reduces but does not eliminate the need to interpret effect sizes, design assumptions, and correlated tests.
- Candidate flags combine screening signals and do not classify an individual as contaminated.
- Plate-level evidence currently propagates broadly across individuals, limiting task 12 specificity.
- Stratified task 05 reports 77 duplicate extraction-plate well records and 1,065 metadata records without usable plate coordinates; both require review.
- The Issue 7 extension contains only 24 different-stuffer neighbor pairs, limiting power for direct same-versus-different and person-specific comparisons.
- Task 07 reports 127 metadata records with missing or unparsed dilution-plate coordinates.
- Task 03 reconstructs adjacency from the complete 350-tissue source before applying the sequencing filter; 24 previously bridged pairs are now excluded.
- Task 03 and 04 panel reference lines summarize constrained adjacency permutations; they are not pedigree thresholds or estimates of contamination prevalence.
- Task 13 cannot estimate a population-independent era effect at CAT because ancestry affiliation and era do not overlap there. Its broader CAT/TUM model is sensitivity evidence; the TUM K2 permutation is primary.
