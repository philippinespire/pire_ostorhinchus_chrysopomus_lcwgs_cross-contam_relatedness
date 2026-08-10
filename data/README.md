# Data

This directory contains genetic results and laboratory, sequencing, and provenance metadata for the relatedness-based cross-contamination investigation.

## Data flow

1. NGSremix estimates and specimen metadata in this directory are joined by `scripts/01_build_relatedness_metadata_table.R`.
2. `scripts/02_calculate_relatedness_metrics.R` converts the NGSremix coefficients to named pairwise relatedness and kinship estimates.
3. The generated core tables are written to `output/relatedness/`.
4. Tasks 03–14 combine those core tables with the laboratory, plate, sequencing, and provenance metadata described below.

The source spreadsheets and NGSremix files are inputs. Files under `output/` are generated products and should not be edited by hand.

## Primary relatedness inputs

- `ngsRemix/ngsremix_fixed_k3`: pairwise NGSremix `k0`, `k1`, and `k2` estimates.
- `ngsRemix/ngsremix_fixed_k3.anccoef`: ancestry coefficients used by the NGSremix analysis.
- `ngsRemix/bam_list_all_fullpath.txt`: ordered BAM paths used to map NGSremix row indices to specimens.
- `ngsRemix/k1_k2_and_total_relatedness_script_ceb.R`: earlier exploratory relatedness and plotting script retained for provenance.

See `ngsRemix/README.md` for details.

## Laboratory and sample metadata

- `och_extractions_only.xlsx`: individual, tissue-subsampling, extraction, plate, and laboratory-note metadata.
- `Och_SSLibrariesforCapture_metadata.xlsx`: library construction, plate, index, pool, and sequencing-name metadata.
- `individuals_sheet_och.xlsx`: individual-level reference sheet for identifiers and sampling context.
- `lot_sheet_och.xlsx`: lot-level tissue and extraction tracking.

## Sequencing and provenance metadata

- `seq_reports/`: Novogene sequencing summary spreadsheets.
- `pire_ostorhinchus_chrysopomus_lcwgs/`: sequencing-run decode files and captured GenErode symlink listings.

## Inherited supporting input

- `och_admixture_values.csv`: admixture summaries retained from the earlier repository. This is not the primary response variable in the current workflow, although it may remain useful for ancestry context or comparison with legacy analyses.

## Era and location assignments

The preferred task 03, 04, and 12 analyses use era and location to reduce confounding by expected population structure.

- Explicit `era` and `location` metadata are used when available.
- Otherwise, recognized specimen/population codes are parsed from identifiers such as `ACan`, `ACat`, `ATum`, `CBur`, `CCat`, and `CTum`.
- The leading `A`/`C` component is mapped to era by the analysis scripts, while `CAN`, `CAT`, `TUM`, or `BUR` provides location.
- Original identifiers and the resulting assignments should be retained so derived values can be audited.
- Current stratified diagnostics report no missing era or location assignments among the 278 analyzed individuals.

Task 13 converts the six K = 3 paired-ancestry probabilities in `ngsremix_fixed_k3.anccoef` to three marginal ancestry proportions. These values define dominant ancestry affiliation and continuous pairwise ancestry distance for the historical-versus-contemporary comparison.
