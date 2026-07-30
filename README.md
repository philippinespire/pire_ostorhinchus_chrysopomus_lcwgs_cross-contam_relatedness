# Ostorhinchus chrysopomus LCWGS cross-contamination and relatedness

This repository investigates whether unexpectedly elevated pairwise relatedness among *Ostorhinchus chrysopomus* samples is associated with shared or adjacent handling during tissue subsampling, DNA extraction, plate processing, library preparation, indexing, sequencing, or downstream file organization.

Pairwise identity-by-descent coefficients (`k0`, `k1`, and `k2`) were estimated with NGSremix. The analysis uses:

```text
relatedness = 0.5 × k1 + k2
kinship     = 0.25 × k1 + 0.5 × k2
```

Elevated relatedness near a laboratory or informatic boundary is evidence worth investigating, but it is not proof of contamination. Genuine biological relatives, population structure, low-coverage uncertainty, sample duplication, and sample misassignment are alternative explanations that must be considered.

## Analysis outline

1. Map NGSremix row indices to sample names and laboratory metadata.
2. Calculate pairwise relatedness and kinship statistics.
3. Test whether samples handled consecutively during tissue subsampling have greater relatedness than expected under permutation.
4. Test the same relationship for DNA extraction order.
5. Evaluate spatial patterns on extraction, library, and dilution plates.
6. Check index pairs, sequencing names, decode files, and GenErode symlinks for inconsistencies.
7. Synthesize genetic and metadata evidence while distinguishing possible technical artifacts from plausible biological relatives.

## Repository structure

- `data/ngsRemix/`: NGSremix results, ancestry coefficients, BAM-order mapping, and supporting analysis material.
- `data/`: extraction, library, individual, lot, sequencing-run, and provenance metadata.
- `scripts/`: implemented relatedness analyses plus inherited admixture scripts awaiting conversion.
- `PLANS/`: the intended analysis for each numbered task.
- `output/relatedness/`: master sample metadata and pairwise relatedness tables.
- `output/TODO-*/`: task-specific results and figures.

## Implemented relatedness workflow

Run scripts from the repository root:

```r
source("scripts/01_build_relatedness_metadata_table.R")
source("scripts/02_calculate_relatedness_metrics.R")
source("scripts/03_tissue_subsampling_relatedness_tests.R")
source("scripts/04_extraction_order_relatedness_tests.R")
```

The first two scripts generate the reusable relatedness inputs. Tasks 03 and 04 test whether observed processing-order adjacency is associated with pairwise relatedness using within-group permutation baselines.

Scripts 05–12 were inherited from the admixture version of this project and do not yet implement the relatedness-based plans in `PLANS/`. They should not be interpreted as part of the completed relatedness workflow until converted and validated.

## Known path inconsistency

The canonical generated tables are currently stored in `output/relatedness/`, and tasks 03–04 read them there. However, scripts 01–02 still write or read the same filenames directly under `output/`. A clean end-to-end rerun therefore requires those script paths to be harmonized. This documentation update does not alter analysis code.

## Key documentation

- `OBJECTIVES.md`: scientific objective, interpretation, and candidate sources of technical artifacts.
- `TODO.md`: implementation status and remaining work.
- `scripts/README.md`: script-level documentation.
- `data/README.md`: input-data inventory.
