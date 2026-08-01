# Scripts

Run active relatedness scripts from the repository root in numerical order. Task 12 depends on the outputs of tasks 03–11.

## Active relatedness workflow

| Task | Script | Purpose | Output |
|---|---|---|---|
| 01 | `01_build_relatedness_metadata_table.R` | Map NGSremix indices and BAM paths to specimen and laboratory metadata | `output/relatedness/relatedness_master_metadata.csv` |
| 02 | `02_calculate_relatedness_metrics.R` | Calculate named pairwise relatedness and kinship | `output/relatedness/ngsremix_relatedness_pairs.csv` |
| 03 | `03_tissue_subsampling_relatedness_tests.R` | Test processing-order adjacency within tissue-subsampling events | `output/TODO-03/` |
| 04 | `04_extraction_order_relatedness_tests.R` | Test processing-order adjacency within extraction events | `output/TODO-04/` |
| 05 | `05_extraction_plate_adjacency_relatedness.R` | Test four-neighbor extraction-plate adjacency | `output/TODO-05/` |
| 06 | `06_library_plate_relatedness_adjacency.R` | Test four-neighbor library-plate adjacency | `output/TODO-06/` |
| 07 | `07_dilution_plate_relatedness_adjacency.R` | Test four-neighbor dilution-plate adjacency | `output/TODO-07/` |
| 08 | `08_index_integrity_checks_updated_for_relatedness.R` | Check i5+i7 combinations by pool and run | `output/TODO-08/` |
| 09 | `09_seq_name_integrity_checks_updated_for_relatedness.R` | Check sequencing-name uniqueness by context | `output/TODO-09/` |
| 10 | `10_decode_file_checks_updated_for_relatedness.R` | Compare decode-file mappings with metadata | `output/TODO-10/` |
| 11 | `11_generode_symlink_checks_updated_for_relatedness.R` | Compare symlink names with FASTQ targets | `output/TODO-11/` |
| 12 | `12_contamination_evidence_summary_updated_for_relatedness.R` | Combine genetic, laboratory, and informatic screening evidence | `output/TODO-12/` |

## Important execution notes

- Scripts 01–02 currently reference their generated filenames directly under `output/`, while stored files and downstream scripts use `output/relatedness/`.
- Tasks 03–07 use within-group or within-plate permutations.
- Updated specimen-key matching gives task 06 relatedness for 609 of 616 neighboring pairs and task 07 relatedness for all 403 neighboring pairs.
- Task 05 reports 77 duplicate well records that require review.
- Current empirical p-values are not adjusted across groups and metrics.
- Task 12 prioritizes 272 of 278 individuals, largely because every individual receives library-plate evidence. Treat this as a specificity warning, not a contamination prevalence estimate.
- Set and document shared random seeds before treating reruns as fully reproducible.

## Legacy and duplicate scripts

The following scripts are inherited admixture versions or superseded copies:

- `01_admixture_summary.R`
- `02_build_key_table.R`
- `03_tissue_subsampling_tests.R`
- `04_extraction_order_tests.R`
- `05_extraction_plate_adjacency.R`
- `06_library_plate_adjacency.R`
- `07_dilution_plate_adjacency.R`
- `08_index_integrity_checks.R`
- `09_seq_name_integrity_checks.R`
- `10_decode_file_checks.R`
- `11_generode_symlink_checks.R`
- `12_contamination_evidence_summary.R`

Do not substitute these for the active scripts without reviewing their inputs and response variables. A future cleanup should move them to a clearly labeled legacy directory and give the active scripts consistent names.
