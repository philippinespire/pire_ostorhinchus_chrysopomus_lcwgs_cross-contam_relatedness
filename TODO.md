# Analysis status and follow-up work

## Objective

Determine whether unexpectedly elevated pairwise relatedness is associated with laboratory processing proximity, shared sequencing identifiers, or downstream file-organization errors, while considering genuine biological relatedness and other sources of uncertainty.

## Completed workflow

- [x] 1. Build master metadata linking NGSremix indices, BAM paths, specimens, extractions, libraries, and processing metadata.
- [x] 2. Calculate pairwise relatedness (`0.5 × k1 + k2`) and kinship (`0.25 × k1 + 0.5 × k2`).
- [x] 3. Test tissue-subsampling order with within-event permutation baselines.
- [x] 4. Test extraction order with within-event permutation baselines.
- [x] 5. Test extraction-plate adjacency with within-plate permutation baselines.
- [x] 6. Run the library-plate adjacency workflow.
- [x] 7. Run the dilution-plate adjacency workflow.
- [x] 8. Check index-pair integrity within sequencing contexts.
- [x] 9. Check sequencing-name integrity within pools and runs.
- [x] 10. Compare sequencing-run decode files with expected metadata mappings.
- [x] 11. Compare GenErode symlink names with their FASTQ targets.
- [x] 12. Combine genetic, laboratory, and informatic screening evidence.

Completion means that the task ran and produced outputs. It does not guarantee that the task produced an evaluable statistical result. Tasks 06 and 07 matched zero neighboring pairs to relatedness values.

## Recommended follow-up

- [ ] Reconcile specimen identifiers in tasks 06–07 and rerun both plate analyses.
- [ ] Determine why task 05 contains 77 duplicate extraction-plate well records and whether they reflect valid repeated records or join duplication.
- [ ] Manually review the four decode conflicts involving `OcA0102311B` and `OchACat039`.
- [ ] Select primary metrics for tasks 03–07 and add a documented multiple-testing correction.
- [ ] Reassess task 12 candidate rules after identifier and multiple-testing issues are resolved.
- [ ] Harmonize scripts 01–02 with the canonical `output/relatedness/` paths.
- [ ] Separate active relatedness scripts from legacy admixture scripts and standardize filenames.
- [ ] Record R and package versions, set shared random seeds, and add an end-to-end workflow driver.

Detailed task documentation is in `PLANS/TODO-01.md` through `PLANS/TODO-12.md`.
