# Analysis status and follow-up work

## Objective

Determine whether unexpectedly elevated pairwise relatedness is associated with laboratory processing proximity, shared sequencing identifiers, or downstream file-organization errors, while considering genuine biological relatedness and other sources of uncertainty.

## Completed workflow

- [x] 1. Build master metadata linking NGSremix indices, BAM paths, specimens, extractions, libraries, and processing metadata.
- [x] 2. Calculate pairwise relatedness (`0.5 × k1 + k2`) and kinship (`0.25 × k1 + 0.5 × k2`).
- [x] 3. Test tissue-subsampling order with within-event permutation baselines.
- [x] 4. Test extraction order with within-event permutation baselines.
- [x] 5. Test extraction-plate adjacency with within-plate permutation baselines.
- [x] 6. Test library-plate adjacency after correcting specimen-key matching.
- [x] 7. Test dilution-plate adjacency after correcting specimen-key matching.
- [x] 8. Check index-pair integrity within sequencing contexts.
- [x] 9. Check sequencing-name integrity within pools and runs.
- [x] 10. Compare sequencing-run decode files with expected metadata mappings.
- [x] 11. Compare GenErode symlink names with their FASTQ targets.
- [x] 12. Combine genetic, laboratory, and informatic screening evidence.

## Completed stratified extensions

- [x] Run tissue-subsampling tests within location/era strata and calculate FDR-adjusted results.
- [x] Run extraction-order tests within location/era strata and calculate FDR-adjusted results.
- [x] Integrate stratified task 03 and 04 evidence into a location/era-aware task 12 synthesis.
- [x] Produce person-by-location/era effect summaries and stratified figures.
- [x] Run extraction-plate tests within location/era strata and calculate FDR-adjusted results.
- [x] Run library-plate tests within location/era strata and calculate FDR-adjusted results.

Stratified task 06 has relatedness for all 587 reconstructed within-stratum neighboring pairs, and task 07 has relatedness for all 403 neighboring pairs.

## Recommended follow-up

- [ ] Review the 127 task 07 metadata records with missing or unparsed dilution-plate coordinates.
- [ ] Determine why stratified task 05 contains 77 duplicate extraction-plate well records and 1,065 records without usable plate coordinates, and document which records enter the reconstructed plate analysis.
- [ ] Manually review the four decode conflicts involving `OcA0102311B` and `OchACat039`.
- [ ] Select primary metrics for tasks 03–07 and add a documented multiple-testing correction.
- [ ] Reassess task 12 candidate rules: 272 of 278 individuals are currently prioritized, so the screen has little specificity.
- [ ] Decide whether plate-level significance should flag every individual on a plate or require pair-level/local supporting evidence.
- [ ] Treat the location/era-integrated synthesis as primary and document the pooled synthesis as a sensitivity analysis in future updates.
- [ ] Update task 12 to read the stratified task 05 and 06 outputs, revise the plate-evidence rules if needed, and regenerate the integrated synthesis.
- [ ] Harmonize scripts 01–02 with the canonical `output/relatedness/` paths.
- [ ] Separate active relatedness scripts from legacy admixture scripts and standardize filenames.
- [ ] Record R and package versions, set shared random seeds, and add an end-to-end workflow driver.

Detailed task documentation is in `PLANS/TODO-01.md` through `PLANS/TODO-12.md`.
