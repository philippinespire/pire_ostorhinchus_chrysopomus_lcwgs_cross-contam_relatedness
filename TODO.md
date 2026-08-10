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
- [x] 13. Compare historical and contemporary background relatedness while accounting for location, ancestry affiliation, and pair dependence.

## Completed stratified extensions

- [x] Run tissue-subsampling tests within location/era strata and calculate FDR-adjusted results.
- [x] Run extraction-order tests within location/era strata and calculate FDR-adjusted results.
- [x] Integrate stratified task 03 and 04 evidence into a location/era-aware task 12 synthesis.
- [x] Produce person-by-location/era effect summaries and stratified figures.
- [x] Run extraction-plate tests within location/era strata and calculate FDR-adjusted results.
- [x] Run library-plate tests within location/era strata and calculate FDR-adjusted results.
- [x] Integrate stratified task 05 and 06 evidence into task 12 and regenerate the synthesis.
- [x] Correct task 03 adjacency so unsequenced tissues are not bridged; retain the complete-source order and export omission diagnostics.
- [x] Standardize all active task 03–07 permutation tests at 10,000 permutations with fixed random seeds and regenerate downstream task 12 results.
- [x] Make mean lag-1 relatedness residual the primary task 03 statistic, apply BH across 12 testable batches, retain median/maximum as sensitivity summaries, and remove threshold-proportion tests and plot lines.
- [x] Complete the Issue #5 era comparison: use TUM K2 as the ancestry-overlapping primary population and retain the broader CAT/TUM adjusted model as sensitivity evidence.
- [x] Complete the Issue #6 task 03/04 figure revisions: panel observed-versus-permuted results by era/location, color by processing person, and replace arbitrary observed-pair cutoffs with panel-specific permutation means and 95% null intervals.
- [x] Complete the Issue #8 task 05 figure revisions: remove arbitrary neighbor-pair guide lines, add plate/era/location labels to well heatmaps, and export comparable minimum, mean, and maximum neighbor summaries.
- [x] Complete the Issue #7 task 04 plate-effect extension: relate tube-stuffer identity to two-dimensional extraction-plate adjacency with constrained permutation tests and FDR correction.

Stratified task 06 has relatedness for all 587 reconstructed within-stratum neighboring pairs, and task 07 has relatedness for all 403 neighboring pairs.

## Recommended follow-up

- [ ] Review the 127 task 07 metadata records with missing or unparsed dilution-plate coordinates.
- [ ] Determine why stratified task 05 contains 77 duplicate extraction-plate well records and 1,065 records without usable plate coordinates, and document which records enter the reconstructed plate analysis.
- [ ] Manually review the four decode conflicts involving `OcA0102311B` and `OchACat039`.
- [ ] Select primary metrics for tasks 04–07 and add documented multiple-testing corrections; task 03 now has a predeclared primary mean statistic and BH correction.
- [ ] Reassess task 12 candidate rules: 272 of 278 individuals are currently prioritized, so the screen has little specificity.
- [ ] Decide whether plate-level significance should flag every individual on a plate or require pair-level/local supporting evidence.
- [x] Harmonize scripts 01–02 with the canonical `output/relatedness/` paths.
- [ ] Separate active relatedness scripts from legacy admixture scripts and standardize filenames.
- [x] Add an end-to-end workflow driver with preferred, core, integrity, and full profiles, and document the required R packages.
- [ ] Record exact R and package versions in a reproducible environment lockfile; active task 03–07 permutation scripts already use the shared seed `123`.

Detailed task documentation is in `PLANS/TODO-01.md` through `PLANS/TODO-13.md`.
