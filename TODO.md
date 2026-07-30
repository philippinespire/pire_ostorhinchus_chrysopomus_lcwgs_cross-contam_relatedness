# TODO

## Objective

Determine whether unexpectedly elevated pairwise relatedness is associated with laboratory processing proximity, shared sequencing identifiers, or downstream file-organization errors. Evaluate technical explanations alongside genuine biological relatedness and other sources of uncertainty.

## Status

- [x] 1. Build a master metadata table mapping NGSremix indices and BAM paths to sample, extraction, library, and processing metadata.
- [x] 2. Calculate pairwise relatedness (`0.5 × k1 + k2`) and kinship (`0.25 × k1 + 0.5 × k2`) from NGSremix output.
- [x] 3. Test tissue-subsampling order using observed adjacent-pair relatedness and within-event permutation baselines.
- [x] 4. Test extraction order using observed adjacent-pair relatedness and within-event permutation baselines.
- [ ] 5. Convert the extraction-plate analysis to test whether adjacent wells have greater pairwise relatedness than expected from within-plate permutations.
- [ ] 6. Convert the library-plate analysis to the same relatedness-based framework.
- [ ] 7. Convert the dilution-plate analysis to the same relatedness-based framework.
- [ ] 8. Check for duplicate or missing i5+i7 combinations within sequencing pools and connect flagged libraries to relatedness pairs.
- [ ] 9. Check sequencing-name uniqueness within the relevant pools and runs and connect conflicts to relatedness pairs.
- [ ] 10. Compare decode files with library metadata for each sequencing run and identify affected samples and pairs.
- [ ] 11. Verify GenErode symlink identifiers against original FASTQ names and identify affected samples and pairs.
- [ ] 12. Combine relatedness, laboratory proximity, identifier integrity, and notes into a candidate-evidence table without classifying elevated relatedness as contamination by itself.

Detailed methods and expected outputs are in `PLANS/TODO-01.md` through `PLANS/TODO-12.md`.
