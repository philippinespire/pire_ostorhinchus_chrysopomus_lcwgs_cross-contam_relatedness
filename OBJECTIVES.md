# Objectives

## Primary objective

Determine whether unexpectedly elevated pairwise relatedness among *Ostorhinchus chrysopomus* samples is associated with laboratory processing proximity, shared sequencing identifiers, or downstream file-organization errors.

NGSremix estimates pairwise identity-by-descent coefficients (`k0`, `k1`, and `k2`) while accounting for ancestry in admixed populations. This project derives:

```text
relatedness = 0.5 × k1 + k2
kinship     = 0.25 × k1 + 0.5 × k2
```

These statistics are used as continuous measures. Values near expected relationship classes may be useful descriptively, but they are not hard thresholds for contamination.

## Interpretation

Cross-contamination can make two samples appear more genetically similar, but elevated relatedness has several possible causes:

- genuine biological relationship;
- population structure or imperfect ancestry adjustment;
- uncertainty from low-coverage sequencing;
- sample duplication or sample-name reuse;
- sample swaps or metadata mismatches;
- DNA carryover or mixing during laboratory processing.

The analysis therefore asks whether relatedness is unusually concentrated at specific laboratory or informatic boundaries. A flagged association identifies candidates for review; it does not establish causality.

## Location and era stratification

Naturally elevated relatedness within a sampling location or era can be mistaken for a laboratory-processing effect if all specimens are analyzed together. The preferred tissue-subsampling, extraction-order, extraction-plate, and library-plate analyses therefore require observed adjacent pairs to share the same location and era and constrain permutations within those strata.

When explicit metadata are unavailable, location and era may be derived from recognized specimen codes. Derived assignments must be retained in diagnostics and checked against source metadata. Stratified analyses report false-discovery-rate-adjusted results in addition to raw permutation p-values. Pooled versions are retained as sensitivity analyses so that the effect of stratification remains visible.

## Candidate source: tissue subsampling

DNA carryover during tissue subsampling could affect samples handled consecutively by the same person on the same date.

- Use `date_subsampling`, `subsampler`, and the documented sample order.
- Compare relatedness of adjacent samples with a permutation baseline within each subsampling event.
- Review laboratory notes in `data/och_extractions_only.xlsx`.
- Preserve small groups and missing pairs in diagnostics rather than silently dropping them.

## Candidate source: DNA extraction

Carryover or tube-handling errors could affect samples processed consecutively during the same extraction event.

- Use `date_extracting`, `tube_stuffer`, and the documented sample order.
- Compare adjacent-pair relatedness with within-event permutations.
- Review whether flagged pairs share extraction plates, wells, staff, or notes.

## Candidate source: extraction plates

Transfer of DNA extracts to 96-well plates could produce spatial contamination.

- Reconstruct wells from `elution[1-4]_plateid`, row, and column fields.
- Compare relatedness of neighboring wells with within-plate permutations.
- Flag duplicate, missing, or invalid well coordinates.

## Candidate source: library plates

Contamination before unique indexing could occur while DNA extracts are transferred to library plates or during early library construction.

- Use `Library Plate`, `Library plate row`, and `Library plate col`.
- Test whether neighboring wells have greater relatedness than expected within each plate.
- Link any spatial signal to extraction history and index assignments.

## Candidate source: index assignment

Duplicate or incorrect i5+i7 combinations within the same sequencing context can merge or misassign reads.

- Test index-pair uniqueness within test-lane and full-lane pools.
- Report missing indexes separately from duplicate indexes.
- Map affected libraries back to the pairwise relatedness table.

## Candidate source: dilution plates

Because libraries should already be uniquely indexed at normalization, a dilution-plate pattern may reflect an upstream problem rather than contamination introduced at dilution.

- Use `Dilution Plate`, `Dilution Plate Row`, and `Dilution Plate Col`.
- Test neighboring-well relatedness while interpreting any signal in light of earlier processing stages.

## Candidate source: sequencing-name assignment

Reusing a sequencing name for different libraries within the same pool or run can cause reads to be associated with the wrong specimen.

- Check `Test Lane Seq Name`, `NovoGeneSeqID`, `Full seq Name`, and applicable decode names for uniqueness.
- Evaluate uniqueness within the relevant pool and run, not only across the complete project.
- Trace conflicts to libraries, individuals, and relatedness pairs.

## Candidate source: decode files

Decode-file errors can break the mapping between Novogene names and PIRE library or sample identifiers.

- Compare `decode_sedlist.txt` with the expected metadata mapping for each sequencing run.
- Report unmatched decode entries, missing expected pairs, duplicate mappings, and affected individuals.
- The first-run file duplicates the first test lane; use the second sequencing-run copy for routine comparisons unless the original artifact is specifically needed.

## Candidate source: GenErode symlinks

Incorrect symlink names or targets can merge, omit, or mislabel raw-read inputs.

- Compare the captured modern and historical symlink listings with original FASTQ identifiers.
- Normalize identifiers only for comparison and preserve the original strings in diagnostics.
- Map discrepancies to samples and relatedness pairs.

## Evidence synthesis

The final analysis should produce a per-pair evidence table containing:

- relatedness and kinship estimates;
- population, era, and available sampling context;
- tissue and extraction-order proximity;
- extraction, library, and dilution-plate proximity;
- index and sequencing-name conflicts;
- decode and symlink discrepancies;
- laboratory notes and missing-data flags.

Candidate pairs should be prioritized by converging evidence. The summary must keep “possible contamination,” “possible sample misassignment,” and “plausible biological relatives” as distinct interpretations.
