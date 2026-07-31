# Task 02 plan — calculate pairwise relatedness

Status: complete. Implemented in `scripts/02_calculate_relatedness_metrics.R`.

## Goal

Convert NGSremix identity-by-descent coefficients into a named, reusable table of undirected specimen pairs.

## Inputs

- `data/ngsRemix/ngsremix_fixed_k3`
- `output/relatedness/relatedness_master_metadata.csv`

## Method

1. Validate NGSremix indices against the master metadata.
2. Attach specimen identifiers to both members of each pair.
3. Calculate `relatedness = 0.5 × k1 + k2`.
4. Calculate `kinship = 0.25 × k1 + 0.5 × k2`.
5. Store a stable undirected pair key and preserve the original coefficients.

## Output

- `output/relatedness/ngsremix_relatedness_pairs.csv`

Report invalid indices, duplicate pairs, self-pairs, and missing sample mappings.

## Observed result

The named pairwise table is stored at `output/relatedness/ngsremix_relatedness_pairs.csv`.
