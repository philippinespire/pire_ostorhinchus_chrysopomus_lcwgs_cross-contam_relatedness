# Task 04 plate-effect extension — tube stuffer and 2D adjacency

This Issue 7 extension links task 04 tube-stuffer metadata to the two-dimensional extraction-plate neighbor graph from task 05. It uses 10,000 constrained permutations with seed `123` and reports Benjamini–Hochberg false-discovery-rate corrections.

## Result summary

All 397 same-location and same-era orthogonal neighbor pairs had complete tube-stuffer and extraction-date metadata. There were 373 same-stuffer pairs and only 24 different-stuffer pairs.

The primary test holds the observed tube-stuffer layout fixed and permutes specimen identities within plate, era, location, and extraction date. Two of seven multi-stuffer strata were FDR significant:

- `Mix-A_005|1 | historical | CAN`: observed `0.11097`, permutation mean `0.09814`, `p = 0.01020`, `q = 0.03570`.
- `Och-A_001|1 | historical | CAT`: observed `0.05897`, permutation mean `0.05095`, `p = 0.00590`, `q = 0.03570`.

The single-stuffer `Mix-C_005|1 | contemporary | TUM` stratum is retained descriptively but excluded from the Issue 7 BH family because it cannot identify a tube-stuffer effect.

All seven multi-stuffer plate layouts were more spatially clustered by person than expected from label permutations (`q = 0.00010` each). This shows that tube stuffers worked in contiguous plate regions; it is not by itself evidence of contamination.

No same-minus-different-stuffer relatedness contrast passed FDR correction, and no individual tube-stuffer effect remained significant after BH correction. These secondary comparisons have limited power because only 24 observed edges crossed tube-stuffer boundaries.

## Figures

### Tube-stuffer plate layout

![Tube-stuffer layout on extraction plates](extraction_plate_tube_stuffer_layout.png)

### Primary observed versus permuted result

![Observed and permuted same-stuffer neighbor relatedness](extraction_plate_tube_stuffer_observed_vs_permuted.png)

### Same- versus different-stuffer neighbors

![Same- and different-stuffer neighbor relatedness](extraction_plate_tube_stuffer_same_vs_different.png)

### Person-specific effects

![Person-specific tube-stuffer plate-neighbor effects](extraction_plate_tube_stuffer_person_effect.png)

## Tables

- `extraction_plate_tube_stuffer_neighbor_pairs.csv`: all task 05 neighboring pairs annotated with endpoint tube stuffers and extraction dates.
- `extraction_plate_tube_stuffer_wells.csv`: the 277 wells represented in the neighbor graph and their plate/person assignments.
- `extraction_plate_tube_stuffer_stratum_summary.csv`: observed counts and descriptive metrics for eight plate/location/era strata.
- `extraction_plate_tube_stuffer_permutation_summary.csv`: primary and secondary permutation results, p-values, q-values, and testing-family flags.
- `extraction_plate_tube_stuffer_permutation_distributions.csv`: 240,000 stratum/metric permutation values.
- `extraction_plate_tube_stuffer_person_summary.csv`: person-specific observed and permuted effects.
- `extraction_plate_tube_stuffer_diagnostics.csv`: metadata completeness and inherited task 05 plate-reconstruction diagnostics.

## Interpretation limits

This analysis inherits task 05's handling of 77 duplicate well records and 1,065 records without usable plate coordinates. It is kept separate from task 12 to avoid double-counting extraction-plate evidence already represented by task 05.
