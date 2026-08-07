# Task 13 plan — historical versus contemporary relatedness

Status: complete. Implemented in `scripts/13_historical_vs_contemporary_relatedness.R` for GitHub Issue #5.

## Goal

Test whether within-collection relatedness is higher in contemporary than historical collections while accounting for sampling location, population affiliation, ancestry similarity, and the non-independence of pairwise observations.

## Inputs

- `output/relatedness/relatedness_master_metadata.csv`
- `data/ngsRemix/ngsremix_fixed_k3`
- `data/ngsRemix/ngsremix_fixed_k3.anccoef`

## Population and ancestry assignments

Era and location are parsed from the validated specimen identifiers. The six paired-ancestry probabilities for K = 3 are converted to marginal ancestry proportions:

```text
q1 = p11 + 0.5 × (p12 + p13)
q2 = p22 + 0.5 × (p12 + p23)
q3 = p33 + 0.5 × (p13 + p23)
```

Dominant ancestry affiliation is the largest of `q1`, `q2`, and `q3`. Pairwise ancestry distance is one half of the L1 distance between the two marginal ancestry vectors.

## Identifiability audit

CAT and TUM contain both eras, but era and dominant ancestry affiliation have limited overlap. At CAT, all 63 contemporary individuals are K1 and all 41 historical individuals are K2. TUM K2 is the only location-by-ancestry group containing both eras: 13 contemporary and 25 historical individuals. BUR is contemporary only and CAN is historical only.

## Primary test

1. Restrict to the 38 TUM K2 individuals and their complete 703-pair matrix.
2. Fit relatedness as a quadratic function of pairwise ancestry distance and retain residual relatedness.
3. Calculate the difference between mean contemporary–contemporary and historical–historical residual relatedness.
4. Permute individual era labels 10,000 times within TUM K2, preserving the observed era sample sizes and all pair dependencies.
5. Report one-sided enrichment and two-sided empirical p-values with the fixed seed `123`.

## Sensitivity test

Use all 190 CAT and TUM individuals and all 9,011 within-location pairs. Fit a dyadic regression containing pair-era status, location, ancestry distance, and squared ancestry distance. Permute individual era labels within location 10,000 times. Treat this as model-dependent sensitivity evidence because CAT lacks ancestry-cluster overlap between eras.

BUR and CAN are reported descriptively but excluded from inferential era contrasts because each contains only one era.

## Result

Within TUM K2, contemporary mean relatedness was `0.11342` and historical mean relatedness was `0.03816`. The raw difference was `0.07525`; after continuous ancestry adjustment, the primary difference was `0.06252`. None of 10,000 era-label permutations matched the observed effect (`p = 0.00010` with the plus-one correction).

The CAT/TUM sensitivity coefficient was `0.06437` (`p = 0.00010`), but it depends on extrapolation across limited ancestry overlap and is not the primary inference.

## Outputs

- `output/TODO-13/`

