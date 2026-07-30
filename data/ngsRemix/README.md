# NGSremix results

This directory contains NGSremix output and the sample-order information needed to interpret it. NGSremix estimates relatedness while accounting for ancestry in admixed populations.

## Files

- `ngsremix_fixed_k3`: pairwise identity-by-descent estimates (`k0`, `k1`, and `k2`). The current workflow derives `relatedness = 0.5 × k1 + k2` and `kinship = 0.25 × k1 + 0.5 × k2`.
- `ngsremix_fixed_k3.anccoef`: ancestry coefficients associated with the NGSremix run. These support ancestry adjustment and should not be interpreted as pairwise relatedness estimates.
- `bam_list_all_fullpath.txt`: BAM paths in the order used to build the genotype-likelihood input. This order maps the numeric NGSremix indices to specimen names.
- `k1_k2_and_total_relatedness_script_ceb.R`: an exploratory R script that joins specimen information to the NGSremix output and generates relatedness summaries and plots. The numbered scripts in the repository-level `scripts/` directory define the current reproducible workflow.
- `plots/`: plots produced by the exploratory script.

Preserve the BAM-list order when reconstructing sample identities. Reordering or filtering it independently of the NGSremix result will assign pairwise estimates to the wrong samples.
