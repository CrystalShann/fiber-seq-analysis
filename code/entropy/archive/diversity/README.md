# Cluster-profile Manhattan diversity

- `diversity_functions.R`: calculates cluster proportions and mean m6A profiles, then their abundance-weighted Manhattan distance. It also summarizes groups, converts the distance to a diversity score, and provides descriptive GO rank summaries.

For cluster proportions `p_i`, mean profiles `mu_i`, and window width `L`, calculate `Q = sum(p_i*p_j*Manhattan(mu_i,mu_j))/L`. The reported transformed score is `1/(1-Q)`. The denominator includes every genomic base in the window.

This is a function library loaded by `/project/spott/cshan/fiber-seq/code/entropy/archive/diversity_features.rmd`. Inputs include consensus assignments under `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/parameters_test/tables/` and the corresponding full-span m6A matrices. Run the notebook after its selected consensus assignments exist.

Outputs: `/project/spott/cshan/fiber-seq/LCL_project/entropy/archive/diversity/consensus_k<K>_n<R>/{tables,plots}/`, including `tables/gene_diversity.tsv` and gene-group/feature/ranking plots.
