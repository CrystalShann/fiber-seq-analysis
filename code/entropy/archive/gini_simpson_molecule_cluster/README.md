# Gini-Simpson molecule-cluster diversity

- `simpson_functions.R`: reads existing promoter assignments, calculates `1-sum(p_i^2)`, normalized diversity, and inverse Simpson diversity, and relates these to promoter chromatin features. It reuses existing clusters.

Inputs: `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/` for read features/assignments, `/project/spott/cshan/fiber-seq/LCL_project/entropy/molecule_cluster_entropy/tss_2kb_k10_n1_non_consensus/tables/` for Shannon results, and the LCL footprint sources used by the shared helpers.

Outputs: `/project/spott/cshan/fiber-seq/LCL_project/entropy/archive/gini_simpson_molecule_cluster/`. The script writes tables; the Gini-Simpson section of `../entropy_features.rmd` draws summaries.

From the project root, run `bash code/Pol2/PolII/run_gene_examples.sh code/entropy/archive/gini_simpson_molecule_cluster/simpson_functions.R`. Set `GINI_MODE=diversity-only` to export diversity without feature extraction.
