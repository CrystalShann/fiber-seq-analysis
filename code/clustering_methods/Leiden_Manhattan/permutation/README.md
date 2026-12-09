# Permuted m6A clustering

- `permute_clusters.R`: independently shuffles each m6A column across reads, reclusters each shuffled matrix, and compares modularity, cluster sizes, and neighbor distances with the observed matrix. It also plots observed versus first-permutation heatmaps.
- `permute_clusters_side_by_side.sh`: submits the script for paired figures, reusing saved permutation tables when available. If tables are missing, the script also computes them.

Inputs: `/project/spott/cshan/fiber-seq/code/Pol2/PolII/example_gene_list.tsv`, original regions/assignments under `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/recurrent_patterns/tables/`, and the corresponding LCL m6A calls.

Outputs: `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/permute_clusters/tables/` for permutation statistics; `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/parameters_test/{tables,plots}/permutation/` for paired figures and supporting data.

After the original example-gene clustering exists, create `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/parameters_test/logs/` and submit `sbatch code/clustering_methods/Leiden_Manhattan/permutation/permute_clusters_side_by_side.sh` from the project root. The full calculation uses 10,000 permutations per gene; the source header also gives the larger-job submission command.
