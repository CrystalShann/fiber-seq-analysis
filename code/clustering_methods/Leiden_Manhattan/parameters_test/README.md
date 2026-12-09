# Leiden parameter and consensus runs

- `parameters_test.R`: sweeps neighbors, resolution, and seed across the Pol II example genes and saves cluster-size summaries.
- `parameters_test.sh`: submits that sweep to Slurm.
- `parameters_test_plots.R`: compares single-run and consensus clustering across the sweep and saves assignments and m6A heatmaps.
- `parameters_test_plots.sh`: submits those comparisons after the sweep has finished.
- `consensus_cluster_genes.R`: runs one selected consensus setting for each gene and saves assignments and optional m6A/footprint plots.
- `consensus_cluster_genes.sh`: submits that consensus run.

Inputs: `/project/spott/cshan/fiber-seq/code/Pol2/PolII/example_gene_list.tsv`, saved regions under `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/recurrent_patterns/tables/`, and the LCL source data in the [parent README](../README.md).

Outputs: `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/parameters_test/{tables,plots,logs}/`. Main tables are `parameter_runs.tsv`, `parameter_summary.tsv`, `consensus_comparison_runs.tsv`, and per-run assignments. The parent README explains consensus steps and run-folder names.

Create the log directory before submission. From the project root, use `sbatch code/clustering_methods/Leiden_Manhattan/parameters_test/<script>.sh`. Run the sweep before its comparison plots; `consensus_cluster_genes.sh` can run separately once original gene regions exist. Set `CONSENSUS_K`, `CONSENSUS_RESOLUTION`, and optionally `CONSENSUS_FLANK` for the desired consensus run.
