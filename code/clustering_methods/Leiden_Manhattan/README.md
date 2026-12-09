# Leiden clustering with Manhattan distance

Groups molecules by their m6A patterns within each genomic window. The main notebooks use single-run Leiden; the consensus scripts combine repeated runs.

## Input paths

- LCL samples: `/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_samples_31samples.csv`
- m6A: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/extracted_results/m6a_by_chr/<sample>.ft_extracted_m6a.<chrom>.bed.gz`
- AS-FIRE results: `/project/spott/kevinluo/Fiber_seq/results/QTL/fireQTL/AS_fire_freq_results/combined_results/combined_AS_fire_freq_merged_peaks_window2000_firefreq0.1_het_only.rds`
- Saved selection: `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/summary tables/selection_signature.rds`
- Phasing: `/project/spott/1_Shared_projects/LCL_Fiber_seq/preprocess_final_merged_samples/<sample>/`
- Plotting tracks: nucleosome calls under `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/extracted_results/nuc_by_chr/`; TF footprints under `/project/spott/1_Shared_projects/LCL_Fiber_seq/FiberHMM/merged/combined/joint_trained_tracks/<chrom>/`.
- Example genes: `/project/spott/cshan/fiber-seq/code/Pol2/PolII/example_gene_list.tsv`
- Saved example regions/cohorts: `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/recurrent_patterns/tables/<group>/<gene>_clustering.rds`
- TSS annotation: `/project/spott/cshan/annotations/gencodev46_Ensembl_canonical_TSS.bed`
- Macrophage m6A root: `/project/spott/cshan/fiber-seq/macrophage_project/FiberHMM/extract/ft_result_dir/`

## Clustering steps

1. Keep reads spanning the selected window. AS-FIRE analyses additionally require phased heterozygotes with resolved focal alleles; promoter analyses pool fully spanning reads without this phasing filter.
2. Build a read-by-position matrix: `1` is a reported m6A call; `0` is no reported call at a covered position. `window_size=0` keeps each supplied position; larger bins use the mean call value within each bin.
3. Calculate **Manhattan distance**: `d(a,b) = sum(abs(a_j - b_j))`. On binary features, this counts positions where two reads differ.
4. Connect each read to its `k` nearest other reads. Keep an undirected edge if either read selected the other. Weight it by `exp(-distance/sigma)`; by default, `sigma` is the mean retained nearest-neighbor distance.
5. Run weighted Leiden clustering with the modularity objective. Main notebooks use `k=10`, resolution `1`, seed `1`, and no feature binning. The low-level `leiden_manhattan_cluster()` defaults to `k=50`, so callers set `k` explicitly.
6. Rename clusters by size (`cluster1` is largest), save assignments, and average each cluster's m6A signal. UMAP uses Manhattan distance for display; clusters come from the graph.

Footprints are added after clustering for visualization; m6A calls provide the clustering features.

## Consensus clustering steps

1. Build the Manhattan graph and run Leiden 100 times with different seeds at the same resolution.
2. For each read pair, calculate the fraction of runs placing them together. Use that fraction as their consensus edge weight.
3. Remove self-edges and weights below `0.5`. Reconnect an isolated read to its strongest co-clustering partners if it had any positive connection.
4. Run Leiden 100 times on this graph. Recalculate the consensus graph until all runs give the same grouping, ignoring label names, or 10 rounds finish.
5. Save assignments and convergence status. Without convergence, retain the first seed's partition from the last round and issue a warning.

The gene consensus runner defaults to `k=10`, resolution `1`, seeds 1–100. `CONSENSUS_K`, `CONSENSUS_RESOLUTION`, and `CONSENSUS_FLANK` change settings/window size. `CONSENSUS_PLOTS=false` skips per-gene figures.

## Output paths and plots

LCL root: `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/`

- `AS_FIRE/<region>/bin0/k10/resolution1/tables/`: `clustering.rds`, `fiberseq_annotated_clustering.rds`, assignments, and supporting tables.
- `AS_FIRE/<region>/bin0/k10/resolution1/plots/`: m6A/footprint heatmaps, read footprints, occupancy profiles, cluster/sample/allele proportions, and UMAP overviews. Graph PDFs include `knn_graph.pdf`, `knn_graph_by_allele.pdf`, `knn_allele_composition.pdf`, and `knn_allele_connectivity.pdf`.
- `summary tables/`: region selection, saved result paths, and run summaries.
- `promoter_example/` and `test_promoters/`: promoter example panels and data.
- `diff_avg_m6a/<region>/tables/pairwise_m6a_delta.tsv` and `diff_avg_m6a/<region>/plots/pairwise_m6a_delta.pdf`: pairwise cluster m6A differences with raw values and a 25-bp rolling mean in the LCL notebook.
- `parameters_test/tables/parameter_runs.tsv` and `parameter_summary.tsv`: parameter sweep results; `parameters_test/plots/n_clusters_heatmap.pdf` shows median cluster numbers.
- `parameters_test/plots/parameter_test_consensus/<group>/<gene>/`: single-run/consensus m6A heatmaps; matching assignments are under `parameters_test/tables/parameter_test_consensus/`.
- `parameters_test/tables/consensus_cluster/<group>/<gene>_read_clusters.tsv` and `consensus_summary.tsv`: default consensus assignments and summary.
- `parameters_test/plots/consensus_cluster_k10_n1_original/<group>/<gene>/`: default consensus m6A and footprint PDFs. Other settings use `consensus_cluster_k<K>_n<R>`; flank overrides use `tss_<window>_consensus_k<K>_n<R>` in both `tables/` and `plots/`.
- `permute_clusters/tables/`: observed/shuffled statistics. Paired heatmaps are in `parameters_test/plots/permutation/`, with data in `parameters_test/tables/permutation/`.
- `parameters_test/logs/`: parameter/consensus Slurm logs.

LCL HTML: `/project/spott/cshan/fiber-seq/code/docs/leiden_LCL_top10_asfire_het_2kb.html`

Macrophage root: `/project/spott/cshan/fiber-seq/macrophage_project/clustering_TSS_methods/Leiden_Manhattan/TSS_2000bp_window_span/`. Per-region tables contain assignments, graph edges, features, profiles, and parameters. PDFs show m6A heatmaps, cluster profiles, methylation lines, and timepoint composition; combined tables are in `summary/`.

## Scripts

- `leiden_manhattan_functions.r`: builds features and graphs, runs single/consensus Leiden, and summarizes clusters.
- `leiden_manhattan_plots.r`: supplies m6A, footprint, UMAP, graph, and composition plots.
- `leiden_LCL.Rmd`: analyzes the top ten heterozygous AS-FIRE regions and additional promoters, saving figures and an HTML report.
- `marcophage_leiden_manhattan.Rmd`: clusters eight early-response promoters across four LPS timepoints.
- `testing_clustering_parameters.Rmd`: compares neighbor counts and resolutions at the rank-1 AS-FIRE region.
- `diff_avg_m6a.R`: calculates and plots differences between cluster-average m6A profiles.
- `parameters_test/parameters_test.R`: sweeps neighbors, resolution, and seed across example genes. `parameters_test.sh` submits it to Slurm.
- `parameters_test/parameters_test_plots.R`: compares single-run/consensus assignments and heatmaps. `parameters_test_plots.sh` submits it.
- `parameters_test/consensus_cluster_genes.R`: saves per-gene consensus assignments, summaries, and optional plots. `consensus_cluster_genes.sh` submits it.
- `permutation/permute_clusters.R`: shuffles m6A columns across reads, reclusters, and compares observed/shuffled statistics and heatmaps.
- `permutation/permute_clusters_side_by_side.sh`: submits that script to redraw paired heatmaps, reusing saved permutation tables when available.
