# Single-molecule autocorrelation clustering

Groups molecules by the spacing patterns of m6A calls within selected LCL AS-FIRE windows.

## Input paths

- Regions/samples: `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/summary tables/selection_signature.rds`
- Sample metadata: `/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/LCL_sample_metatable_merged_samples_31samples.csv`
- m6A: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/extracted_results/m6a_by_chr/<sample>.ft_extracted_m6a.<chrom>.bed.gz`
- Phased variants/read phasing: `/project/spott/1_Shared_projects/LCL_Fiber_seq/preprocess_final_merged_samples/<sample>/`
- Cached haplotags: `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/phase_summary/<sample>_haplotags.rds`
- Nucleosome calls: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/extracted_results/nuc_by_chr/`
- TF footprints: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FiberHMM/merged/combined/joint_trained_tracks/<chrom>/`

The runner can reuse a selection signature from an existing autocorrelation run or recover region/sample metadata from the ten original Leiden results.

## Calculation and clustering

1. Center a 2,000-bp window on each lead SNP. Keep fully spanning reads with HP1/HP2 phasing, a heterozygous focal genotype, and a resolved REF/ALT allele.
2. Build a binary matrix with one column per genomic base. A reported m6A call is `1`; a covered base without a call is `0`. The input builder drops reads with no in-window calls.
3. Calculate each read's autocorrelation function (ACF). Subtract its mean call value, then compare the centered vector with itself at each lag. For centered values `u` and length `L`, `ACF(k) = sum(u[t]*u[t+k], t=1..L-k) / sum(u[t]^2, t=1..L)`. The denominator is fixed across lags, without an extra overlap correction. Constant reads have undefined ACF and are excluded from clustering.
4. Use lags 0–1,999 bp by default. Center ACF columns and run PCA without variance scaling, retaining up to 50 PCs as allowed by matrix size.
5. Calculate **correlation distance between PCA score rows**: `1 - Pearson correlation`. Find exact nearest neighbors; the default count of 10 includes self, normally giving nine other neighbors.
6. Build a weighted fuzzy neighbor graph with `uwot`. Run Leiden modularity clustering at resolution `0.4`, seed `0`. UMAP displays reads; clustering uses the graph. This pipeline uses one seeded Leiden run and **does not perform consensus clustering**.
7. Summarize cluster-average ACF, SD/SEM, sample composition, and REF/ALT patterns. Saved peak summaries find the strongest positive local ACF peak from 140–250 bp; the report also shows repeat-length candidates in a 120–250 bp view.

A separate report comparison clusters the same binary m6A reads using Manhattan distance (`k=10`, resolution `1`, seed `1`) and then averages ACF within those clusters. This also uses a single Leiden run.

## Output paths

Root: `/project/spott/cshan/fiber-seq/LCL_project/auto_correlation/resolution04/`

- `inputs/selection_signature.rds`: selected regions/samples.
- `inputs/report_run.rds`: settings and provenance.
- `inputs/<region>/m6a_input.rds`: cached binary matrix and read metadata.
- `outputs/<region>/report_data.rds`: assignments, per-read ACF, UMAP, graph edges, cluster/allele summary tables, and plotting data.
- `outputs/<region>/autocorrelation/*.pdf`: plots using ACF clusters.
- `outputs/<region>/leiden/m6a_leiden_*.pdf`: comparison plots using direct m6A clusters.
- Default knitted HTML: `/project/spott/cshan/fiber-seq/code/clustering_methods/auto_correlation/06_autocorrelation.html`.

## Plots

- `cluster_average_acf.pdf` and `cluster_average_acf_25_750bp.pdf`: average ACF by cluster.
- `allele_average_acf_25_750bp.pdf` and `haplotype_median_acf_25_750bp.pdf`: mean/median ACF by allele.
- `acf_and_m6a_heatmaps.pdf`: per-read ACF and genomic m6A in the same order.
- `umap.pdf` and `knn_graph.pdf`: UMAP and the saved neighbor graph.
- `fig1_read_footprints.pdf`, `heatmap_m6a_footprints.pdf`, and `fig2_occupancy_by_cluster.pdf`: read footprints, heatmaps, and occupancy profiles.
- `fiberseq_profiles_composition.pdf`, `fiberseq_cluster_proportions.pdf`, `sample_composition.pdf`, and `allele_cluster_proportions.pdf`: signal and composition summaries.
- `fiberseq_umap_overview.pdf` and `fiberseq_haplotype_example.pdf`: combined UMAP, allele, and signal panels.
- HTML-only figures additionally show per-fiber ACF, coverage, repeat-length candidates, and peak frequencies. The `leiden/` PDFs repeat the main comparisons using direct m6A clusters.

## Scripts and run order

- `01_prepare_m6a_input.R`: builds fully spanning, phased m6A matrices.
- `02_compute_autocorrelations.R`: calculates per-read ACF and flags constant reads.
- `03_cluster_autocorrelations.R`: runs PCA, correlation-distance neighbors, fuzzy-graph Leiden, and UMAP.
- `04_summarize_autocorrelations.R`: summarizes ACF, peaks, samples, and alleles. It checks duplicate physical molecules before counting them once in allele summaries.
- `05_run_autocorrelation.R`: runs the calculation, caches inputs, and saves report bundles with footprint data.
- `06_autocorrelation.Rmd`: draws PDFs/HTML and runs the direct-m6A comparison.

From `/project/spott/cshan/fiber-seq`, run `Rscript code/clustering_methods/auto_correlation/05_run_autocorrelation.R`, then knit `06_autocorrelation.Rmd`. Use `--region <region_id>` for one region or `--output-dir <path>` for another folder; set the notebook's `output_dir` accordingly. Matching caches are reused; changed settings or inputs trigger recomputation.
