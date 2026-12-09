# Nucleosome positioning within m6A clusters

- `process_nuc_pos.R`: loads existing cluster assignments and FiberHMM tracks, orients positions to the TSS, and calculates occupancy and upstream/downstream nucleosome summaries.
- `plot_nuc_pos.R`: draws individual-read footprint tracks, cluster occupancy profiles, and position summaries.
- `nuc_pos.rmd`: selects regions, calls the processing/plotting functions, and saves tables and a report.
- [archive](archive/README.md): the older THP-1 CAGE-consensus preparation script.

## Input/output paths

- Promoter table currently configured in the notebook: `/project/spott/cshan/fiber-seq/macrophage_project/clustering_methods/hamming_hierarchical/promoter_regions_gencode_v49.tsv`
- Saved Leiden results currently configured: `/project/spott/cshan/fiber-seq/macrophage_project/clustering_methods/Leiden_Manhattan/`
- Canonical TSSs: `/project/spott/cshan/annotations/gencodev46_Ensembl_canonical_TSS.bed`
- Nucleosome footprints: `/project/spott/cshan/fiber-seq/macrophage_project/FiberHMM/extract/firehmm_footprint/`
- TF footprints: `/project/spott/cshan/fiber-seq/macrophage_project/FiberHMM/extract/firehmm_tf/ft_by_size/`
- Output root: `/project/spott/cshan/fiber-seq/macrophage_project/nucleosome_positioning/results/`
- Tables: `tables/region_anchors.tsv`, `reads_by_cluster.tsv`, `footprints_by_read.tsv.gz`, `read_position_summary.tsv`, `occupancy_by_cluster.tsv`, and `position_summary_by_cluster_timepoint.tsv`, all under `tables/`.
- Figures: `plots/<region>_fig1_read_footprints.pdf`, `<region>_fig2_occupancy_by_cluster.pdf`, and `<region>_position_summary.pdf`, all under `plots/`.

## Run

Open `nuc_pos.rmd`, confirm its promoter-table and saved-Leiden paths, and render it in the project R environment. The configured paths refer to an older result layout; the current macrophage Leiden notebook writes under `macrophage_project/clustering_TSS_methods/Leiden_Manhattan/TSS_2000bp_window_span/`. Select matching saved assignments and region bounds before running. Nucleosome measurements describe the existing m6A clusters.
