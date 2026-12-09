# Promoter m6A topic models

- `topic_modelling_functions.r`: builds topic-model inputs, fits models, and supplies topic-specific methylation/footprint plots.
- `1_m6a_promoter_topic_modelling.Rmd`: prepares promoter matrices, fits multinomial/binomial topic models, compares topic counts, and plots topic profiles and molecule structure.
- `1_plot_promoter_regions.Rmd`: extracts and plots individual promoter regions alongside saved topic-model results.
- `2_topic_testing.Rmd`: compares topic usage across LPS timepoints and saves model/pseudobulk summaries and plots.

## Paths

- m6A inputs: `/project/spott/cshan/fiber-seq/macrophage_project/FiberHMM/extract/ft_result_dir/`
- CAGE anchors: `/project/spott/cshan/fiber-seq/macrophage_project/annotations/fantom5_thp1/THP1.consensus.CAGE_peaks.dominantPerGene.bed.gz`
- Additional TSS annotation: `/project/spott/cshan/annotations/TSS.gencode.v49.bed`
- Model output root: `/project/spott/cshan/fiber-seq/macrophage_project/topic_model/promoters/`
- Models/data: `<gene>/region_met_data_<gene>.rds`, `fit_multinom_metA_<gene>.rds`, and `fit_binom_metA_<gene>.rds` under each gene folder.
- Figures: per-gene topic models, topic-count comparisons, molecule structure/PCA, and m6A profiles under the model output root.
- Time comparisons: `/project/spott/cshan/fiber-seq/macrophage_project/topic_model/promoters/topic_time_lm_results.tsv` and the notebook's pseudobulk outputs.
- Region extractions: `/project/spott/cshan/fiber-seq/macrophage_project/topic_model/region_plots/early_repsonse_genes/promoters/`
- Region figures: `/project/spott/cshan/fiber-seq/macrophage_project/topic_model/region_plots/read_region_extraction/results/plots/region_examples/promoters/`

## Run order

Check the paths/settings in each notebook. Render `1_m6a_promoter_topic_modelling.Rmd` first, then `2_topic_testing.Rmd` for timepoint comparisons and `1_plot_promoter_regions.Rmd` for region examples. The notebooks source the function library themselves.
