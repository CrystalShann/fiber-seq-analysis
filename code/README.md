# Fiber-seq analysis code

Start with the README for the analysis you need. Each analysis folder documents its scripts and input/output locations; folders of shared functions are loaded by the analysis scripts.

- [Pol2](Pol2/README.md): TSS selection, Pol II pausing, promoter clustering, and intergenic Pol II comparisons.
- [clustering_methods](clustering_methods/README.md): clustering directly on m6A patterns or on autocorrelation profiles.
- [co-accessibility](co-accessibility/README.md): accessibility of cCRE pairs on the same molecule, including allele-specific analyses.
- [divergent_tss_enhancer](divergent_tss_enhancer/README.md): GRO-cap TSS calls, divergent/unidirectional chromatin comparisons, and Puffin predictions.
- [entropy](entropy/README.md): promoter cluster entropy and related diversity measures.
- [fire_frequency](fire_frequency/README.md): macrophage FIRE-frequency changes and TF motif enrichment.
- [haplotype_phasing](haplotype_phasing/README.md): shared LCL read-phasing and allele-aware m6A input helpers.
- [nucleosome_positioning](nucleosome_positioning/README.md): nucleosome positions and occupancy within existing m6A clusters.
- [parsing_functions](parsing_functions/README.md): shared file readers, region extraction, statistics, and plotting helpers.
- [topic_model](topic_model/README.md): promoter m6A topic models across the LPS time course.

## Common paths and running code

- Project: `/project/spott/cshan/fiber-seq/`
- LCL source data: `/project/spott/1_Shared_projects/LCL_Fiber_seq/`
- Macrophage FIRE source data: `/project/spott/lizarraga/pacbio_analysis/macrophage_project/merged_hifi_bams/FIRE/`
- Annotations: `/project/spott/cshan/annotations/`
- Main result roots: `/project/spott/cshan/fiber-seq/LCL_project/` and `/project/spott/cshan/fiber-seq/macrophage_project/`
- Shared job logs: `/project/spott/cshan/fiber-seq/results/logs/`; some workflows use their own output directories.

Run commands from the project root unless a folder README says otherwise. Complete data-preparation jobs before downstream calculations and reports. Shell scripts differ: some are submitted with `sbatch`, while others submit dependent jobs when called with `bash`; use the command documented for that script. RNA is outside this documentation index.
