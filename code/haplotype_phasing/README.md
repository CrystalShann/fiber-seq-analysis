# LCL haplotype and allele helpers

- `LCL_phasing.r`: finds each sample's phase block at a focal SNP, matches read HP1/HP2 tags, resolves REF/ALT from the phased genotype, and filters to resolved heterozygous reads. It also caches phasing data.
- `LCL_phased_m6a_input.r`: builds fully spanning binary m6A matrices for the selected regions using that allele filter.

## Paths and use

- Phasing inputs: `/project/spott/1_Shared_projects/LCL_Fiber_seq/preprocess_final_merged_samples/<sample>/`, including phased VCFs, `blocks.tsv`, and `read-level-phasing.tsv`.
- m6A: `/project/spott/1_Shared_projects/LCL_Fiber_seq/FIRE/results/<sample>/extracted_results/m6a_by_chr/`
- Samples/regions: supplied by the caller; the LCL clustering workflows use metadata under `/project/spott/1_Shared_projects/LCL_Fiber_seq/Data/`.
- Existing cache used by LCL clustering: `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/phase_summary/<sample>_haplotags.rds`.

These are shared functions, not standalone analyses. Source the parsing and Leiden functions before `LCL_phasing.r`, then load `LCL_phased_m6a_input.r`. Callers supply the region and paths and save returned matrices/read metadata in their own result folders. See [autocorrelation](../clustering_methods/auto_correlation/README.md) for an end-to-end runner.
