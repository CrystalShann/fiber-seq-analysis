# Pol II clustering helpers

- `config.yaml`: input/output paths, cohort settings, tools, and clustering parameters.
- `pol2_clustering_functions.R`: prepares eligible promoters/molecules, builds features, runs clustering, and writes main result tables.
- `pol2_molecule_tables.R`: projects additional molecules onto existing clusters and extracts nucleosome/TF tracks for assigned molecules.
- `pol2_observed_profiles.R`: builds masks of observed m6A sites across all full-window reads and prepares profiles for display.
- `pol2_clustering_plots.R`: builds cluster, molecule, promoter, and chromatin-feature figures and their supporting tables.

These are loaded by `../01_run_pol2_clustering.R`; use the [parent workflow](../README.md) rather than running the helper files individually. Paths are configured in `/project/spott/cshan/fiber-seq/code/Pol2/clustering_Pol2/pol2_chip_cluster_utils/config.yaml`. Default outputs are `/project/spott/cshan/fiber-seq/LCL_project/Pol2/clustering_Pol2/{tables,plots}/`.
