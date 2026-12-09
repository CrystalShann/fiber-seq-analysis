# Molecule-clustering methods

- [Leiden_Manhattan](Leiden_Manhattan/README.md): clusters m6A patterns using Manhattan nearest-neighbor graphs. Includes repeated-run consensus clustering, parameter comparisons, and footprint figures.
- [auto_correlation](auto_correlation/README.md): computes per-read autocorrelation, applies PCA, and clusters a correlation-distance graph with one seeded Leiden run.

LCL inputs mainly come from `/project/spott/1_Shared_projects/LCL_Fiber_seq/`. Outputs are `/project/spott/cshan/fiber-seq/LCL_project/Leiden_manhattan/` and `/project/spott/cshan/fiber-seq/LCL_project/auto_correlation/`. The Manhattan folder also has a macrophage workflow with its own paths. Follow the selected method's README for calculations, scripts, and plots.
