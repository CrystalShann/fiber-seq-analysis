# Pol II analyses

- [dominant_tss](dominant_tss/README.md): builds a FANTOM5 consensus and selects a dominant CAGE-supported TSS per gene.
- [cal_pausing_index](cal_pausing_index/README.md): calculates promoter/gene-body Pol II density and the pausing index.
- [clustering_Pol2](clustering_Pol2/README.md): pools footprint-positive promoter molecules, clusters their m6A profiles, and summarizes chromatin features.
- [PolII](PolII/README.md): analyzes curated example genes, read features, CpG methylation, and recurring cluster patterns.
- [intergenic_Pol2](intergenic_Pol2/README.md): compares intergenic Pol II peaks with promoter peaks using FIRE, footprints, m6A, and chromatin annotations.

Inputs are mainly `/project/spott/1_Shared_projects/LCL_Fiber_seq/` and `/project/spott/cshan/annotations/LCL_public_data/`. Results are under `/project/spott/cshan/fiber-seq/LCL_project/Pol2/`; dominant-TSS annotations are under `/project/spott/cshan/annotations/fantom5_LCL/`.

Choose the relevant subworkflow rather than running every folder in order. Follow its README for prerequisites, job commands, and exact files.
