# Recurring promoter-cluster features

- `01_summarize_recurrent_patterns.R`: rebuilds profiles and features for existing gene-specific clusters and summarizes their recurring patterns.
- `03_cluster_gene_summary.R`: combines saved read-bin measurements with cluster/archetype labels and draws a four-page cluster/gene summary.
- `run.sh`: submits both R scripts in order through the shared project R wrapper.

Inputs are saved assignments under `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/recurrent_patterns/tables/`, read features/bins under `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/read_features/`, and source LCL m6A/footprint data used by the shared helpers.

Outputs are under `/project/spott/cshan/fiber-seq/LCL_project/Pol2/PolII/recurrent_patterns/`: per-gene `read_features.tsv.gz`, `cluster_features.tsv`, and `cluster_profiles.tsv.gz` in `tables/<gene>/`; combined `03_*` tables in `tables/`; and `plots/03_cluster_gene_summary.pdf`.

After the parent folder's gene-example and read-feature steps finish, create `/project/spott/cshan/fiber-seq/results/logs/` and submit from the project root:

```bash
sbatch code/Pol2/PolII/recurrent_cluster_features/run.sh
```
