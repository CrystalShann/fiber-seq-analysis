#!/bin/bash
# Knit the complete report with folded code and embedded example-gene figures.
#SBATCH --job-name=knit_canonical_entropy
#SBATCH --account=pi-spott
#SBATCH --partition=caslake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/project/spott/cshan/fiber-seq/LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb/consensus_k15_n0.5/logs/report_%j.log
set -euo pipefail
export LC_ALL=C LANG=C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export LD_LIBRARY_PATH="/software/gcc-12.2.0-el8-x86_64/lib64:/software/openblas-0.3.29-el8-x86_64/lib:/software/glpk-5.0-el8-x86_64/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export R_LIBS_USER="/project/spott/cshan/Rlibs/x86_64-pc-linux-gnu-library/4.4"
export RSTUDIO_PANDOC=/software/pandoc-2.17.1.1-el8-x86_64/bin
cd /project/spott/cshan/fiber-seq
/software/R-4.4.1-el8-x86_64/bin/Rscript --vanilla - <<'RS'
project <- getwd()
run <- file.path(project, "LCL_project/entropy/molecule_cluster_entropy/gencode_v46_autosomal_tss_1kb/consensus_k15_n0.5")
destination <- file.path(project, "docs/annotate_promoter_cluster/all_protein_coding_TSS_entropy.html")
# Render in a temporary directory; replace the published local HTML only after a successful knit.
render_report <- function() {
  staging <- tempfile(".report-render-", tmpdir = run)
  dir.create(staging)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  html <- rmarkdown::render(
    file.path(project, "code/entropy/genomewide_canonical/all_protein_coding_TSS_entropy.rmd"),
    output_file = basename(destination), output_dir = staging,
    intermediates_dir = staging, envir = new.env(parent = globalenv()), quiet = FALSE)
  stopifnot(file.exists(html), file.info(html)$size > 0)
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  if (!file.rename(html, destination)) stop("Cannot move rendered report to ", destination)
  message("Report saved to ", destination)
}
render_report()
RS
