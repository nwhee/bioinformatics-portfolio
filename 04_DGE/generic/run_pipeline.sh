#!/bin/bash

# *Running the whole pipeline*
# Fill in the placeholders in each script and samples.csv first, then run this from this folder:
#   bash run_pipeline.sh
# Each step is submitted as its own Slurm job. A job waits until the job(s)
# it depends on finish successfully, and is cancelled if one of them fails.

set -euo pipefail

# Install any missing R packages now, on the login node. Compute nodes may not
# have internet access, so the R step can't download packages itself.
# Use the same R module as 04_build_dds.sh.
module load R/4.4.1
Rscript -e 'dir.create(Sys.getenv("R_LIBS_USER"), recursive = TRUE, showWarnings = FALSE)'
Rscript -e '
  options(timeout = 3600)
  # Get ready-built Linux packages so nothing has to be compiled
  # (compiling fs and png needs tools the cluster does not have)
  options(repos = c(CRAN = "https://packagemanager.posit.co/cran/__linux__/rhel9/latest"),
    HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(),
      paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  pkgs <- c("DESeq2", "org.Hs.eg.db", "AnnotationDbi", "ComplexHeatmap", "rmarkdown", "ragg")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0)
    BiocManager::install(missing, update = FALSE, ask = FALSE)
  stopifnot("Some R packages failed to install" =
    all(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)))
'

# Downloading/QC and indexing don't depend on each other, so they run at the same time
index=$(sbatch --parsable 00_index.sh)
qc=$(sbatch --parsable 01_accession_qc.sh)

# Aligning needs both the fastq files and the genome index
align=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:$qc:$index 02_align.sh)

# Counting needs the bam files
counts=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:$align 03_counts.sh)

# The DESeq2 analysis needs the counts table
dds=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:$counts 04_build_dds.sh)

echo "Submitted: qc=$qc index=$index align=$align counts=$counts dds=$dds"
echo "Check progress with: squeue -u \$USER"
