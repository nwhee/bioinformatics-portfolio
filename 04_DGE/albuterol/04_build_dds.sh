#!/bin/bash

#SBATCH -J build_dds

#SBATCH -N 1

#SBATCH -n 1

#SBATCH --mem=16G

#SBATCH -o build_dds_%j.txt

#SBATCH -e build_dds_%j.txt

#SBATCH -t 12:00:00

# *Building the DESeq2 object and running the analysis*
# Runs 04_build_dds.R, which also renders 05_analysis.Rmd.
# Results go to results/<treatment>/

set -euo pipefail

# Use the exact labels from the condition column of samples.csv
TREATMENT="alb"
CONTROL="untrt"

module purge

# Load R -- use the lines that worked when you tested on the login node:
# Option A (R module):
module load R/4.4.1

# Make sure a personal R library exists, so packages can be installed in a batch job
Rscript -e 'dir.create(Sys.getenv("R_LIBS_USER"), recursive = TRUE, showWarnings = FALSE)'

Rscript 04_build_dds.R samples.csv "$TREATMENT" "$CONTROL"
