#!/bin/bash

# *Running the whole pipeline*
# Fill in the placeholders in each script and samples.csv first, then run this from this folder:
#   bash run_pipeline.sh
# Each step is submitted as its own Slurm job. A job waits until the job(s)
# it depends on finish successfully, and is cancelled if one of them fails.

set -euo pipefail

# Downloading/QC and indexing don't depend on each other, so they run at the same time
index=$(sbatch --parsable 00_index.sh)
qc=$(sbatch --parsable 01_accession_qc.sh)

# Aligning needs both the fastq files and the genome index
align=$(sbatch --parsable --dependency=afterok:$qc:$index 02_align.sh)

# Counting needs the bam files
counts=$(sbatch --parsable --dependency=afterok:$align 03_counts.sh)

# The DESeq2 analysis needs the counts table
dds=$(sbatch --parsable --dependency=afterok:$counts 04_build_dds.sh)

echo "Submitted: qc=$qc index=$index align=$align counts=$counts dds=$dds"
echo "Check progress with: squeue -u \$USER"
