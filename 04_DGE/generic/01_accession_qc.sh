#!/bin/bash

#SBATCH -J accession_qc

#SBATCH -N 1

#SBATCH -n 4

#SBATCH -t 12:00:00

#SBATCH -o accession_qc_%j.out

#SBATCH -e accession_qc_%j.err

#SBATCH -t 8:00:00

#SBATCH --mem=16G


# *Accessing the required data*

module load sratoolkit/12Dec2024

# edit the accession numbers in accession.txt to change the files that are accessed
prefetch --option-file accession.txt --output-directory sra_files

for f in sra_files/SRR*/SRR*.sra; do
        fasterq-dump --split-3 --threads 4 --outdir fastq_files --temp /tmp "$f"
done

fasterq-dump --split-3 --threads 4 --outdir fastq_files --temp /tmp sra_files/SRR*/SRR*.sra


# *Assessing the quality of the fastq files*

# Stop job from running after error
set -euo pipefail

# Clear previously loaded modules
module purge

# Load modules for script
module load fastqc/0.12.1 anaconda3/2024.06

# Activate conda env for multiqc
source activate /courses/BIOL2406.202710/shared/multiqc_env

# Create a dir for the fastqc reports
mkdir -p fastqc_reports

# Run fastqc, 4 files at a time
fastqc -t 4 -o fastqc_reports fastq_files/*.fastq

# Run multiqc on the fastqc_reports
multiqc fastqc_reports -o multiqc_report
