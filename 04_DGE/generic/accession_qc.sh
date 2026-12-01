#!/bin/bash

#SBATCH -J accession_qc

#SBATCH -N 1

#SBATCH -n 4

#SBATCH -t 12:00:00

#SBATCH -o prefetch_%j.out

#SBATCH -e prefetch_%j.err

#SBATCH -t 8:00:00

#SBATCH --mem=16G

# *Accessing the required data*

module load sratoolkit/12Dec2024

# edit the accession numbers in accession.txt
prefetch --option-file accession.txt --output-directory sra_files

for f in sra_files/SRR*/SRR*.sra; do
        fasterq-dump --split-3 --threads 4 --outdir fastq_files --temp /tmp "$f"
done

fasterq-dump --split-3 --threads 4 --outdir fastq_files --temp /tmp sra_files/SRR*/SRR*.sra


# *Assessing the quality of the fastq files*"
