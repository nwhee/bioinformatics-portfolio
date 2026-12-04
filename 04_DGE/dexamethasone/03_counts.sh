#!/bin/bash
#SBATCH --job-name=counts
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=featureCounts_%j.log
#SBATCH --error=featureCounts_%j.err


# *Generating a counts table*

# Activate conda environment
module load anaconda3/2024.06
source activate /courses/BIOL2406.202710/shared/subread_env

# Generate counts from bam files
featureCounts -a ref/Homo_sapiens.GRCh38.115.gtf  \
        -p --countReadPairs \
        -o counts.txt \
        -T 8 \
        bams/*.bam

