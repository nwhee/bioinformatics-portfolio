#!/bin/bash

#SBATCH -J indexing

#SBATCH -N 2

#SBATCH -n 16

#SBATCH -o output_%j.txt

#SBATCH -e error_%j.txt

#SBATCH -t 24:00:00

# *Indexing the genome*

# Load modules

module load anaconda3/2024.06

# Activate the STAR conda environment

source activate /courses/BIOL2406.202710/shared/star_env

# Run the indexing command (customize to reflect names and locations of files)

STAR --runMode genomeGenerate --genomeFastaFiles <INPUT_FILE> --sjdbGTFfile <ANNOTATION_FILE> --runThreadN 16

