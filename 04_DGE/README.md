# 04_DGE

## Purpose

This directory contains all files and data associated with the DGE module.

## Setup

Copy the files within generic/ to a new folder. Follow the instructions in the README.md within generic or the new folder to start the pipeline.

#### Reasoning

I understand that it's possible to just have one set of scripts and to change the input/output folders for each run instead of copying the scripts. I think this way is slightly easier for the user, though there is a lot of redundancy. 

## Contents and Locations

Github Address: github.com/nwhee

generic:
- path: /courses/BIOL2406.202710/students/ding.jo/bioinformatics-portfolio/04_DGE/generic
- Contains
  - all generic scripts for the DGE pipeline:
    - 00_index.sh
    - 01_accession_qc.sh
    - 02_align.sh
    - 03_counts.sh
    - 04_build_dds.R
    - 04_build_dds.sh
    - 05_analysis.Rmd
    - run_pipeline.sh: runs the whole pipeline
  - accession.txt: contains accession numbers for accessing read files
  - samples.csv: contains information for each sample on cell line and treatment
  - ref: contains input files (reference sequence and annotation file)

dexamethasone:
- path: /courses/BIOL2406.202710/students/ding.jo/bioinformatics-portfolio/04_DGE/dexamethasone 
- Contains all files in generic, along with output data files for dexamethasone experiment

albuterol:
- path: /courses/BIOL2406.202710/students/ding.jo/bioinformatics-portfolio/04_DGE/albuterol
- Contains all files in generic, along with output data files for albuterol experiment

+## Reference files (not on GitHub; too large; can be provided upon request)

Genome and annotation from Ensembl, release 115 (GRCh38), saved in `ref/`:
(I copied them from a previous project)
- Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
- Homo_sapiens.GRCh38.116.gtf.gz

Raw reads (SRA), alignments (bams/) and the STAR index (GenomeDir/) are also not on GitHub. They are on the cluster at:
/courses/BIOL2406.202710/students/ding.jo/bioinformatics-portfolio/04_DGE/dexamethasone

## Program Version

GNU bash, version 5.1.8(1)-release (x86_64-redhat-linux-gnu)

Copyright (C) 2020 Free Software Foundation, Inc.

License GPLv3+: GNU GPL version 3 or later <http://gnu.org/licenses/gpl.html>

This is free software; you are free to change and redistribute it.

There is NO WARRANTY, to the extent permitted by law.

## Data

Original and modified data files can be provided upon request.
