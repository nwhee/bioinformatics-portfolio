# generic

## How to run

Edit the parts of files listed in "Places to edit"

In the command line, run $ bash run_pipeline.sh 

If you wish to run each part of the pipeline manually, or the pipeline failed partway through so you don't need to run the earlier parts, you can copy the relevant lines in run_pipeline.sh and paste them in the command line.

## Places to edit

accession.txt: 
- SRR IDs

00_index.sh
- <INPUT_FILE> and <ANNOTATION_FILE>

03_counts.sh
- <ANNOTATION_FILE>

samples.csv
- List of samples, cells, and conditions
- Example list provided

04_build_dds.sh
- TREATMENT and CONTROL

**Ensure that the TREATMENT and CONTROL match what is listed in conditions in samples.csv**
