# generic

## How to run

Edit the parts of files listed in "Places to edit"



# Run the following command before you run 04_build_dds.R
# Make sure it matches samples.csv
Rscript 04_build_dds.R samples.csv <treatment_name> <control_name>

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
