# Summary

## Approach
I performed a differential gene expression (DGE) analysis of an RNA-seeq dataset from *Drosophila melanogaster*. The dataset contains gene expression counts for 4 untreated and 3 treated samples.
I started off by formatting the data and preparing it for later figure/plot creation. I looked over the provided data files and read in the counts and sample information. I reformatted the sample information to match the counts table. Afterwards, I applied a variance-stabilizing trasnformation and created a DESeq2 object, which I used to create PCA plots to explore the reasons for the variation, examine the results from the analysis, and filter the genes for significance. I then generated a heatmap for the 50 highest-scoring genes, created a plot comparing the library size across samples, and plotted an MA plot to see the relationship between expression and change. 


## Key Findings
Treatment explained most of the variation, though library type was also a source of variation. The heatmap clearly showed differences in expression between the untreated and treated samples, where genes that were expressed more in untreated would be expressed less in treated, and vice versa. There was also some variation in library size (number of total sequencing reads), but it shouldn't have too much of an effect. The MA plot also shows that significant changes occur for both up and down-regulated genes.


## Decisions + Reasoning
I decided to make PCA plots with coloring for condition (untreated vs treated) and type (single-read vs paired-end), since those seemed like the main variables that could influence ther esults. I also tried making PCA plots for the other columns in coldata because I was curious, but they did not appear to explain much variation, so I did not include them. I decided to create the heatmap to get a better sense of the expression across samples for specific genes. I wanted to have the barplot to better understand the library size across samples, and I had the MA plot to visualize the relationship between gene expression and change. I also decided to filter out low-count genes since they do not add much information, and I later restricted the heatmap to just 50 genes to allow for readability and see the strongest effects.
