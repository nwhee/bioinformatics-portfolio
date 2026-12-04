---
title: "DESeq2 Analysis"
dataset: 
author: 
date: "2026-12-04"
output: html_document
params:
  out_dir: "results/treatment"
---



## 0. Load the DESeq2 object

`04_build_dds.R` saved the DESeq2 object, along with its settings (contrast and
cutoffs), to `dds.rds` in the output folder. `readRDS()` loads it back.

``` r
library(DESeq2)

out_dir <- params$out_dir
dds <- readRDS(file.path(out_dir, "dds.rds"))
```

## 1. Transform the counts for PCA

PCA assumes variables are on a comparable scale. Raw counts are not: highly
expressed genes have much larger variance than lightly expressed ones, so a PCA
on raw counts would reflect little more than which genes are abundant.

The variance stabilizing transformation puts counts on a log-like scale and
flattens the relationship between mean and variance.


``` r
vsd <- vst(dds, blind = TRUE)
```

`blind = TRUE` tells the transformation to ignore the experimental design, which
is what you want for an unbiased look at your samples.

---

## 2. Plot the PCA


``` r
pca <- plotPCA(vsd, intgroup = "exp")
```

```
## using ntop=500 top features by variance
```

```
## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
## ℹ Please use tidy evaluation idioms with `aes()`.
## ℹ See also `vignette("ggplot2-in-packages")` for more information.
## ℹ The deprecated feature was likely used in the DESeq2 package.
##   Please report the issue to the authors.
## This warning is displayed once per session.
## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
## generated.
```

``` r
pca
```

![plot of chunk pca](results/alb/figure/pca-1.png)

``` r
# Save PCA plot
ragg::agg_png(file.path(out_dir, "pca.png"), width = 1200, height = 800, res = 150)
print(pca)
dev.off()
```

```
## agg_png 
##       2
```

And colored by cell line instead:


``` r
plotPCA(vsd, intgroup = "cell")
```

```
## using ntop=500 top features by variance
```

![plot of chunk pca-cell](results/alb/figure/pca-cell-1.png)


``` r
dds <- DESeq(dds)
```

```
## estimating size factors
```

```
## estimating dispersions
```

```
## gene-wise dispersion estimates
```

```
## mean-dispersion relationship
```

```
## final dispersion estimates
```

```
## fitting model and testing
```

``` r
res <- results(dds)
res
```

```
## log2 fold change (MLE): exp alb vs untrt 
## Wald test p-value: exp alb vs untrt 
## DataFrame with 24279 rows and 6 columns
##                   baseMean log2FoldChange     lfcSE       stat    pvalue
##                  <numeric>      <numeric> <numeric>  <numeric> <numeric>
## ENSG00000142611   63.51285     -0.0792505  0.245248 -0.3231448 0.7465856
## ENSG00000149527    3.33928      0.0257201  0.969542  0.0265281 0.9788361
## ENSG00000272235    1.41621     -0.7907054  1.674395 -0.4722334 0.6367602
## ENSG00000287727    3.90635     -0.1458887  1.013573 -0.1439351 0.8855517
## ENSG00000048707 3249.36577      0.3033934  0.175199  1.7317069 0.0833258
## ...                    ...            ...       ...        ...       ...
## ENSG00000301573    1.64932     -0.0984779   2.76915 -0.0355625  0.971631
## ENSG00000300815    2.00108     -0.4179446   1.83826 -0.2273589  0.820145
## ENSG00000298139    2.04039     -0.4274485   1.30767 -0.3268778  0.743760
## ENSG00000298169    4.33320     -0.9469403   0.84650 -1.1186530  0.263288
## ENSG00000302039    1.70846     -0.0598648   1.40628 -0.0425697  0.966045
##                      padj
##                 <numeric>
## ENSG00000142611  0.998462
## ENSG00000149527        NA
## ENSG00000272235        NA
## ENSG00000287727        NA
## ENSG00000048707  0.858570
## ...                   ...
## ENSG00000301573        NA
## ENSG00000300815        NA
## ENSG00000298139        NA
## ENSG00000298169        NA
## ENSG00000302039        NA
```

``` r
sigs <- na.omit(res)
sigs <- sigs[sigs$padj < 0.05,]
sigs
```

```
## log2 fold change (MLE): exp alb vs untrt 
## Wald test p-value: exp alb vs untrt 
## DataFrame with 16 rows and 6 columns
##                  baseMean log2FoldChange     lfcSE      stat      pvalue
##                 <numeric>      <numeric> <numeric> <numeric>   <numeric>
## ENSG00000135744  822.0151      -0.776972  0.141795  -5.47956 4.26386e-08
## ENSG00000116690   39.5418       2.385459  0.523667   4.55530 5.23118e-06
## ENSG00000130766 1039.2294      -0.704143  0.172811  -4.07465 4.60846e-05
## ENSG00000054356   56.8512       1.862027  0.343946   5.41372 6.17289e-08
## ENSG00000128510  191.6619      -1.758294  0.297331  -5.91359 3.34725e-09
## ...                   ...            ...       ...       ...         ...
## ENSG00000158104   73.0519       1.238412  0.267845   4.62362 3.77108e-06
## ENSG00000100626  684.8757      -0.684517  0.168261  -4.06819 4.73795e-05
## ENSG00000125851 1760.0276       0.620975  0.118529   5.23900 1.61448e-07
## ENSG00000231924  131.6089      -1.188027  0.275628  -4.31025 1.63070e-05
## ENSG00000204941 1530.5575      -0.774852  0.136585  -5.67302 1.40303e-08
##                        padj
##                   <numeric>
## ENSG00000135744 1.17924e-04
## ENSG00000116690 6.89033e-03
## ENSG00000130766 4.68050e-02
## ENSG00000054356 1.39384e-04
## ENSG00000128510 5.29067e-05
## ...                     ...
## ENSG00000158104 5.41870e-03
## ENSG00000100626 4.68050e-02
## ENSG00000125851 3.18981e-04
## ENSG00000231924 1.98268e-02
## ENSG00000204941 6.21987e-05
```

``` r
sigs.s <- sigs[order(sigs$padj), ]
sigs.s
```

```
## log2 fold change (MLE): exp alb vs untrt 
## Wald test p-value: exp alb vs untrt 
## DataFrame with 16 rows and 6 columns
##                  baseMean log2FoldChange     lfcSE      stat      pvalue
##                 <numeric>      <numeric> <numeric> <numeric>   <numeric>
## ENSG00000128510   191.662      -1.758294  0.297331  -5.91359 3.34725e-09
## ENSG00000168079   687.061       1.747014  0.307895   5.67407 1.39448e-08
## ENSG00000182010   158.105      -1.215495  0.215007  -5.65329 1.57405e-08
## ENSG00000204941  1530.558      -0.774852  0.136585  -5.67302 1.40303e-08
## ENSG00000135744   822.015      -0.776972  0.141795  -5.47956 4.26386e-08
## ...                   ...            ...       ...       ...         ...
## ENSG00000116690   39.5418       2.385459  0.523667   4.55530 5.23118e-06
## ENSG00000231924  131.6089      -1.188027  0.275628  -4.31025 1.63070e-05
## ENSG00000041982 4322.4932      -0.632465  0.148527  -4.25826 2.06028e-05
## ENSG00000130766 1039.2294      -0.704143  0.172811  -4.07465 4.60846e-05
## ENSG00000100626  684.8757      -0.684517  0.168261  -4.06819 4.73795e-05
##                        padj
##                   <numeric>
## ENSG00000128510 5.29067e-05
## ENSG00000168079 6.21987e-05
## ENSG00000182010 6.21987e-05
## ENSG00000204941 6.21987e-05
## ENSG00000135744 1.17924e-04
## ...                     ...
## ENSG00000116690  0.00689033
## ENSG00000231924  0.01982682
## ENSG00000041982  0.02326053
## ENSG00000130766  0.04680504
## ENSG00000100626  0.04680504
```

``` r
sigs.df <- as.data.frame(sigs.s)
sigs.df
```

```
##                   baseMean log2FoldChange     lfcSE      stat       pvalue
## ENSG00000128510  191.66186     -1.7582938 0.2973309 -5.913593 3.347251e-09
## ENSG00000168079  687.06138      1.7470137 0.3078945  5.674066 1.394475e-08
## ENSG00000182010  158.10478     -1.2154954 0.2150067 -5.653290 1.574053e-08
## ENSG00000204941 1530.55751     -0.7748515 0.1365854 -5.673018 1.403032e-08
## ENSG00000135744  822.01510     -0.7769722 0.1417946 -5.479560 4.263856e-08
## ENSG00000149380  370.33255      0.7908666 0.1445576  5.470945 4.476410e-08
## ENSG00000054356   56.85116      1.8620272 0.3439460  5.413719 6.172890e-08
## ENSG00000125851 1760.02759      0.6209753 0.1185293  5.239001 1.614478e-07
## ENSG00000136244  170.84001     -1.0007167 0.2104257 -4.755678 1.977818e-06
## ENSG00000127083  367.60828      1.1823465 0.2551291  4.634307 3.581349e-06
## ENSG00000158104   73.05186      1.2384118 0.2678449  4.623616 3.771082e-06
## ENSG00000116690   39.54180      2.3854586 0.5236670  4.555296 5.231177e-06
## ENSG00000231924  131.60895     -1.1880267 0.2756283 -4.310250 1.630701e-05
## ENSG00000041982 4322.49319     -0.6324653 0.1485268 -4.258256 2.060277e-05
## ENSG00000130766 1039.22938     -0.7041433 0.1728109 -4.074645 4.608458e-05
## ENSG00000100626  684.87568     -0.6845171 0.1682608 -4.068191 4.737952e-05
##                         padj
## ENSG00000128510 5.290665e-05
## ENSG00000168079 6.219871e-05
## ENSG00000182010 6.219871e-05
## ENSG00000204941 6.219871e-05
## ENSG00000135744 1.179235e-04
## ENSG00000149380 1.179235e-04
## ENSG00000054356 1.393839e-04
## ENSG00000125851 3.189806e-04
## ENSG00000136244 3.473487e-03
## ENSG00000127083 5.418703e-03
## ENSG00000158104 5.418703e-03
## ENSG00000116690 6.890332e-03
## ENSG00000231924 1.982682e-02
## ENSG00000041982 2.326053e-02
## ENSG00000130766 4.680504e-02
## ENSG00000100626 4.680504e-02
```

``` r
top50 <- head(rownames(sigs.df), 50)
top50
```

```
##  [1] "ENSG00000128510" "ENSG00000168079" "ENSG00000182010" "ENSG00000204941"
##  [5] "ENSG00000135744" "ENSG00000149380" "ENSG00000054356" "ENSG00000125851"
##  [9] "ENSG00000136244" "ENSG00000127083" "ENSG00000158104" "ENSG00000116690"
## [13] "ENSG00000231924" "ENSG00000041982" "ENSG00000130766" "ENSG00000100626"
```

``` r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")

# Install the annotation interface package
pkgs <- c("AnnotationDbi", "org.Hs.eg.db", "ComplexHeatmap")

for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    # update = FALSE and ask = FALSE stop it from pausing to ask about
    # updating other packages, which would hang a batch job
    BiocManager::install(p, update = FALSE, ask = FALSE)
  }
}

# Load it into your active workspace
library(AnnotationDbi)
library(org.Hs.eg.db)

# Match the gene symbols to the FB#
sigs.df$symbol <- mapIds(org.Hs.eg.db, keys = rownames(sigs.df), keytype = "ENSEMBL", column = "SYMBOL")
```

```
## 'select()' returned 1:many mapping between keys and columns
```

``` r
# Use the Ensembl ID for any gene without a symbol
sigs.df$symbol <- ifelse(is.na(sigs.df$symbol), rownames(sigs.df), sigs.df$symbol)
sigs.df
```

```
##                   baseMean log2FoldChange     lfcSE      stat       pvalue
## ENSG00000128510  191.66186     -1.7582938 0.2973309 -5.913593 3.347251e-09
## ENSG00000168079  687.06138      1.7470137 0.3078945  5.674066 1.394475e-08
## ENSG00000182010  158.10478     -1.2154954 0.2150067 -5.653290 1.574053e-08
## ENSG00000204941 1530.55751     -0.7748515 0.1365854 -5.673018 1.403032e-08
## ENSG00000135744  822.01510     -0.7769722 0.1417946 -5.479560 4.263856e-08
## ENSG00000149380  370.33255      0.7908666 0.1445576  5.470945 4.476410e-08
## ENSG00000054356   56.85116      1.8620272 0.3439460  5.413719 6.172890e-08
## ENSG00000125851 1760.02759      0.6209753 0.1185293  5.239001 1.614478e-07
## ENSG00000136244  170.84001     -1.0007167 0.2104257 -4.755678 1.977818e-06
## ENSG00000127083  367.60828      1.1823465 0.2551291  4.634307 3.581349e-06
## ENSG00000158104   73.05186      1.2384118 0.2678449  4.623616 3.771082e-06
## ENSG00000116690   39.54180      2.3854586 0.5236670  4.555296 5.231177e-06
## ENSG00000231924  131.60895     -1.1880267 0.2756283 -4.310250 1.630701e-05
## ENSG00000041982 4322.49319     -0.6324653 0.1485268 -4.258256 2.060277e-05
## ENSG00000130766 1039.22938     -0.7041433 0.1728109 -4.074645 4.608458e-05
## ENSG00000100626  684.87568     -0.6845171 0.1682608 -4.068191 4.737952e-05
##                         padj  symbol
## ENSG00000128510 5.290665e-05    CPA4
## ENSG00000168079 6.219871e-05  SCARA5
## ENSG00000182010 6.219871e-05   RTKN2
## ENSG00000204941 6.219871e-05    PSG5
## ENSG00000135744 1.179235e-04     AGT
## ENSG00000149380 1.179235e-04   P4HA3
## ENSG00000054356 1.393839e-04   PTPRN
## ENSG00000125851 3.189806e-04   PCSK2
## ENSG00000136244 3.473487e-03     IL6
## ENSG00000127083 5.418703e-03     OMD
## ENSG00000158104 5.418703e-03     HPD
## ENSG00000116690 6.890332e-03    PRG4
## ENSG00000231924 1.982682e-02    PSG1
## ENSG00000041982 2.326053e-02     TNC
## ENSG00000130766 4.680504e-02   SESN2
## ENSG00000100626 4.680504e-02 GALNT16
```

``` r
# adjusted p-value
adj_p_value <- 0.05 / length(vsd)

# Convert to z-scores for the heatmap
mat <- counts(dds, normalized = TRUE)[top50, ]
mat.z <- t(apply(mat, 1, scale))

# # apply() drops the sample names, so put them back
colnames(mat.z) <- colnames(mat)
mat.z
```

```
##                 N61311_untrt N052611_untrt N080611_untrt N061011_untrt
## ENSG00000128510   -0.5278228    1.98810898     1.0819683   -0.06609956
## ENSG00000168079   -0.5550621   -0.24021881    -0.5677180   -0.28830531
## ENSG00000182010    0.2939525    0.69877289     0.2232865    1.74950151
## ENSG00000204941   -0.5582057    2.15617212    -0.1901303   -0.61545687
## ENSG00000135744   -0.8698799    1.37373966     1.4799656   -0.46212893
## ENSG00000149380   -0.8234896   -0.93030474     0.3470405   -0.57431709
## ENSG00000054356   -0.3845439   -0.73661531    -0.7701103   -0.47684271
## ENSG00000125851    0.5710476   -0.16698648    -0.4577041   -1.48451851
## ENSG00000136244    1.2216208    0.51852681     1.2785895   -0.03581650
## ENSG00000127083   -0.8132169   -0.48739085    -0.9843671    0.25154334
## ENSG00000158104   -1.0390070   -0.64324800    -0.5339347   -0.57718356
## ENSG00000116690   -0.7607400   -0.49390232    -0.4750455   -0.50977097
## ENSG00000231924   -0.4452208   -0.08935848    -0.5275138    2.17439546
## ENSG00000041982   -0.2795427    1.14251652    -0.8571091    1.58587544
## ENSG00000130766    1.3298541    0.51612465     0.2668821    0.71620334
## ENSG00000100626    1.1012934    0.97571956     0.8589942    0.38900925
##                  N61311_alb N052611_alb N080611_alb N061011_alb
## ENSG00000128510 -0.80529317 -0.46449497  -0.6339090  -0.5724578
## ENSG00000168079 -0.49460543  2.38133754  -0.4956433   0.2602154
## ENSG00000182010 -0.94189693 -1.11658148  -1.0737657   0.1667307
## ENSG00000204941 -0.62402510  0.83073405  -0.3482554  -0.6508327
## ENSG00000135744 -1.07504548 -0.07612589   0.4156221  -0.7861472
## ENSG00000149380 -0.37504101 -0.21548311   2.1554185   0.4161765
## ENSG00000054356  1.76141477 -0.23049606  -0.5771236   1.4143171
## ENSG00000125851  1.50334092  0.80043942   0.3379224  -1.1035412
## ENSG00000136244 -0.76875996 -1.17035591   0.2187763  -1.2625810
## ENSG00000127083 -0.49808048  1.86488971  -0.4152827   1.0819050
## ENSG00000158104 -0.61043232  1.12950400   1.7089194   0.5653821
## ENSG00000116690 -0.60459683  1.90826723   1.2574920  -0.3217035
## ENSG00000231924 -0.60743207 -0.62531285  -0.6540210   0.7744635
## ENSG00000041982 -0.55704664 -0.26654763  -1.3034484   0.5353024
## ENSG00000130766  0.40766413 -1.46421180  -1.3862165  -0.3863000
## ENSG00000100626 -0.03723775 -1.37511043  -1.2913414  -0.6213268
```

``` r
# BiocManager::install("ComplexHeatmap")
library(ComplexHeatmap)
```

```
## Loading required package: grid
```

```
## ========================================
## ComplexHeatmap version 2.22.0
## Bioconductor page: http://bioconductor.org/packages/ComplexHeatmap/
## Github page: https://github.com/jokergoo/ComplexHeatmap
## Documentation: http://jokergoo.github.io/ComplexHeatmap-reference
## 
## If you use it in published research, please cite either one:
## - Gu, Z. Complex Heatmap Visualization. iMeta 2022.
## - Gu, Z. Complex heatmaps reveal patterns and correlations in multidimensional 
##     genomic data. Bioinformatics 2016.
## 
## 
## The new InteractiveComplexHeatmap package can directly export static 
## complex heatmaps into an interactive Shiny app with zero effort. Have a try!
## 
## This message can be suppressed by:
##   suppressPackageStartupMessages(library(ComplexHeatmap))
## ========================================
```

``` r
# Generate heatmap for top 50 hits
h <- Heatmap(mat.z, cluster_rows = T, cluster_columns = T, column_labels = colnames(mat.z), name = "Z-score", row_labels = sigs.df[rownames(mat.z),]$symbol)
h
```

![plot of chunk unnamed-chunk-2](results/alb/figure/unnamed-chunk-2-1.png)

``` r
# Save heatmap
ragg::agg_png(file.path(out_dir, "my_heatmap.png"), width = 800, height = 1400, res = 150)
draw(h)
dev.off()
```

```
## agg_png 
##       2
```

``` r
# Save dataframe of significant results
write.csv(sigs.df, file = file.path(out_dir, "sigs_df.csv"))
```
