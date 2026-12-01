# *Generating a metadata table and DESeq2 object*

## 1. Load the package
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("DESeq2")

library(DESeq2)

## 2. Read in the counts table
# If the file is tab-separated rather than comma-separated, use `read.delim()` instead of`read.csv()`.
counts_raw <- read.delim("counts.txt", row.names = 1,
                         comment.char = "#", check.names = FALSE)
# counts_raw <- read.csv("counts_data.csv", row.names = 1)

counts_raw <- counts_raw[, -(1:5)]

## 3. Keep only the samples we need
# Four untreated (control) samples
control_ids <- c()

# Four experimental samples
exp_ids <- c()

# Combine, controls first
keep_ids <- c(control_ids, exp_ids)
keep_ids

# Before subsetting, confirm that every one of these is actually present in the file. This is a habit worth building: check first, subset second.
keep_ids %in% colnames(counts_raw)

# Now subset. We select columns **by name**, not by position, so the code works no matter what order the file happens to be in.
counts <- counts_raw[, keep_ids]

## 4. Rename the columns
# Use names that encode the cell line and the treatment.
# Make sure that new_names is in the same order as keep_ids
new_names <- c()
colnames(counts) <- new_names

## 5. Convert to a matrix of integers
counts <- as.matrix(counts)
all(counts == round(counts))

## 6. Build the sample information table
# DESeq2 needs a second table describing the samples. One row per sample, one
# column per variable. We have two variables: which cell line, and whether the
# sample was treated.
coldata <- data.frame(
  # the list of samples
  cell = c(),
  # the corresponding condition of each sample
  exp  = c(),
  row.names = colnames(counts)
)

# DESeq2 assumes column *i* of the counts matrix corresponds to row *i* of
# `coldata`. It does not verify this for you. If they are misaligned, the analysis
# runs and produces confident, wrong results.
all(colnames(counts) == rownames(coldata))

## 7. Set the reference level
# R orders factor levels alphabetically, which would make `trt` the reference and
# report fold changes as "untreated relative to treated." If you want the opposite:
coldata$exp  <- factor(coldata$exp)
coldata$cell <- factor(coldata$cell)

coldata$exp <- relevel(coldata$exp, ref = "untrt")

## 8. Assemble the DESeqDataSet
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = coldata,
  design    = ~ cell + exp
)

## 9. Remove genes with almost no data
keep_genes <- rowSums(counts(dds)) >= 10
dds <- dds[keep_genes, ]


# Save dds object for use in next file
metadata(dds)$settings <- list(
  contrast    = c("condition", "treated", "control"),
  padj_cutoff = 0.05,
  lfc_cutoff  = 1,
  orgdb       = "org.Hs.eg.db"
)

saveRDS(dds, "results/dds.rds")
