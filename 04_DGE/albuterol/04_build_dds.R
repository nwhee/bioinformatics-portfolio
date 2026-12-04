# *Generating a metadata table and DESeq2 object*

# Usage: Rscript 04_build_dds.R <sample_sheet> <treatment> <control>
# Example: Rscript 04_build_dds.R samples.csv dex untrt
# The sample sheet is a CSV with the columns sample, cell, condition.
# Output is saved to results/<treatment>/

## 0. Read the command-line arguments
args <- commandArgs(trailingOnly = TRUE)
stopifnot("Usage: Rscript 04_build_dds.R <sample_sheet> <treatment> <control>" =
            length(args) == 3)

sample_sheet <- args[1]
trt_level    <- args[2]
ctrl_level   <- args[3]
out_dir      <- file.path("results", trt_level)

## 1. Load the package
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")

pkgs <- c("DESeq2", "org.Hs.eg.db", "rmarkdown")

for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    # update = FALSE and ask = FALSE stop it from pausing to ask about
    # updating other packages, which would hang a batch job
    BiocManager::install(p, update = FALSE, ask = FALSE)
  }
}

library(DESeq2)

## 2. Read in the counts table
# If the file is tab-separated rather than comma-separated, use `read.delim()` instead of`read.csv()`.
counts_raw <- read.delim("counts.txt", row.names = 1,
                         comment.char = "#", check.names = FALSE)
# counts_raw <- read.csv("counts_data.csv", row.names = 1)

counts_raw <- counts_raw[, -(1:5)]

# Clean up sample names
# Strip the folder and STAR's file ending so each column is just the sample ID
# If your BAMs have a different ending, change bam_suffix to match.
bam_suffix <- "_Aligned.sortedByCoord.out.bam"

colnames(counts_raw) <- sub(bam_suffix, "", basename(colnames(counts_raw)), fixed = TRUE)

## 3. Keep only the samples we need
# Read the sample sheet and confirm both conditions are in it
samples <- read.csv(sample_sheet, stringsAsFactors = FALSE)
stopifnot(c(ctrl_level, trt_level) %in% samples$condition)

# Keep the control and treated samples, controls first
samples <- samples[samples$condition %in% c(ctrl_level, trt_level), ]
samples <- samples[order(samples$condition != ctrl_level), ]

keep_ids <- samples$sample
keep_ids

# Before subsetting, confirm that every one of these is actually present in the file. This is a habit worth building: check first, subset second.
stopifnot(keep_ids %in% colnames(counts_raw))

# Now subset. We select columns **by name**, not by position, so the code works no matter what order the file happens to be in.
counts <- counts_raw[, keep_ids]

## 4. Rename the columns
# Use names that encode the cell line and the treatment.
# Make sure that new_names is in the same order as keep_ids
new_names <- paste(samples$cell, samples$condition, sep = "_")
colnames(counts) <- new_names

## 5. Convert to a matrix of integers
counts <- as.matrix(counts)
stopifnot(all(counts == round(counts)))

## 6. Build the sample information table
# DESeq2 needs a second table describing the samples. One row per sample, one
# column per variable. We have two variables: which cell line, and whether the
# sample was treated.
coldata <- data.frame(
  # the list of samples
  cell = samples$cell,
  # the corresponding condition of each sample
  exp  = samples$condition,
  row.names = colnames(counts)
)

# DESeq2 assumes column *i* of the counts matrix corresponds to row *i* of
# `coldata`. It does not verify this for you. If they are misaligned, the analysis
# runs and produces confident, wrong results.
stopifnot(all(colnames(counts) == rownames(coldata)))

## 7. Set the reference level
# R orders factor levels alphabetically, which could make `trt` the reference and
# report fold changes as "untreated relative to treated." To ensure the opposite:
coldata$exp  <- factor(coldata$exp)
coldata$cell <- factor(coldata$cell)

coldata$exp <- relevel(coldata$exp, ref = ctrl_level)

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
  contrast = c("exp", trt_level, ctrl_level),   # variable, treatment level, reference level
  padj_cutoff = 0.05,
  lfc_cutoff  = 1,
  orgdb       = "org.Hs.eg.db"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(coldata, file.path(out_dir, "metadata.csv"))
saveRDS(dds, file.path(out_dir,"dds.rds"))

# Run the analysis on this dds object; results go to the same folder
if (rmarkdown::pandoc_available()) {
  # Builds the HTML report (needs pandoc)
  rmarkdown::render("05_analysis.Rmd",
                    params = list(out_dir = out_dir),
                    output_dir = out_dir)
} else {
  # No pandoc: run the same code with knitr and save a Markdown report instead
  params <- list(out_dir = out_dir)
  knitr::opts_chunk$set(fig.path = file.path(out_dir, "figure", ""))
  knitr::knit("05_analysis.Rmd", output = file.path(out_dir, "05_analysis.md"))
}


## *Add gene symbols*

# Load libraries
library(org.Hs.eg.db)

# Copy of the counts table to add gene symbols to (leaves counts_raw unchanged for DESeq2)
counts_symb <- counts_raw

# Extract ENSG IDs from row names
ensg_ids <- rownames(counts_symb)

# Convert ENSG to gene symbols using org.Hs.eg.db
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = ensg_ids,
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")

# Add gene symbols as a new column in counts_symb
counts_symb$Gene_Symbol <- gene_symbols

# Reorder columns to put Gene_Symbol first
counts_symb <- counts_symb[, c("Gene_Symbol", setdiff(names(counts_symb), "Gene_Symbol"))]

# Optional: Remove rows where gene symbol is NA
counts_symb <- counts_symb[!is.na(counts_symb$Gene_Symbol), ]

# Save the updated table
write.csv(counts_symb, "counts_gene_symb.csv", row.names = TRUE)
