
# ==============================================================================
# Pipeline for Data Preparation: Oncodrive-CIS Analysis
# This script prepares RNA-seq and CNV data for identifying genes where 
# expression is significantly impacted by copy number alterations.
# ==============================================================================

library(reshape2)
library(ggplot2)
library(dplyr)
library(VennDiagram)
library(ggVennDiagram)

# --- 1. Load Pre-processed Pan-Cancer Data ---
# Loading corrected pan-cancer RNA and CNV data (90% NA filter applied)
load(file = "../data/pancancer/BCM/RNA/pan_RNA_90na_corrected_iGC.RData")

# Adjust discrete CNV values to meet Oncodrive-CIS requirements
# Transforming binarized (1, -1) values back to (2, -2) format
pan_CNV_dis[pan_CNV_dis == 1] <- 2
pan_CNV_dis[pan_CNV_dis == -1] <- -2

# --- 2. Data Cleaning: Filter Genes with Constant Zero CNV ---
# Identify and remove genes that show no copy number variation across all samples
all0CNV <- c()
for(i in 1:ncol(pan_CNV_dis)) {
  if(sum(pan_CNV_dis[, i] == 0) == nrow(pan_CNV_dis)) {
    all0CNV <- c(all0CNV, i)
  }
}
# Note: Results show all0CNV is likely NULL if pre-filtered correctly.

# --- 3. RNA Data Pre-processing & IQR Filtering ---
# Transpose RNA matrix to (Genes x Samples)
pan_RNA <- t(pan_RNA)

# To prevent ZeroDivisionError in the Oncodrive-CIS algorithm:
# Error context: eis = (exp_v - ref_median) / (abs(ref_IQ) + abs(tumor_alt_IQ))
# We must filter genes with extremely low variation.
# Select genes with Interquartile Range (IQR) > 2
topIQR <- sort(apply(pan_RNA, 1, IQR), decreasing = TRUE)
topIQR2 <- topIQR[topIQR > 2] 

# Filter the matrix to keep only genes passing the IQR > 2 threshold
# Attributes of topIQR (names) correspond to the gene symbols
pan_RNA <- pan_RNA[attr(topIQR2, "names"), ] # Resulting dimensions: e.g., 30675 genes x 1018 samples

# Add a column for Ensembl IDs for the output file
pan_RNA <- cbind(rownames(pan_RNA), pan_RNA)
colnames(pan_RNA)[1] <- "Ensembl"

# --- 4. CNV Data Alignment and Reshaping ---
# Transpose and align CNV data with the filtered RNA gene set
pan_CNV_dis <- t(pan_CNV_dis)
pan_CNV_dis <- pan_CNV_dis[attr(topIQR2, "names"), ] 

# Transform CNV matrix into a long format as required by Oncodrive-CIS
pan_CNV_long <- reshape2::melt(pan_CNV_dis) 

# --- 5. Generate Sample Metadata ---
# Create a sample table containing sample IDs and status codes.
# Code '1' indicates Tumor samples; '0' indicates Normal samples.
# This specific dataset contains only Tumor samples (Code = 1).
sample.table <- data.frame(colnames(pan_CNV_dis))
sample.table$Code <- 1

# --- 6. Save Prepared Objects and Export TSV Files ---
# Save the final R objects for backup
save(pan_CNV_dis, pan_CNV_long, pan_RNA, sample.table, 
     file = "../data/pancancer/BCM/RNA/pan_RNA_90na_IQR2_correct_OncodriveCIS.RData")

# Export TSV files for the Python Oncodrive-CIS tool.
# NOTE: Column headers must be removed from the CNV and sample files per tool documentation.
write.table(pan_RNA, file = "../res/pancancer/benchmark/OncodriveCIS/pan_90na_IQR2_correct_RNA.tsv", 
            sep = "\t", row.names = FALSE, quote = FALSE)

write.table(pan_CNV_long, file = "../res/pancancer/benchmark/OncodriveCIS/pan_90na_IQR2_correct_CNV_long.tsv", 
            sep = "\t", row.names = FALSE, quote = FALSE, col.names = FALSE)

write.table(sample.table, file = "../res/pancancer/benchmark/OncodriveCIS/sample_90na_IQR2_correct.tsv", 
            sep = "\t", row.names = FALSE, quote = FALSE, col.names = FALSE)

# ==============================================================================
# Execution Command for Oncodrive-CIS (Python Command Line)
# ==============================================================================
# Use the following command in your terminal to run the analysis:
# python oncodrivecis-1.1.0/src/oncodrivecis.py \
#   -e data/pan_90na_IQR2_correct_RNA.tsv \
#   -c data/pan_90na_IQR2_correct_CNV_long.tsv \
#   -s data/sample_90na_IQR2_correct.tsv \
#   -o ./ -p pan_onco
# ==============================================================================
