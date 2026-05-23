# ==============================================================================
# Pipeline for CNAmet Analysis: Identifying CNA-driven Gene Expression
# This script prepares binarized matrices for amplification and deletion, 
# filters for high-frequency events, and executes the CNAmet algorithm.
# ==============================================================================

library(mice)
library(CNAmet)
library(tictoc)

# --- 1. Data Loading and Binarization ---

# Load pre-processed pan-cancer RNA and CNV data (1,018 samples)[cite: 4]
load(file = "../data/pancancer/BCM/RNA/pan_RNA_all_corrected_iGC.RData") 

# A. Create Binary Amplification Matrix
# Threshold logic: Values > 1 indicate high-level amplification[cite: 4]
pan_CNV.amp <- pan_CNV_dis
pan_CNV.amp[pan_CNV.amp > 1] <- 1
pan_CNV.amp[pan_CNV.amp < 0] <- 0

# B. Create Binary Deletion Matrix
# Threshold logic: Values < 0 indicate any level of deletion[cite: 4]
pan_CNV.del <- pan_CNV_dis
pan_CNV.del[pan_CNV.del > 0] <- 0
pan_CNV.del[pan_CNV.del < 0] <- 1

# --- 2. Frequency Filtering (90% NA / 10% Event Rate Filter) ---

# Filter Amplification Data: Retain genes with >= 10% amplification frequency[cite: 4]
cnv_keep_amp <- c()
for(i in 1:dim(pan_CNV.amp)[2]){
  notna_num <- length(which(pan_CNV.amp[,i] != 0))
  if(notna_num/dim(pan_CNV.amp)[1] >= 0.1) cnv_keep_amp <- c(cnv_keep_amp, i) 
}
pan_CNV.amp <- pan_CNV.amp[, cnv_keep_amp] # Results in ~22,371 genes[cite: 4]
pan_RNA.amp <- pan_RNA[, cnv_keep_amp]

# Filter Deletion Data: Retain genes with >= 10% deletion frequency[cite: 4]
cnv_keep_del <- c()
for(i in 1:dim(pan_CNV.del)[2]){
  notna_num <- length(which(pan_CNV.del[,i] != 0))
  if(notna_num/dim(pan_CNV.del)[1] >= 0.1) cnv_keep_del <- c(cnv_keep_del, i) 
}
pan_CNV.del <- pan_CNV.del[, cnv_keep_del] # Results in ~31,649 genes[cite: 4]
pan_RNA.del <- pan_RNA[, cnv_keep_del]

# --- 3. Matrix Transformation and Alignment ---

# Convert dataframes to matrices and transpose to (Genes x Samples) format as required by CNAmet[cite: 4]
pan_CNV.amp <- t(as.matrix(pan_CNV.amp, rownames.force = TRUE))
pan_CNV.del <- t(as.matrix(pan_CNV.del, rownames.force = TRUE))
pan_RNA.amp <- t(as.matrix(pan_RNA.amp, rownames.force = TRUE))
pan_RNA.del <- t(as.matrix(pan_RNA.del, rownames.force = TRUE))

# Save prepared binarized data for CNAmet execution[cite: 4]
save(pan_CNV.amp, pan_CNV.del, pan_RNA.amp, pan_RNA.del, 
     file = "../data/pancancer/BCM/RNA/pan_RNA_90na_Correct_CNAmet.RData")

# --- 4. Execution of CNAmet ---

# Reload data if starting from this point[cite: 4]
# load(file = "../data/pan_RNA_90na_Correct_CNAmet.RData")

# Run CNAmet for Amplification-driven genes[cite: 4]
# Parameters: 1000 permutations, gainData = TRUE, synergetic favor enabled[cite: 4]
ampResults <- CNAmet(exprMatrix = pan_RNA.amp, 
                     cghMatrix = pan_CNV.amp, 
                     methylMatrix = NULL, 
                     perms = 1000, 
                     na.limit = 0.1, 
                     gainData = TRUE,
                     favorSynergetic = TRUE, 
                     strictChecks = FALSE, 
                     strictLim = 0.05)

# Run CNAmet for Deletion-driven genes[cite: 4]
# Parameters: 1000 permutations, gainData = FALSE[cite: 4]
delResults <- CNAmet(exprMatrix = pan_RNA.del, 
                     cghMatrix = pan_CNV.del, 
                     methylMatrix = NULL, 
                     perms = 1000, 
                     na.limit = 0.1, 
                     gainData = FALSE,
                     favorSynergetic = TRUE, 
                     strictChecks = FALSE, 
                     strictLim = 0.05)

# --- 5. Result Formatting and Export ---

# Convert results to dataframes and include Gene column[cite: 4]
ampResults <- data.frame(ampResults)
delResults <- data.frame(delResults)
ampResults$Gene <- rownames(ampResults)
delResults$Gene <- rownames(delResults)

# Save final benchmark results to CSV[cite: 4]
write.table(ampResults, file = "../res/CNAmet_90na_gaindriven.csv", 
            row.names = FALSE, sep = ",", quote = FALSE)
write.table(delResults, file = "../res/CNAmet_90na_lossdriven.csv", 
            row.names = FALSE, sep = ",", quote = FALSE)
