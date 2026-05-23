
# ==============================================================================
# Pipeline for Pan-Cancer RNA-seq Data Merging, Batch Correction, and iGC Analysis
# ==============================================================================

library(iGC)
library(tictoc)
library(data.table)
library(reshape2)
library(ggplot2)
library(dplyr)

# ==============================================================================
# Step 1: Load and Merge Cohort-Specific RNA Gene Expression Data
# ==============================================================================

# Read RNA-seq data for individual cancer cohorts
BRCA_RNA  <- read.table("../data/pancancer/BCM/RNA_BCM_v1/BRCA_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", header = TRUE, sep = "\t", check.names = FALSE)
ccRCC_RNA <- read.table("../data/pancancer/BCM/RNA_BCM_v1/ccRCC_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", header = TRUE, sep = "\t", check.names = FALSE)
COAD_RNA  <- read.table("../data/pancancer/BCM/RNA_BCM_v1/COAD_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", header = TRUE, sep = "\t", check.names = FALSE)
GBM_RNA   <- read.table("../data/pancancer/BCM/RNA_BCM_v1/GBM_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", header = TRUE, sep = "\t", check.names = FALSE)
HGSC_RNA  <- read.table("../data/pancancer/BCM/RNA_BCM_v1/HGSC_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", header = TRUE, sep = "\t", check.names = FALSE)
HNSCC_RNA <- read.table("../data/pancancer/BCM/RNA_BCM_v1/HNSCC_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", header = TRUE, sep = "\t", check.names = FALSE)
LSCC_RNA  <- read.table("../data/pancancer/BCM/RNA_BCM_v1/LSCC_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", header = TRUE, sep = "\t", check.names = FALSE)
LUAD_RNA  <- read.table("../data/pancancer/BCM/RNA_BCM_v1/LUAD_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", header = TRUE, sep = "\t", check.names = FALSE)
PDAC_RNA  <- read.table("../data/pancancer/BCM/RNA_BCM_v1/PDAC_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", header = TRUE, sep = "\t", check.names = FALSE)
UCEC_RNA  <- read.table("../data/pancancer/BCM/RNA_BCM_v1/UCEC_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt", header = TRUE, sep = "\t", check.names = FALSE)

# Verify if gene indices align across cohorts
identical(BRCA_RNA$idx, PDAC_RNA$idx) # Expected: TRUE (60,669 rows)

# Format row names and remove the index column for each dataset
rownames(BRCA_RNA) <- BRCA_RNA$idx; BRCA_RNA <- BRCA_RNA[,-1]
rownames(ccRCC_RNA) <- ccRCC_RNA$idx; ccRCC_RNA <- ccRCC_RNA[,-1]
rownames(COAD_RNA) <- COAD_RNA$idx; COAD_RNA <- COAD_RNA[,-1]
rownames(GBM_RNA) <- GBM_RNA$idx; GBM_RNA <- GBM_RNA[,-1]
rownames(HGSC_RNA) <- HGSC_RNA$idx; HGSC_RNA <- HGSC_RNA[,-1]
rownames(HNSCC_RNA) <- HNSCC_RNA$idx; HNSCC_RNA <- HNSCC_RNA[,-1]
rownames(LSCC_RNA) <- LSCC_RNA$idx; LSCC_RNA <- LSCC_RNA[,-1]
rownames(LUAD_RNA) <- LUAD_RNA$idx; LUAD_RNA <- LUAD_RNA[,-1]
rownames(PDAC_RNA) <- PDAC_RNA$idx; PDAC_RNA <- PDAC_RNA[,-1]
rownames(UCEC_RNA) <- UCEC_RNA$idx; UCEC_RNA <- UCEC_RNA[,-1]

# Save raw matrices for individual cohorts
save(BRCA_RNA, file = '../data/pancancer/BCM/RNA/BRCA_RNA_raw.RData')
save(ccRCC_RNA, file = '../data/pancancer/BCM/RNA/ccRCC_RNA_raw.RData')
save(COAD_RNA, file = '../data/pancancer/BCM/RNA/COAD_RNA_raw.RData')
save(GBM_RNA, file = '../data/pancancer/BCM/RNA/GBM_RNA_raw.RData')
save(HGSC_RNA, file = '../data/pancancer/BCM/RNA/HGSC_RNA_raw.RData')
save(HNSCC_RNA, file = '../data/pancancer/BCM/RNA/HNSCC_RNA_raw.RData')
save(LSCC_RNA, file = '../data/pancancer/BCM/RNA/LSCC_RNA_raw.RData')
save(LUAD_RNA, file = '../data/pancancer/BCM/RNA/LUAD_RNA_raw.RData')
save(PDAC_RNA, file = '../data/pancancer/BCM/RNA/PDAC_RNA_raw.RData')
save(UCEC_RNA, file = '../data/pancancer/BCM/RNA/UCEC_RNA_raw.RData')

# Combine all cohorts into a pan-cancer matrix
pan_RNA <- cbind(BRCA_RNA, ccRCC_RNA, COAD_RNA, GBM_RNA, HGSC_RNA, HNSCC_RNA, LSCC_RNA, LUAD_RNA, PDAC_RNA, UCEC_RNA)
pan_RNA <- as.data.frame(t(pan_RNA)) # Dimensions: 1033 samples x 60669 genes
save(pan_RNA, file = "../data/pancancer/BCM/RNA/pan_RNA_raw.RData")


# ==============================================================================
# Step 2: Pan-Cancer RNA Cohort Batch Correction
# ==============================================================================
load(file = "../data/pancancer/BCM/RNA/pan_RNA_raw.RData")
load(file = "../data/pancancer/BCM/Clinical_meta/pan_meta_raw.RData") # 1071 total samples in meta

rownames(pan_meta) <- pan_meta$idx
pan_meta <- pan_meta[,-1]

# Extract overlapping samples between RNA and metadata
shared_sam <- intersect(rownames(pan_RNA), rownames(pan_meta)) # 1033 overlapping samples
pan_meta <- pan_meta[shared_sam,]
pan_RNA <- pan_RNA[shared_sam,]

pan_RNA_matrix <- as.matrix(pan_RNA)
identical(rownames(pan_RNA), rownames(pan_meta)) # Validate sample alignment
cohort <- pan_meta$cohorts

# --- t-SNE Visualization: Pre-Correction ---
library(Rtsne)
set.seed(888)
tsne_before <- Rtsne(pan_RNA_matrix, 
                     perplexity = 30, 
                     max_iter = 1000, 
                     check_duplicates = TRUE)

tsne_before_df <- data.frame(
  TSNE1 = tsne_before$Y[, 1],
  TSNE2 = tsne_before$Y[, 2],
  cohort = cohort
)

# Plot pre-correction t-SNE
rna_before <- ggplot(tsne_before_df, aes(x = TSNE1, y = TSNE2, color = cohort)) +
  geom_point(size = 2, alpha = 0.7) +  # Set point size and transparency
  theme_minimal() +                    # Apply minimalist theme
  labs(x = "Before Correction") +
  scale_color_manual(values = c("BRCA" = "#BF6130", "ccRCC" = "#2F5446",
                                "COAD" = "#7570B3", "GBM" = "#6B4F3D",
                                "HGSC" = "#0A66C2", "HNSCC" = "#FF7F50",
                                "LSCC" = "#B33F40", "LUAD" = "#E0D8B8",
                                "PDAC" = "#9A2F7A", "UCEC" = "#FFE15D")) +
  theme_bw() +
  theme(
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_blank(),
    axis.text.y = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold"),
    legend.title = element_blank(),
    legend.text = element_text(size = 14, face = "bold"),
    panel.grid.minor = element_blank()
  )
print(rna_before)

# --- Perform Batch Correction using ComBat ---
library(sva)
pan_RNA_corrected <- t(ComBat(t(pan_RNA_matrix), batch = cohort))

# --- t-SNE Visualization: Post-Correction ---
set.seed(123) # Seed for reproducible t-SNE plot
set.seed(888) # Seed context from RNA correction steps
tsne_after <- Rtsne(pan_RNA_corrected, 
                    perplexity = 30, 
                    max_iter = 1000, 
                    check_duplicates = TRUE)

tsne_after_df <- data.frame(
  TSNE1 = tsne_after$Y[, 1],
  TSNE2 = tsne_after$Y[, 2],
  cohort = cohort
)

# Plot post-correction t-SNE
rna_after <- ggplot(tsne_after_df, aes(x = TSNE1, y = TSNE2, color = cohort)) +
  geom_point(size = 2, alpha = 0.7) +  
  theme_minimal() +                  
  labs(x = "After Correction") +
  scale_color_manual(values = c("BRCA" = "#BF6130", "ccRCC" = "#2F5446",
                                "COAD" = "#7570B3", "GBM" = "#6B4F3D",
                                "HGSC" = "#0A66C2", "HNSCC" = "#FF7F50",
                                "LSCC" = "#B33F40", "LUAD" = "#E0D8B8",
                                "PDAC" = "#9A2F7A", "UCEC" = "#FFE15D"))+
  theme_bw() +
  theme(
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_blank(),
    axis.text.y = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold"),
    legend.title = element_blank(),
    legend.text = element_text(size = 14, face = "bold"),
    panel.grid.minor = element_blank()
  )
print(rna_after)

pan_RNA <- as.data.frame(pan_RNA_corrected)
save(pan_RNA, file = "../data/pancancer/BCM/RNA/pan_RNA_all_corrected.RData")


# ==============================================================================
# Step 3: Align and Filter CNV and RNA Data
# ==============================================================================
load(file = "../data/pancancer/BCM/CNV/pan_CNV_dis_raw.RData") # 1023 samples x 60603 genes (discrete values: -2 to 2)[cite: 2]
load(file = "../data/pancancer/BCM/RNA/pan_RNA_all_corrected.RData") # 1033 samples x 60669 genes[cite: 2]

# Keep only shared samples and genes
sam_keep <- intersect(rownames(pan_RNA), rownames(pan_CNV_dis)) # 1018 overlapping samples
gene_keep <- intersect(colnames(pan_RNA), colnames(pan_CNV_dis)) # 60603 overlapping genes

pan_CNV_dis <- pan_CNV_dis[sam_keep, gene_keep]
pan_RNA <- pan_RNA[sam_keep, gene_keep]
save(pan_CNV_dis, pan_RNA, file = "../data/pancancer/BCM/RNA/pan_RNA_all_corrected_iGC.RData")

load(file = "../data/pancancer/BCM/RNA/pan_RNA_all_corrected_iGC.RData")

# Filter out genes where >90% of samples have neutral/zero CNV 
# (Retain genes where >= 10% of samples exhibit a CNV event)
cnv_keep <- c()
for(i in 1:dim(pan_CNV_dis)[2]){
  notna_num <- length(which(pan_CNV_dis[,i] != 0))
  if(notna_num / dim(pan_CNV_dis)[1] >= 0.1) {
    cnv_keep <- c(cnv_keep, i) 
  }
}

pan_CNV_dis <- pan_CNV_dis[, cnv_keep] # Retained 60593 genes
pan_RNA <- pan_RNA[, cnv_keep]
save(pan_CNV_dis, pan_RNA, file = "../data/pancancer/BCM/RNA/pan_RNA_90na_corrected_iGC.RData")


# ==============================================================================
# Step 4: Run iGC Analysis for CNA-Driven Genes
# ==============================================================================
# Loading datasets for the final step
load(file = "../data/pancancer/BCM/RNA/pan_RNA_all_iGC.RData")
load(file = "../data/pancancer/BCM/RNA/pan_RNA_90na_iGC.RData")
load(file = "../data/pancancer/BCM/RNA/pan_RNA_80na_iGC.RData")
load(file = "../data/pancancer/BCM/RNA/pan_RNA_90na_corrected_iGC.RData")

# Binarize CNV events: collapse high/low gains and deep/shallow deletions
pan_CNV_dis[pan_CNV_dis == 2] <- 1
pan_CNV_dis[pan_CNV_dis == -2] <- -1

# Transpose dataframes for iGC format
pan_CNV_dis <- as.data.frame(t(pan_CNV_dis))
pan_RNA <- as.data.frame(t(pan_RNA))

# Prepare the 'GENE' column required by the iGC package
pan_CNV_dis <- cbind(rownames(pan_CNV_dis), pan_CNV_dis)
colnames(pan_CNV_dis)[1] <- "GENE"
pan_CNV_dis[,1] <- as.character(pan_CNV_dis[,1])

pan_RNA <- cbind(rownames(pan_RNA), pan_RNA)
colnames(pan_RNA)[1] <- "GENE"
pan_RNA[,1] <- as.character(pan_RNA[,1])

# Convert data.frames to data.tables for performance optimization
setDT(pan_CNV_dis)
setDT(pan_RNA)

# Verify data classes
class(pan_CNV_dis)
class(pan_RNA)

# Run the primary iGC function to find Copy Number Alteration driven genes
tic("iGC Runtime")
cnv_driven_genes <- find_cna_driven_gene(pan_CNV_dis, pan_RNA)
toc()

# Check for overlap between gain-driven and loss-driven genes
intersect(cnv_driven_genes$gain_driven$GENE, cnv_driven_genes$loss_driven$GENE) # Expected: 0 overlap

# Save the final results to CSV files
write.table(cnv_driven_genes$gain_driven, file = "../res/pancancer/benchmark/iGC/iGC_90na_gaindriven.csv", sep = ",", quote = F, row.names = F)
write.table(cnv_driven_genes$loss_driven, file = "../res/pancancer/benchmark/iGC/iGC_90na_lossdriven.csv", sep = ",", quote = F, row.names = F)
write.table(cnv_driven_genes$both, file = "../res/pancancer/benchmark/iGC/iGC_90na_bothdriven.csv", sep = ",", quote = F, row.names = F)
