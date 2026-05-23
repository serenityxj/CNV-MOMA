# ==============================================================================
# Pan-Cancer Survival High-Dimensional Mediation Analysis (survHIMA)
# This script processes multi-omics data (CNV, Proteome, Phosphoproteome),
# performs batch correction, applies frequency filtering, and executes 
# the hima_survival algorithm to identify significant mediators.
# ==============================================================================

# --- Step 1: Load Required Libraries ---
library(readxl)
library(dplyr)
library(ggplot2)
library(preprocessCore)
library(tidyverse)
library(Rtsne)
library(sva)

# --- Step 2: Data Preprocessing for CNV Gain ---
# Load multi-omics datasets
load(file = "../data/pancancer/UMich_Sinai/Proteome/pan_pro_tumor_enid.RData")
load(file = "../data/pancancer/UMich_Sinai/Phosphoproteome/pan_psite_tumor_enid.RData")
load(file = "../data/pancancer/UMich_Sinai/Clinical/pan_meta_rmsam.RData")
load(file = '../data/pancancer/BCM/CNV/pan_CNV_dis_01.RData')

# Identify shared samples across all datasets
sam_keep <- Reduce(intersect, list(rownames(pan_CNV_con), rownames(pan_pro), rownames(pan_psite), 
                                   rownames(pan_meta), rownames(pan_CNV_dis)))

# Subset datasets to keep only shared samples
pan_CNV_con <- pan_CNV_con[sam_keep,]
pan_pro <- pan_pro[sam_keep,]
pan_psite <- pan_psite[sam_keep,]
pan_meta <- pan_meta[sam_keep,]
pan_CNV_dis <- pan_CNV_dis[sam_keep,]

# Check for and log CNVs that have entirely zero values
all0CNV <- c()
for(i in 1:ncol(pan_CNV_dis)){
  if(sum(pan_CNV_dis[,i] == 0) == nrow(pan_CNV_dis))
    all0CNV <- c(all0CNV, i)
}

# Combine proteome and phosphoproteome data to be used as mediators
pan_pro_psite <- cbind(pan_pro, pan_psite)

save(pan_meta, pan_CNV_dis, pan_pro, pan_psite, pan_pro_psite, file = "../data/pancancer/multiomics_data/pan_survHIMA_CNV_gain_rmsam.RData")

# --- Step 3: Data Preprocessing for CNV Loss ---
load(file = "../data/pancancer/BCM/CNV/pan_CNV_dis_raw.RData")

# Binarize CNV loss: 1 for deletion, 0 otherwise
pan_CNV_dis <- ifelse(pan_CNV_dis < 0, 1, 0)
pan_CNV_dis <- as.data.frame(pan_CNV_dis)
pan_CNV_dis <- pan_CNV_dis[sam_keep,]

# Check for all-zero CNVs in the loss dataset
all0CNV <- c()
for(i in 1:ncol(pan_CNV_dis)){
  if(sum(pan_CNV_dis[,i] == 0) == nrow(pan_CNV_dis))
    all0CNV <- c(all0CNV, i)
}

save(pan_meta, pan_CNV_dis, pan_pro, pan_psite, pan_pro_psite, file = "../data/pancancer/multiomics_data/pan_survHIMA_CNV_loss_rmsam.RData")

# --- Step 4: Normalization and Batch Correction ---
# Apply Z-score normalization for mediator data
pan_pro_psite_z <- as.data.frame(scale(pan_pro_psite))
pan_pro_psite <- pan_pro_psite_z
save(pan_pro_psite, file = "../data/pancancer/multiomics_data/pan_survHIMA_mediator_znorm.RData")

load(file = "../data/pancancer/multiomics_data/pan_survHIMA_mediator_znorm.RData")
load(file = "../data/pancancer/UMich_Sinai/Clinical/pan_meta_rmsam.RData")

# Match metadata with normalized mediator data
pan_meta <- pan_meta[rownames(pan_pro_psite),]
pan_pro_psite_matrix <- as.matrix(pan_pro_psite)
cohort <- pan_meta$cohorts

# Generate t-SNE visualization before batch correction
tsne_before <- Rtsne(pan_pro_psite_matrix, 
                     perplexity = 30, 
                     max_iter = 1000, 
                     check_duplicates = TRUE)

tsne_before_df <- data.frame(
  TSNE1 = tsne_before$Y[, 1],
  TSNE2 = tsne_before$Y[, 2],
  cohort = cohort
)

pro_psite_before <- ggplot(tsne_before_df, aes(x = TSNE1, y = TSNE2, color = cohort)) +
  geom_point(size = 2, alpha = 0.7) +  
  theme_minimal() +                  
  labs(x = "Before Correction") +
  scale_color_manual(values = c("BRCA" = "#BF6130", "ccRCC" = "#2F5446", "COAD" = "#7570B3",
                                "GBM" = "#6B4F3D", "HGSC" = "#0A66C2", "HNSCC" = "#FF7F50",
                                "LSCC" = "#B33F40", "LUAD" = "#E0D8B8", "PDAC" = "#9A2F7A",
                                "UCEC" = "#FFE15D")) +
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
print(pro_psite_before)

# Perform ComBat batch correction
pan_pro_psite_corrected <- t(ComBat(t(pan_pro_psite_matrix), batch = cohort))

# Generate t-SNE visualization after batch correction
tsne_after <- Rtsne(pan_pro_psite_corrected, 
                    perplexity = 30, 
                    max_iter = 1000, 
                    check_duplicates = TRUE)

tsne_after_df <- data.frame(
  TSNE1 = tsne_after$Y[, 1],
  TSNE2 = tsne_after$Y[, 2],
  cohort = cohort
)

pro_psite_after <- ggplot(tsne_after_df, aes(x = TSNE1, y = TSNE2, color = cohort)) +
  geom_point(size = 2, alpha = 0.7) +  
  theme_minimal() +                  
  labs(x = "After Correction") +
  scale_color_manual(values = c("BRCA" = "#BF6130", "ccRCC" = "#2F5446", "COAD" = "#7570B3",
                                "GBM" = "#6B4F3D", "HGSC" = "#0A66C2", "HNSCC" = "#FF7F50",
                                "LSCC" = "#B33F40", "LUAD" = "#E0D8B8", "PDAC" = "#9A2F7A",
                                "UCEC" = "#FFE15D")) +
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
print(pro_psite_after)

pan_pro_psite <- as.data.frame(pan_pro_psite_corrected)
save(pan_pro_psite, file = "../data/pancancer/multiomics_data/pan_survHIMA_mediator_corrected.RData")

# --- Step 5: Clean Survival Data (Remove Missing OS) ---
# Clean data for CNV Gain
load(file = "../data/pancancer/multiomics_data/pan_survHIMA_CNV_gain_rmsam.RData")
load(file = "../data/pancancer/multiomics_data/pan_survHIMA_mediator_corrected.RData")

sam_rm <- union(which(is.na(pan_meta$OS_days)), which(is.na(pan_meta$OS_event)))
pan_meta <- pan_meta[-sam_rm,]
pan_meta$Sex_01 <- as.integer(pan_meta$Sex == "Male")

pan_pro <- pan_pro[-sam_rm,]
pan_psite <- pan_psite[-sam_rm,]
pan_pro_psite <- pan_pro_psite[-sam_rm,]
pan_CNV_dis <- pan_CNV_dis[-sam_rm,]

save(pan_meta, pan_CNV_dis, pan_pro, pan_psite, pan_pro_psite, file = "../data/pancancer/multiomics_data/pan_survHIMA_CNV_gain_rmOS.RData")

# Clean data for CNV Loss
load(file = "../data/pancancer/multiomics_data/pan_survHIMA_CNV_loss_rmsam.RData")
load(file = "../data/pancancer/multiomics_data/pan_survHIMA_mediator_corrected.RData")

sam_rm <- union(which(is.na(pan_meta$OS_days)), which(is.na(pan_meta$OS_event)))
pan_meta <- pan_meta[-sam_rm,]
pan_meta$Sex_01 <- as.integer(pan_meta$Sex == "Male")

pan_pro <- pan_pro[-sam_rm,]
pan_psite <- pan_psite[-sam_rm,]
pan_pro_psite <- pan_pro_psite[-sam_rm,]
pan_CNV_dis <- pan_CNV_dis[-sam_rm,]

save(pan_meta, pan_CNV_dis, pan_pro, pan_psite, pan_pro_psite, file = "../data/pancancer/multiomics_data/pan_survHIMA_CNV_loss_rmOS.RData")

# --- Step 6: Filter CNV Data by Frequency ---
# Filter CNV Gain (Retain events occurring in at least 10% of samples)
load(file = "../data/pancancer/multiomics_data/pan_survHIMA_CNV_gain_rmOS.RData")

cnv_keep <- c()
for(i in 1:dim(pan_CNV_dis)[2]){
  notna_num <- sum(pan_CNV_dis[,i])
  if(notna_num / dim(pan_CNV_dis)[1] >= 0.1) cnv_keep <- c(cnv_keep, i) 
}

pan_CNV_dis <- pan_CNV_dis[,cnv_keep]
save(pan_CNV_dis, file = "../data/pancancer/multiomics_data/pan_CNV_gain_90na.RData") 

# Filter CNV Loss (Retain events occurring in at least 10% of samples)
load(file = "../data/pancancer/multiomics_data/pan_survHIMA_CNV_loss_rmOS.RData")

cnv_keep <- c()
for(i in 1:dim(pan_CNV_dis)[2]){
  notna_num <- sum(pan_CNV_dis[,i])
  if(notna_num / dim(pan_CNV_dis)[1] >= 0.1) cnv_keep <- c(cnv_keep, i) 
}

pan_CNV_dis <- pan_CNV_dis[,cnv_keep]
save(pan_CNV_dis, file = "../data/pancancer/multiomics_data/pan_CNV_loss_90na.RData")

# --- Step 7: Perform High-dimensional Mediation Analysis (HIMA) ---
library(HIMA)

# Toggle loading block below depending on whether analyzing Gain or Loss
# --- Load Data for CNV Gain ---
# load(file = "../data/pancancer/multiomics_data/pan_survHIMA_CNV_gain_rmOS.RData")
# load(file = "../data/pancancer/multiomics_data/pan_CNV_gain_90na.RData")

# --- Load Data for CNV Loss ---
load(file = "../data/pancancer/multiomics_data/pan_survHIMA_CNV_loss_rmOS.RData")
load(file = "../data/pancancer/multiomics_data/pan_CNV_loss_90na.RData")

# Assign variables for HIMA function
phenodat <- pan_meta
CNV <- pan_CNV_dis
mediator <- pan_pro_psite

# Initialize data frame to store results
colnm <- c("cnv_id", "Index", "alpha_hat", "alpha_se", "beta_hat", "beta_se", "IDE", "rimp", "pmax")
hima.res <- data.frame(matrix(ncol = length(colnm), nrow = 0))
colnames(hima.res) <- colnm

# Iterate through each CNV column and apply hima_survival
for(i in 1:dim(CNV)[2]){
  
  cnvname <- colnames(CNV)[i]
  CNV_tmp <- CNV %>%
    dplyr::select(which(colnames(CNV) == cnvname))
  
  survHIMA.tmp <- hima_survival(X = CNV_tmp[,1], 
                                M = mediator,
                                COV = phenodat[, c("Sex_01", "Age")],
                                OT = phenodat$OS_days,
                                status = phenodat$OS_event,
                                FDRcut = 0.5,
                                scale = TRUE, 
                                verbose = FALSE
  )
  
  # Check if results exist and append to the main data frame
  if(!is.null(nrow(survHIMA.tmp))) {
    cnv_id <- rep(cnvname, nrow(survHIMA.tmp))
    hima.tmp <- cbind(cnv_id, survHIMA.tmp)
    hima.res <- rbind(hima.res, hima.tmp)
  } else {
    hima.tmp <- c(cnvname, rep(NA, 8))
    hima.res <- rbind(hima.res, hima.tmp)
    colnames(hima.res) <- colnm
  }
}

colnames(hima.res)[1:2] <- c("CNV", "mediator")

# Save the final results to CSV
# write.csv(hima.res, file = "../res/pancancer/benchmark/HIMA/pan_hima_CNV_gain_90na_0.5.csv", quote = FALSE, row.names = FALSE)
# write.csv(hima.res, file = "../res/pancancer/benchmark/HIMA/pan_hima_CNV_loss_90na_0.5.csv", quote = FALSE, row.names = FALSE)