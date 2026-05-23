# ==============================================================================
# Pipeline for Method Result Summary and Random Forest Modeling
# This script integrates benchmark results (HIMA, CNAmet, iGC, OncodriveCIS),
# extracts gene features (Length, PPI Degree, pLI), and trains a Random Forest 
# model with SMOTE to predict copy number-driven cancer genes.
# ==============================================================================

library(biomaRt)
library(dplyr)
library(ggplot2)
library(readr)
library(readxl)
library(randomForest)
library(caret)
library(DMwR) 
library(pROC)
library(tidyr)
library(reshape2)
library(UpSetR)
library(tidyverse)
library(ggVennDiagram)
library(ggupset)
library(STRINGdb)

# ==============================================================================
# Helper Functions
# ==============================================================================

# Convert Ensembl IDs to HGNC Gene Symbols using biomaRt
convert_ensembl_to_symbol <- function(ids) {
  ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
  getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol", "external_gene_name", "gene_biotype", "description"),
    filters = "ensembl_gene_id",
    values = ids,
    mart = ensembl
  )
}

# Extract gene features including GC content, start/end positions, and biotype
get_gene_features <- function(gene_symbols) {
  # Connect to the Ensembl human database
  mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
  
  # Retrieve features: external gene name, start/end position, GC content, and biotype
  features <- getBM(
    attributes = c("external_gene_name", "start_position", "end_position", 
                   "percentage_gene_gc_content", "gene_biotype"),
    filters = "external_gene_name",
    values = gene_symbols,
    mart = mart
  )
  
  # Calculate gene length
  features$gene_length <- features$end_position - features$start_position
  
  # If a gene symbol maps to multiple locations (e.g., isoforms), keep the longest one
  features_clean <- features %>%
    group_split(external_gene_name) %>%
    purrr::map_dfr(~ .x[which.max(.x$gene_length), ])
  
  return(features_clean)
}

# Add cancer gene labels for result comparison
add_cancer_gene_label <- function(rank_res, cancer_gene){
  inter_gene_row <- which(rank_res$hgnc_symbol %in% cancer_gene)
  is_cancer_gene <- rep(0, times = nrow(rank_res))
  is_cancer_gene[inter_gene_row] <- 1
  rank_res <- cbind(CancerGene = is_cancer_gene, rank_res)
  
  rank_res$CancerGene <- factor(rank_res$CancerGene, 
                                levels = c(0, 1),
                                labels = c("NonCancer", "Cancer"))
  return(rank_res)
}

# Train a Random Forest model using SMOTE to handle class imbalance
train_randomforest_smote <- function(train_data, cancer_gene){
  inter_gene_row <- which(rownames(train_data) %in% cancer_gene)
  is_cancer_gene <- rep(0, times = nrow(train_data))
  is_cancer_gene[inter_gene_row] <- 1
  train_data <- cbind(CancerGene = is_cancer_gene, train_data)
  
  train_data$CancerGene <- factor(train_data$CancerGene, 
                                  levels = c(0, 1),
                                  labels = c("NonCancer", "Cancer"))
  
  ctrl <- trainControl(
    method = "cv",
    number = 5,
    sampling = "smote",        
    classProbs = TRUE,
    summaryFunction = twoClassSummary,
    savePredictions = TRUE,
    allowParallel = TRUE
  )
  
  set.seed(888)
  model <- train(
    x = train_data[, -which(names(train_data) == "CancerGene")],  
    y = train_data$CancerGene,         
    method = "rf",
    trControl = ctrl,
    metric = "ROC",             
    tuneLength = 7,             
    ntree = 1000,
    strata = train_data$CancerGene 
  )
  
  return(model)
}

# Predict on testing dataset and rank genes
rf_gene_rank <- function(rf_model, test_data, cancer_gene){
  predictions <- predict(rf_model, test_data)
  prob_scores <- predict(rf_model, test_data, type = "prob")[, "Cancer"]
  
  rf_rank <- rank(-prob_scores, ties.method = "first")
  
  inter_gene_row <- which(rownames(test_data) %in% cancer_gene)
  is_cancer_gene <- rep(0, times = nrow(test_data))
  is_cancer_gene[inter_gene_row] <- 1
  test_data <- cbind(CancerGene = is_cancer_gene, test_data)
  test_data$CancerGene <- factor(test_data$CancerGene, 
                                 levels = c(0, 1),
                                 labels = c("NonCancer", "Cancer"))
  
  test_data$rf_pred <- predictions
  test_data$rf_score <- prob_scores
  test_data$rank_rf <- rf_rank
  
  accuracy <- mean(predictions == test_data$CancerGene)
  print(paste("Accuracy:", round(accuracy * 100, 2), "%"))
  
  return(test_data)
}

# Generate simulation data for plotting rank distributions
gen_plot_dat <- function(rank_data, rank_column, nsim = 100){
  inter_gene_row <- which(rank_data$CancerGene == "Cancer")
  inter_gene_rank <- rank_data[inter_gene_row, rank_column]
  
  inter_gene_top <- data.frame()
  for(i in 1:ncol(inter_gene_rank)){
    top50 <- sum(inter_gene_rank[,i] <= 50) 
    top100 <- sum(inter_gene_rank[,i] <= 100) 
    top200 <- sum(inter_gene_rank[,i] <= 200) 
    top300 <- sum(inter_gene_rank[,i] <= 300) 
    top400 <- sum(inter_gene_rank[,i] <= 400)
    top500 <- sum(inter_gene_rank[,i] <= 500)
    
    real <- c(top50, top100, top200, top300, top400, top500)
    inter_gene_top <- rbind(inter_gene_top, real)
    rownames(inter_gene_top)[i] <- colnames(inter_gene_rank)[i]
  }
  
  colnames(inter_gene_top) <- c("top50", "top100", "top200", "top300", "top400", "top500")
  
  inter_gene_top_long <- reshape2::melt(inter_gene_top, variable.name = "Top", value.name = "count")
  inter_gene_top_long$group <- rep(rownames(inter_gene_top), by = nrow(inter_gene_top))
  
  sim_dat <- data.frame()
  for(i in 1:nsim){
    sam <- sample(1:nrow(rank_data), length(inter_gene_row), replace = FALSE)
    top50 <- sum(sam <= 50) 
    top100 <- sum(sam <= 100) 
    top200 <- sum(sam <= 200)
    top300 <- sum(sam <= 300) 
    top400 <- sum(sam <= 400)
    top500 <- sum(sam <= 500) 
    
    sim <- c(top50, top100, top200, top300, top400, top500)
    sim_dat <- rbind(sim_dat, sim)
  }
  
  colnames(sim_dat) <- c("top50", "top100", "top200", "top300", "top400", "top500")
  sim_dat_long <- reshape2::melt(sim_dat, variable.name = "Top", value.name = "count")
  
  sim_mean <- apply(sim_dat, 2, mean)
  sim_top <- cbind(c("top50", "top100", "top200", "top300", "top400", "top500"),
                   sim_mean,
                   rep("sim_mean", times = 6))
  
  colnames(sim_top) <- colnames(inter_gene_top_long)
  inter_gene_top_long <- rbind(inter_gene_top_long, sim_top)
  inter_gene_top_long$count <- as.numeric(inter_gene_top_long$count)
  gene_count_m <- rep(c(50, 100, 200, 300, 400, 500), times = rep(nrow(inter_gene_top), times = 6))
  gene_count_sim <- c(50, 100, 200, 300, 400, 500)
  
  gene_count <- c(gene_count_m, gene_count_sim)
  inter_gene_top_long$percentage <- round(inter_gene_top_long$count / gene_count * 100, 2)
  
  return(list(gene_top = inter_gene_top_long, sim_rank = sim_dat_long))
}

# Extract the top N gene names for given ranking columns
topn_gene_name <- function(rank_data, rank_column, methodnm, gene_column, topn = 100){
  top_genenm <- c()
  for(i in rank_column){
    row_keep <- which(rank_data[,i] <= topn)
    top_genenm <- cbind(top_genenm, rank_data[row_keep, gene_column])
  }
  top_genenm <- as.data.frame(top_genenm)
  colnames(top_genenm) <- methodnm
  return(top_genenm)
}

# Calculate Recall@N for a single model
calculate_recall_at_n <- function(true_labels, predicted_scores, n_values) {
  # Sort by predicted scores in descending order
  df <- data.frame(true_label = true_labels, score = predicted_scores)
  df <- df[order(-df$score), ]
  
  recalls <- numeric(length(n_values))
  
  for (i in seq_along(n_values)) {
    n <- n_values[i]
    top_n <- head(df, n)
    tp <- sum(top_n$true_label == "Cancer")
    total_positives <- sum(df$true_label == "Cancer")
    
    if (total_positives > 0) {
      recalls[i] <- tp / total_positives
    } else {
      recalls[i] <- 0
    }
  }
  
  return(data.frame(N = n_values, Recall = recalls))
}

# Calculate Recall@N for multiple models
calculate_multiple_recalls <- function(true_labels, predictions_list, n_values, model_names) {
  all_recalls <- data.frame()
  
  for (i in seq_along(predictions_list)) {
    model_recall <- calculate_recall_at_n(true_labels, predictions_list[[i]], n_values)
    model_recall$Model <- model_names[i]
    all_recalls <- rbind(all_recalls, model_recall)
  }
  
  return(all_recalls)
}

# Calculate Precision@N for a single model
calculate_precision_at_n <- function(true_labels, predicted_scores, n_values) {
  # Sort by predicted scores in descending order
  df <- data.frame(true_label = true_labels, score = predicted_scores)
  df <- df[order(-df$score), ]
  
  precisions <- numeric(length(n_values))
  
  for (i in seq_along(n_values)) {
    n <- n_values[i]
    top_n <- head(df, n)
    # Calculate the number of true positives in the top N
    tp <- sum(top_n$true_label == "Cancer")
    
    # Precision = TP / N
    precisions[i] <- tp / n
  }
  
  return(data.frame(N = n_values, Precision = precisions))
}

# Calculate NDCG@N for a single model
calculate_ndcg_at_n <- function(true_labels, predicted_scores, n_values) {
  # Sort by predicted scores in descending order
  df <- data.frame(true_label = true_labels, score = predicted_scores)
  df <- df[order(-df$score), ]
  
  # Convert labels to numeric values: Cancer as 1, otherwise 0
  rel <- as.numeric(df$true_label == "Cancer")
  
  ndcgs <- numeric(length(n_values))
  
  for (i in seq_along(n_values)) {
    n <- n_values[i]
    
    # 1. Calculate DCG@N for the current ranking
    rel_n <- rel[1:n]
    # Formula: rel_i / log2(i + 1)
    dcg <- sum(rel_n / log2(seq_along(rel_n) + 1))
    
    # 2. Calculate ideal IDCG@N (all positive classes ranked at the top)
    ideal_rel <- sort(rel, decreasing = TRUE)[1:n]
    idcg <- sum(ideal_rel / log2(seq_along(ideal_rel) + 1))
    
    # 3. Calculate NDCG
    ndcgs[i] <- if (idcg > 0) dcg / idcg else 0
  }
  
  return(data.frame(N = n_values, NDCG = ndcgs))
}

# Calculate multiple models for Precision or NDCG
calculate_multiple_metrics <- function(true_labels, predictions_list, n_values, model_names, type = "Precision") {
  all_results <- data.frame()
  
  # Select the appropriate calculation function based on type
  func <- if (type == "Precision") calculate_precision_at_n else calculate_ndcg_at_n
  
  for (i in seq_along(predictions_list)) {
    model_res <- func(true_labels, predictions_list[[i]], n_values)
    model_res$Model <- model_names[i]
    all_results <- rbind(all_results, model_res)
  }
  
  return(all_results)
}

# ==============================================================================
# CNV Gain Analysis Section
# ==============================================================================

# ----------------- Merge Benchmark Results -----------------

# HIMA
hima_res <- read.csv(file = "../res/pancancer/benchmark/HIMA/pan_hima_CNVgain_90na_0.5.csv", header = T)
hima_res <- hima_res[!is.na(hima_res$pmax),]
hima_res <- hima_res[which(hima_res$pmax <= 0.5),]
ensembl_gene_id <- sub("\\..*", "", hima_res$CNV)
hima_res$ensembl_gene_id <- ensembl_gene_id
colnames(hima_res)[1] <- "gene"

# Retain the record with the maximum relative importance (rimp) for duplicate genes
row_rm <- c()
for(gene_id in names(which(table(hima_res$ensembl_gene_id) > 1))){
  gene_rows <- which(hima_res$ensembl_gene_id == gene_id)
  row_keep <- which.max(hima_res$rimp[gene_rows]) + min(gene_rows) - 1
  row_rm <- c(row_rm, setdiff(gene_rows, row_keep))
}
hima_res <- hima_res[setdiff(1:dim(hima_res)[1], row_rm), ]

# CNAmet
cnamet_res <- read.csv(file = "../res/pancancer/benchmark/CNAmet/CNAmet_90na_gaindriven.csv", header = T)
cnamet_res$CWFDR <- p.adjust(cnamet_res$CWPvalue, method = "BH")
cnamet_res <- cnamet_res[!is.na(cnamet_res$CW), c(3,4,8,10,11)]
ensembl_gene_id <- sub("\\..*", "", cnamet_res$Gene)
cnamet_res$ensembl_gene_id <- ensembl_gene_id

# iGC
igc_res <- read.csv(file = "../res/pancancer/benchmark/iGC/iGC_90na_gaindriven.csv", header = T)
ensembl_gene_id <- sub("\\..*", "", igc_res$GENE)
igc_res$ensembl_gene_id <- ensembl_gene_id

# OncodriveCIS
onco_res <- read.table(file = "../res/pancancer/benchmark/OncodriveCIS/OncoCNA.90na.IQR2.AMP", header = T)
ensembl_gene_id <- sub("\\..*", "", onco_res$ENS.ID)
onco_res$ensembl_gene_id <- ensembl_gene_id
p_comb <- pnorm(onco_res$Z.COMBINED, lower.tail = FALSE)
onco_res$P.COMB <- p_comb
onco_res$FDR <- p.adjust(p_comb, method = "BH")

row_rm <- c()
for(gene_id in names(which(table(onco_res$ensembl_gene_id) > 1))){
  gene_rows <- which(onco_res$ensembl_gene_id == gene_id)
  row_keep <- which.min(onco_res$P.COMB[gene_rows]) + min(gene_rows) - 1
  row_rm <- c(row_rm, setdiff(gene_rows, row_keep))
}
onco_res <- onco_res[setdiff(1:dim(onco_res)[1], row_rm), ]

save(hima_res, cnamet_res, igc_res, onco_res, file = "../res/pancancer/benchmark/res_gain_251022.RData")

# ----------------- Transfer ENID into Gene Symbols -----------------

load(file = "../res/pancancer/benchmark/res_gain_251022.RData")
union_enid <- Reduce(union, list(hima_res$ensembl_gene_id, onco_res$ensembl_gene_id, igc_res$ensembl_gene_id, 
                                 cnamet_res$ensembl_gene_id))

union_gene <- convert_ensembl_to_symbol(union_enid) 
union_gene <- union_gene[which(union_gene$hgnc_symbol != ""),]

# Remove genes with duplicate Ensembl IDs or HGNC symbols
row_rm <- c(which(union_gene$hgnc_symbol %in% names(which(table(union_gene$hgnc_symbol) > 1))),
            which(union_gene$ensembl_gene_id %in% names(which(table(union_gene$ensembl_gene_id) > 1))))
union_gene <- union_gene[setdiff(1:dim(union_gene)[1], row_rm), ]

# Left join all results
merge_res <- union_gene %>%
  left_join(hima_res[,2:10], by = "ensembl_gene_id") %>%
  left_join(onco_res[,6:9], by = "ensembl_gene_id") %>%
  left_join(igc_res[,c(2:3,11)], by = "ensembl_gene_id") %>%
  left_join(cnamet_res[,c(1:2,5:6)], by = "ensembl_gene_id")

colnames(merge_res)[6:21] <- c(paste0("hima.", colnames(merge_res)[6:13]), 
                               paste0("oncodrivecis.", colnames(merge_res)[14:16]),
                               paste0("igc.", colnames(merge_res)[17:18]),
                               paste0("cnamet.", colnames(merge_res)[19:21]))

write.csv(merge_res, file = "../res/pancancer/benchmark/merge_res_gain_251022.csv", row.names = F)

# ----------------- Add Extra Features -----------------

merge_res <- read.csv(file = "../res/pancancer/benchmark/merge_res_gain_251022.csv", header = T)

# Gene length extraction
extra_info <- get_gene_features(merge_res$hgnc_symbol)
extra_info <- extra_info[,c("external_gene_name", "gene_length")]

# Protein-Protein Interaction (PPI) Degree
string_db <- STRINGdb$new(version="11.5", species=9606, score_threshold=400)
# Map gene symbols to STRING database IDs
mapped <- string_db$map(data.frame(gene=merge_res$hgnc_symbol), "gene")
# Retrieve the global PPI network and calculate node degrees
full_graph <- string_db$get_graph()
gene_degree <- data.frame(
  STRING_id = names(igraph::degree(full_graph)),
  ppi_degree = igraph::degree(full_graph)
)

# Merge PPI degrees into the feature table
ppi_dg <- mapped %>%
  inner_join(gene_degree, by = "STRING_id") %>%
  dplyr::select(gene, ppi_degree)

# Remove duplicate genes, keeping the one with the highest PPI degree
ppi_dg <- ppi_dg %>%
  group_by(gene) %>%
  slice_max(order_by = ppi_degree, n = 1, with_ties = FALSE) %>%
  ungroup()

# pLI Extraction
dest_file <- "../data/pancancer/gnomad_pli.txt.bgz"
pli_data <- read_tsv(dest_file)

# Note: gnomAD may have multiple rows per gene; retain the highest pLI score
pli_clean <- pli_data %>%
  dplyr::select(gene, pI = pLI) %>%
  group_by(gene) %>%
  summarize(pLI = max(pI, na.rm = TRUE)) %>%
  ungroup()
pli_clean <- pli_clean[!is.infinite(pli_clean$pLI),]

# Add features: gene length, ppi degree, pLI
merge_res <- left_join(merge_res, ppi_dg, by = c("hgnc_symbol" = "gene"))
merge_res <- left_join(merge_res, extra_info, by = c("hgnc_symbol" = "external_gene_name"))
merge_res$gene_length[is.na(merge_res$gene_length)] <- median(merge_res$gene_length, na.rm=TRUE)
merge_res$ppi_degree[is.na(merge_res$ppi_degree)] <- 0

merge_res <- merge_res %>%
  left_join(pli_clean, by = c("hgnc_symbol" = "gene"))
merge_res$pLI[is.na(merge_res$pLI)] <- median(merge_res$pLI, na.rm = TRUE)

# Restore row names
rownames(merge_res) <- merge_res$hgnc_symbol
write.csv(merge_res, file = "../res/pancancer/benchmark/merge_res_gain_pLI_260112.csv", row.names = F)

# ----------------- Train Random Forest Model -----------------

load(file = "../data/pancancer/cancer_gene/CCDRef.RData")
merge_res <- read.csv(file = "../res/pancancer/benchmark/merge_res_gain_pLI_260112.csv", header = T)

merge_res <- add_cancer_gene_label(merge_res, cnv_gene)
cancer_num <- length(which(merge_res$CancerGene == "Cancer"))

# Split data into training (70%) and testing (30%) sets based on available records
hima_gene <- which(!is.na(merge_res$hima.pmax))
hima_res <- merge_res[hima_gene, c(8:14, 23:25)]
nlog10p <- -log10(hima_res$hima.pmax)
hima_res$hima.pmax <- nlog10p

rownames(hima_res) <- merge_res$hgnc_symbol[hima_gene]
hima_label <- merge_res$CancerGene[hima_gene]

cancer_idx <- which(merge_res$hgnc_symbol[hima_gene] %in% cnv_gene)
set.seed(888)
train_idx <- createDataPartition(hima_label, p = 0.7, list = FALSE)
train_data <- hima_res[train_idx, ]
test_data <- hima_res[-train_idx, ]

save(train_data, test_data, file = "../res/pancancer/benchmark/train_test_cnv_gain_260112.RData")

load(file = "../res/pancancer/benchmark/train_test_cnv_gain_260112.RData")
set.seed(888)
rf_model <- train_randomforest_smote(train_data = train_data, cancer_gene = cnv_gene)
rf_rank <- rf_gene_rank(rf_model = rf_model, test_data = test_data, cancer_gene = cnv_gene)
rf_rank$hgnc_symbol <- rownames(rf_rank)

all_test_row <- setdiff(1:nrow(merge_res), which(merge_res$hgnc_symbol %in% rownames(train_data)))
all_test_data <- merge_res[all_test_row, ]

all_test_data <- all_test_data %>%
  left_join(rf_rank[,12:15], by = "hgnc_symbol")

colnames(all_test_data)[c(26:28)] <- c("hima.pred", "hima.score", "hima.rank")

# Assign ranks based on specific tool score orientations (for OncodriveCIS gain data, decrease rank)
onco.rank <- rank(-all_test_data$oncodrivecis.Z.COMBINED, ties.method = "first")
onco.pred <- factor(as.numeric(all_test_data$oncodrivecis.FDR <= 0.05), levels = c(0, 1), labels = c("NonCancer", "Cancer"))
onco.pred[is.na(onco.pred)] <- "NonCancer"

igc.rank <- rank(all_test_data$igc.p_value, ties.method = "first")
igc.pred <- factor(as.numeric(all_test_data$igc.fdr <= 0.05), levels = c(0, 1), labels = c("NonCancer", "Cancer"))
igc.pred[is.na(igc.pred)] <- "NonCancer"

cnamet.rank <- rank(-all_test_data$cnamet.CW, ties.method = "first")
cnamet.pred <- factor(as.numeric(all_test_data$cnamet.CWFDR <= 0.05), levels = c(0, 1), labels = c("NonCancer", "Cancer"))
cnamet.pred[is.na(cnamet.pred)] <- "NonCancer"

hima.rank <- rank(-all_test_data$hima.score, ties.method = "first")
hima.pred <- all_test_data$hima.pred
hima.pred[is.na(hima.pred)] <- "NonCancer"

all_test_data$onco.rank <- onco.rank
all_test_data$onco.pred <- onco.pred
all_test_data$igc.rank <- igc.rank
all_test_data$igc.pred <- igc.pred
all_test_data$cnamet.rank <- cnamet.rank
all_test_data$cnamet.pred <- cnamet.pred
all_test_data$hima.rank <- hima.rank
all_test_data$hima.pred <- hima.pred

# Generate plot data and extract top N genes
set.seed(888)
plot_dat <- gen_plot_dat(rank_data = all_test_data, rank_column = c(28,29,31,33), nsim = 100)
gene_top <- plot_dat$gene_top
sim_rank <- plot_dat$sim_rank

top_genenm <- topn_gene_name(rank_data = all_test_data, rank_column = c(28,29,31,33), 
                             methodnm = c("CNV-MOMA", "OncodriveCIS", "iGC", "CNAmet"), 
                             gene_column = 3, topn = 100)

# Calculate Evaluation Metrics
set.seed(888)
predictions_list <- list(
  "CNV-MOMA" = all_test_data$hima.score,
  "CNAmet" = all_test_data$cnamet.CW, 
  "iGC" = -all_test_data$igc.p_value, 
  "OncodriveCIS" = all_test_data$oncodrivecis.Z.COMBINED, 
  "Random" = runif(dim(all_test_data)[1])
)

model_names <- names(predictions_list)
n_values <- seq(50, 500, by = 50)

recall_top <- calculate_multiple_recalls(all_test_data$CancerGene, predictions_list, n_values, model_names)
precision_top <- calculate_multiple_metrics(all_test_data$CancerGene, predictions_list, n_values, model_names, type = "Precision")
ndcg_top <- calculate_multiple_metrics(all_test_data$CancerGene, predictions_list, n_values, model_names, type = "ndcg")

save(rf_model, cnv_gene, all_test_data, gene_top, sim_rank, top_genenm, recall_top, precision_top, ndcg_top, file = "../res/pancancer/benchmark/plot_cnv_gain_260120.RData") 

# Extract Best Threshold Using Youden's Index
load(file = "../res/pancancer/benchmark/plot_cnv_gain_260120.RData")
prob_predictions <- all_test_data$hima.score
true_labels <- as.factor(all_test_data$CancerGene)
roc_obj <- roc(true_labels, prob_predictions)

best_point <- coords(roc_obj, "best", 
                     ret = c("threshold", "specificity", "sensitivity", "accuracy"))
best_threshold <- best_point$threshold

# ==============================================================================
# CNV Loss Analysis Section
# ==============================================================================

# ----------------- Merge Benchmark Results -----------------

# HIMA
hima_res <- read.csv(file = "../res/pancancer/benchmark/HIMA/pan_hima_CNVloss_90na_0.5.csv", header = T)
hima_res <- hima_res[!is.na(hima_res$pmax),]
hima_res <- hima_res[which(hima_res$pmax <= 0.5),]
ensembl_gene_id <- sub("\\..*", "", hima_res$CNV)
hima_res$ensembl_gene_id <- ensembl_gene_id
colnames(hima_res)[1] <- "gene"

row_rm <- c()
for(gene_id in names(which(table(hima_res$ensembl_gene_id) > 1))){
  gene_rows <- which(hima_res$ensembl_gene_id == gene_id)
  row_keep <- which.max(hima_res$rimp[gene_rows]) + min(gene_rows) - 1
  row_rm <- c(row_rm, setdiff(gene_rows, row_keep))
}
hima_res <- hima_res[setdiff(1:dim(hima_res)[1], row_rm), ]

# OncodriveCIS
onco_res <- read.table(file = "../res/pancancer/benchmark/OncodriveCIS/OncoCNA.90na.IQR2.DEL", header = T)
ensembl_gene_id <- sub("\\..*", "", onco_res$ENS.ID)
onco_res$ensembl_gene_id <- ensembl_gene_id
p_comb <- pnorm(onco_res$Z.COMBINED, lower.tail = TRUE)
onco_res$P.COMB <- p_comb
onco_res$FDR <- p.adjust(p_comb, method = "BH")

row_rm <- c()
for(gene_id in names(which(table(onco_res$ensembl_gene_id) > 1))){
  gene_rows <- which(onco_res$ensembl_gene_id == gene_id)
  row_keep <- which.min(onco_res$P.COMB[gene_rows]) + min(gene_rows) - 1
  row_rm <- c(row_rm, setdiff(gene_rows, row_keep))
}
onco_res <- onco_res[setdiff(1:dim(onco_res)[1], row_rm), ]

# iGC
igc_res <- read.csv(file = "../res/pancancer/benchmark/iGC/iGC_90na_lossdriven.csv", header = T)
ensembl_gene_id <- sub("\\..*", "", igc_res$GENE)
igc_res$ensembl_gene_id <- ensembl_gene_id

row_rm <- c()
for(gene_id in names(which(table(igc_res$ensembl_gene_id) > 1))){
  gene_rows <- which(igc_res$ensembl_gene_id == gene_id)
  row_keep <- which.min(igc_res$p_value[gene_rows]) + min(gene_rows) - 1
  row_rm <- c(row_rm, setdiff(gene_rows, row_keep))
}
igc_res <- igc_res[setdiff(1:dim(igc_res)[1], row_rm), ]

# CNAmet
cnamet_res <- read.csv(file = "../res/pancancer/benchmark/CNAmet/CNAmet_90na_lossdriven.csv", header = T) 
cnamet_res$CWFDR <- p.adjust(cnamet_res$CWPvalue, method = "BH")
cnamet_res <- cnamet_res[!is.na(cnamet_res$CW), c(3,4,8,10,11)]
ensembl_gene_id <- sub("\\..*", "", cnamet_res$Gene)
cnamet_res$ensembl_gene_id <- ensembl_gene_id

row_rm <- c()
for(gene_id in names(which(table(cnamet_res$ensembl_gene_id) > 1))){
  gene_rows <- which(cnamet_res$ensembl_gene_id == gene_id)
  row_keep <- which.min(cnamet_res$CWPvalue[gene_rows]) + min(gene_rows) - 1
  row_rm <- c(row_rm, setdiff(gene_rows, row_keep))
}
cnamet_res <- cnamet_res[setdiff(1:dim(cnamet_res)[1], row_rm), ]

save(hima_res, onco_res, igc_res, cnamet_res, file = "../res/pancancer/benchmark/res_loss_251022.RData")

# ----------------- Transfer ENID into Gene Symbols -----------------

load(file = "../res/pancancer/benchmark/res_loss_251022.RData")

union_enid <- Reduce(union, list(hima_res$ensembl_gene_id, onco_res$ensembl_gene_id, igc_res$ensembl_gene_id, 
                                 cnamet_res$ensembl_gene_id))

union_gene <- convert_ensembl_to_symbol(union_enid)
union_gene <- union_gene[which(union_gene$hgnc_symbol != ""),]

row_rm <- c(which(union_gene$hgnc_symbol %in% names(which(table(union_gene$hgnc_symbol) > 1))),
            which(union_gene$ensembl_gene_id %in% names(which(table(union_gene$ensembl_gene_id) > 1))))
union_gene <- union_gene[setdiff(1:dim(union_gene)[1], row_rm), ]

# Left join all results
merge_res <- union_gene %>%
  left_join(hima_res[,2:10], by = "ensembl_gene_id") %>%
  left_join(onco_res[,6:9], by = "ensembl_gene_id") %>%
  left_join(igc_res[,c(2:3,11)], by = "ensembl_gene_id") %>%
  left_join(cnamet_res[,c(1:2,5:6)], by = "ensembl_gene_id")

colnames(merge_res)[6:21] <- c(paste0("hima.", colnames(merge_res)[6:13]), 
                               paste0("oncodrivecis.", colnames(merge_res)[14:16]),
                               paste0("igc.", colnames(merge_res)[17:18]),
                               paste0("cnamet.", colnames(merge_res)[19:21]))

write.csv(merge_res, file = "../res/pancancer/benchmark/merge_res_loss_251022.csv", row.names = F)

# ----------------- Add Extra Features -----------------

merge_res <- read.csv(file = "../res/pancancer/benchmark/merge_res_loss_251022.csv", header = T)

extra_info <- get_gene_features(merge_res$hgnc_symbol)
extra_info <- extra_info[,c("external_gene_name", "gene_length")]

mapped <- string_db$map(data.frame(gene=merge_res$hgnc_symbol), "gene")
full_graph <- string_db$get_graph()
gene_degree <- data.frame(
  STRING_id = names(igraph::degree(full_graph)),
  ppi_degree = igraph::degree(full_graph)
)

ppi_dg <- mapped %>%
  inner_join(gene_degree, by = "STRING_id") %>%
  dplyr::select(gene, ppi_degree)
ppi_dg <- ppi_dg %>%
  group_by(gene) %>%
  slice_max(order_by = ppi_degree, n = 1, with_ties = FALSE) %>%
  ungroup()

dest_file <- "../data/pancancer/gnomad_pli.txt.bgz"
pli_data <- read_tsv(dest_file)

pli_clean <- pli_data %>%
  dplyr::select(gene, pI = pLI) %>%
  group_by(gene) %>%
  summarize(pLI = max(pI, na.rm = TRUE)) %>%
  ungroup()
pli_clean <- pli_clean[!is.infinite(pli_clean$pLI),]

merge_res <- left_join(merge_res, ppi_dg, by = c("hgnc_symbol" = "gene"))
merge_res <- left_join(merge_res, extra_info, by = c("hgnc_symbol" = "external_gene_name"))
merge_res$gene_length[is.na(merge_res$gene_length)] <- median(merge_res$gene_length, na.rm=TRUE)
merge_res$ppi_degree[is.na(merge_res$ppi_degree)] <- 0

merge_res <- merge_res %>%
  left_join(pli_clean, by = c("hgnc_symbol" = "gene"))
merge_res$pLI[is.na(merge_res$pLI)] <- median(merge_res$pLI, na.rm = TRUE)

rownames(merge_res) <- merge_res$hgnc_symbol
write.csv(merge_res, file = "../res/pancancer/benchmark/merge_res_loss_pLI_260112.csv", row.names = F)

# ----------------- Train Random Forest Model -----------------

load(file = "../data/pancancer/cancer_gene/CCDRef.RData")
merge_res <- read.csv(file = "../res/pancancer/benchmark/merge_res_loss_pLI_260112.csv", header = T)

merge_res <- add_cancer_gene_label(merge_res, cnv_gene)
cancer_num <- length(which(merge_res$CancerGene == "Cancer"))

# Split data into training (70%) and testing (30%) sets
hima_gene <- which(!is.na(merge_res$hima.pmax))
hima_res <- merge_res[hima_gene, c(8:14, 23:25)]
nlog10p <- -log10(hima_res$hima.pmax)
hima_res$hima.pmax <- nlog10p

rownames(hima_res) <- merge_res$hgnc_symbol[hima_gene]
hima_label <- merge_res$CancerGene[hima_gene]

cancer_idx <- which(merge_res$hgnc_symbol[hima_gene] %in% cnv_gene)
set.seed(888)
train_idx <- createDataPartition(hima_label, p = 0.7, list = FALSE)
train_data <- hima_res[train_idx, ]
test_data <- hima_res[-train_idx, ]

save(train_data, test_data, file = "../res/pancancer/benchmark/train_test_cnv_loss_260112.RData")

load(file = "../res/pancancer/benchmark/train_test_cnv_loss_260112.RData")
set.seed(888)
rf_model <- train_randomforest_smote(train_data = train_data, cancer_gene = cnv_gene)
rf_rank <- rf_gene_rank(rf_model = rf_model, test_data = test_data, cancer_gene = cnv_gene)
rf_rank$hgnc_symbol <- rownames(rf_rank)

all_test_row <- setdiff(1:nrow(merge_res), which(merge_res$hgnc_symbol %in% rownames(train_data)))
all_test_data <- merge_res[all_test_row, ]

all_test_data <- all_test_data %>%
  left_join(rf_rank[,12:15], by = "hgnc_symbol")

colnames(all_test_data)[c(26:28)] <- c("hima.pred", "hima.score", "hima.rank")

# Assign ranks based on specific tool score orientations (for OncodriveCIS loss data, increase rank)
onco.rank <- rank(all_test_data$oncodrivecis.Z.COMBINED, ties.method = "first")
onco.pred <- factor(as.numeric(all_test_data$oncodrivecis.FDR <= 0.05), levels = c(0, 1), labels = c("NonCancer", "Cancer"))
onco.pred[is.na(onco.pred)] <- "NonCancer"

igc.rank <- rank(all_test_data$igc.p_value, ties.method = "first")
igc.pred <- factor(as.numeric(all_test_data$igc.fdr <= 0.05), levels = c(0, 1), labels = c("NonCancer", "Cancer"))
igc.pred[is.na(igc.pred)] <- "NonCancer"

cnamet.rank <- rank(-all_test_data$cnamet.CW, ties.method = "first")
cnamet.pred <- factor(as.numeric(all_test_data$cnamet.CWFDR <= 0.05), levels = c(0, 1), labels = c("NonCancer", "Cancer"))
cnamet.pred[is.na(cnamet.pred)] <- "NonCancer"

hima.rank <- rank(-all_test_data$hima.score, ties.method = "first")
hima.pred <- all_test_data$hima.pred
hima.pred[is.na(hima.pred)] <- "NonCancer"

all_test_data$onco.rank <- onco.rank
all_test_data$onco.pred <- onco.pred
all_test_data$igc.rank <- igc.rank
all_test_data$igc.pred <- igc.pred
all_test_data$cnamet.rank <- cnamet.rank
all_test_data$cnamet.pred <- cnamet.pred
all_test_data$hima.rank <- hima.rank
all_test_data$hima.pred <- hima.pred

# Generate plot data and extract top N genes
set.seed(888)
plot_dat <- gen_plot_dat(rank_data = all_test_data, rank_column = c(28,29,31,33), nsim = 100)
gene_top <- plot_dat$gene_top
sim_rank <- plot_dat$sim_rank

top_genenm <- topn_gene_name(rank_data = all_test_data, rank_column = c(28,29,31,33), 
                             methodnm = c("CNV-MOMA", "OncodriveCIS", "iGC", "CNAmet"), 
                             gene_column = 3, topn = 100)

# Calculate Evaluation Metrics
set.seed(888)
predictions_list <- list(
  "CNV-MOMA" = all_test_data$hima.score,
  "CNAmet" = all_test_data$cnamet.CW, 
  "iGC" = -all_test_data$igc.p_value, 
  "OncodriveCIS" = -all_test_data$oncodrivecis.Z.COMBINED, 
  "Random" = runif(dim(all_test_data)[1])
)

model_names <- names(predictions_list)
n_values <- seq(50, 500, by = 50)

recall_top <- calculate_multiple_recalls(all_test_data$CancerGene, predictions_list, n_values, model_names)
precision_top <- calculate_multiple_metrics(all_test_data$CancerGene, predictions_list, n_values, model_names, type = "Precision")
ndcg_top <- calculate_multiple_metrics(all_test_data$CancerGene, predictions_list, n_values, model_names, type = "ndcg")

save(rf_model, cnv_gene, all_test_data, gene_top, sim_rank, top_genenm, recall_top, precision_top, ndcg_top, file = "../res/pancancer/benchmark/plot_cnv_loss_260120.RData") 

# Extract Best Threshold Using Youden's Index
load(file = "../res/pancancer/benchmark/plot_cnv_loss_260120.RData")
prob_predictions <- all_test_data$hima.score
true_labels <- as.factor(all_test_data$CancerGene)
roc_obj <- roc(true_labels, prob_predictions)

best_point <- coords(roc_obj, "best", 
                     ret = c("threshold", "specificity", "sensitivity", "accuracy"))
best_threshold <- best_point$threshold