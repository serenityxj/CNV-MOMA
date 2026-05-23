# ==============================================================================
# Pan-Cancer Random Forest Model Application
# This script applies the trained Random Forest (RF) models to the complete 
# pan-cancer datasets (combining training and testing sets) to calculate 
# and rank scores for both Copy Number Variation (CNV) gains and losses.
# ==============================================================================

# ------------------------------------------------------------------------------
# Section 1: Calculate Scores and Ranks for CNV Gains
# ------------------------------------------------------------------------------

# Load the training/testing splits and the trained RF model for CNV gains
load(file = "../res/pancancer/benchmark/train_test_cnv_gain_260112.RData")
load(file = "../res/pancancer/benchmark/plot_cnv_gain_260120.RData")

# Combine the training and testing datasets to apply the model globally
all_res <- rbind(train_data, test_data)

# Apply the RF model to calculate probabilities and rank the genes
gain_rank <- rf_gene_rank(rf_model = rf_model, test_data = all_res, cancer_gene = cnv_gene)

# Extract row names as a new column for HGNC gene symbols
gain_rank$hgnc_symbol <- rownames(gain_rank)


# ------------------------------------------------------------------------------
# Section 2: Calculate Scores and Ranks for CNV Losses
# ------------------------------------------------------------------------------

# Load the training/testing splits and the trained RF model for CNV losses
load(file = "../res/pancancer/benchmark/train_test_cnv_loss_260112.RData")
load(file = "../res/pancancer/benchmark/plot_cnv_loss_260120.RData")

# Combine the training and testing datasets to apply the model globally
all_res <- rbind(train_data, test_data)

# Apply the RF model to calculate probabilities and rank the genes
loss_rank <- rf_gene_rank(rf_model = rf_model, test_data = all_res, cancer_gene = cnv_gene)

# Extract row names as a new column for HGNC gene symbols
loss_rank$hgnc_symbol <- rownames(loss_rank)


# ------------------------------------------------------------------------------
# Section 3: Export Final Results
# ------------------------------------------------------------------------------

# Save the generated gain and loss rankings for downstream analysis
save(gain_rank, loss_rank, file = "../res/pancancer/downstream/rank/pan_rank.RData")