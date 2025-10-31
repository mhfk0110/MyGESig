## ---------------------------
##
## Script name: 17-Validating_Asian_models.R
##
## Purpose of script: To check if the prognostic signature genes found in specified Asian model is present in our dataset
##
## Author: Hazwan Fikri
##
## Date Created: 2025-08-21
##
## Copyright (c) Hazwan Fikri, 2024
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes: GenesWell Clinical = pN status (nodes) and tumor size
##   
##
## ---------------------------

# Setting up and initialization -------------------------------------------
# 1. Set working directory
rm(list = ls())    # Clear all variables in the environment
gc()    # Garbage cleaning
#setwd()    # Usually just use base directory for each project

# 2. Set preferrables
options(scipen = 6, digits = 4) # view outputs in non-scientific notation

# 3. Load packages
library(dplyr)
library(tidyr)
library(pROC)

# 4. Load functions or ggplot themes into memory
# source("../custom_ggplot_theme.R")
# source("functions/summarise_data.R") 

# 5. Define configurables (hard-coded variables)
GenesWellBCT <- c("UBE2C","TOP2A","RRM2","FOXM1","MKI67","BTN3A2")
Chengetal20216 <- c("TRPV6","DDX39","BUB1B","CCR1","STIL","BLM","C16ORF7","PIM1","TPX2",
                    "PTI1","TCF3","CCNB1","DTX2","ENSA","RCHY1","NFATC2IP","OBSL1","MMP15")



# Check if this genes are present in out dataset --------------------------
# 1. Check with our count table
background_genes <- read.xlsx("Analysis_results/LIMMA_DEG_all_subtypes.xlsx", sheet = "Full_cohort")$Gene_id
GenesWellBCT %in% background_genes # PRESENT
Chengetal20216 %in% background_genes # 3 genes absent

# 2. Check with our MyGESig
load("Geneset/LASSO_AIC-cutoff10_Var_retained80.RData")
GenesWellBCT %in% geneset_AICc # NOT PRESENT (in fact not present in any other version of MyGESig)
Chengetal20216 %in% geneset_AICc # NONE

# 3. Save into RData
save(GenesWellBCT, file = "Geneset/GenesWellBCT.RData")
save(Chengetal20216, file = "Geneset/Chengetal20216.RData")



# Cheng et al 2016 model --------------------------------------------------
# 0. Lets declutter first
rm(list = ls())

# 0. Define the 18-gene coefficients
coefs_cheng <- c(
  TRPV6 = 4, DDX39 = 3, BUB1B = 8, CCR1 = 1, STIL = 1,
  BLM = 3, C16ORF7 = 11, PIM1 = 4, TPX2 = 1,
  PTI1 = 2, TCF3 = 2, CCNB1 = 1, DTX2 = 1,
  ENSA = 2, RCHY1 = 5, NFATC2IP = 4, OBSL1 = 1, MMP15 = 2
)

# 1. Load dataset for 
MyBrCa.dataset <- read.csv("14_Addressing_reviewers_comments/Dataset_for_model_validation/MyBrCa_Prognosis_ML_data_Chengetal20216.csv",
                           row.names = 1)

#Keep only genes present in your dataset
genes_present <- intersect(names(coefs_cheng), colnames(MyBrCa.dataset))
coefs_cheng <- coefs_cheng[genes_present]

# Prepare MyBrCa dataset by log transforming and Z-scaling
MyBrCa.dataset[, genes_present] <- log2(MyBrCa.dataset[, genes_present] + 1)
MyBrCa.dataset[, genes_present] <- scale(MyBrCa.dataset[, genes_present])

# Calculate the score for each patient (row)
Chen18gene_score <- rowSums(MyBrCa.dataset[, genes_present] * rep(coefs_cheng, each = nrow(MyBrCa.dataset)))
Chen18gene_score <- as.numeric(as.matrix(MyBrCa.dataset[, genes_present]) %*% coefs_cheng)

# Add the score to the dataset
MyBrCa.dataset$Chen18gene_score <- Chen18gene_score
MyBrCa.dataset$RiskGroup <- ifelse(MyBrCa.dataset$Chen18gene_score >= 44, "High", "Low")

# 2. Calculate discriminative performance
# Convert to 0 = Good, 1 = Bad for ROC
truth <- ifelse(MyBrCa.dataset$ML.Class == "Bad_Prognosis", 1, 0)

# Predictor: 18-gene score
predictor <- MyBrCa.dataset$Chen18gene_score

# Compute ROC
roc_obj <- roc(truth, predictor)

# Plot ROC curve
plot(roc_obj, col = "blue", lwd = 2, main = "ROC Curve for 18-gene Score")

# Calculate AUC
auc_value <- auc(roc_obj)
auc_value # 0.57 before normalization



# GenesWell BCT -----------------------------------------------------------
# 0. Lets declutter first
rm(list = ls())

# 0. Define the 6-gene coefficients
coefs_geneswell <- c(
  UBE2C = 0.63, TOP2A = 0.32, RRM2 = 0.13,
  FOXM1 = 0.02, MKI67 = 0.04, BTN3A2 = -0.42, 
  Size.cm = 0.89, Regional.node.positive.1 = 1.22
)



