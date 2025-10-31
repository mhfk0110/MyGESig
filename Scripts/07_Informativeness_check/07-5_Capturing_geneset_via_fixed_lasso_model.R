## ---------------------------
##
## Script name: 12.1.2_Capturing_geneset_via_fixed_lasso_model.R
##
## Purpose of script: Proper gene set will be derived by eliminating the overlapping genes to get unique, non-overlapping genesets
##
## Author: Hazwan Fikri
##
## Date Created: 2025-05-05
##
## Copyright (c) Hazwan Fikri, 2024
## Email: hazwan.fikri@cancerresearch.my
##
## 
##
## Notes: The max value of lambda of which all the genes are shrunk is taken from previous analysis (lambda = 0.140915679037646).
##   We might also use the value of lambda used to derive MyGESig, which was identified using corrected AIC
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
library(glmnet)
library(dplyr)
library(tidyr)
library(Matrix)
library(ggplot2)
library(RColorBrewer)
library(reshape2)
library(openxlsx)
library(scales)

# 4. Load functions into memory
# source("functions/summarise_data.R") 

# 5. Define configurables (hard-coded variables)
lambda_for_MyGESig = get(load("9_Feature_selection/lambdaVal_AICc.RData"))
set.seed(123)

# 6. Set the theme for ggplot
source("../custom_ggplot_theme.R")


# Perform Principal Component Analysis ------------------------------------
source("12_Informativeness_check/12.0_BASE_PCA-noVisualization.R")

# Lasso penalized regression ----------------------------------------------
# 1. Check if table columns remain in the same order then transpose
all(colnames(voomed_ct_forlasso) == metadata$New_ID)
voomed_ct_forlasso <- as.data.frame(t(voomed_ct_forlasso))
all(rownames(voomed_ct_forlasso) == metadata$New_ID)

# 2. Setting up data model for lasso regression
voomed_ct_forlasso$New_ID <- rownames(voomed_ct_forlasso)
data_model <- merge(voomed_ct_forlasso, metadata, by = "New_ID", type = 'left' , match='all')
predictors <- colnames(data_model)[!colnames(data_model) %in% c("New_ID", "Prognostic", "Batch")]

y <- ifelse(data_model$Prognostic == "Good", 1, 0) # y needs to be binary
y <- as.factor(y)
x <- data.matrix(data_model[, predictors])

# 3. Lasso regression
set.seed(505)
first_model <- glmnet(x, y, nlambda = 100 , family = "binomial", alpha = 1) # 100 lambda values was tested


# Use lambda derived from first model to re-do lasso ----------------------
# 1. Lets use 100k lambda from [lambda_for_MyGESig, 1e-15], so we have a large dataset to work on
# We use 1e-15 because we can't use log(0), and we use exp and log to ensure better spread of values 
custom_lambda <- exp(seq(log(lambda_for_MyGESig), log(1e-15), length.out = 100000))

# 2. Perform LASSO regression using random lambda (within the 100 lambda tested but diff points)
first_model_custom <- glmnet(x, y, lambda = custom_lambda, family = "binomial", alpha = 1)
coef_matrix <- as.matrix(coef(first_model_custom)) # coefficient of every genes for thr 100 iterations tried
lambda_seq <- first_model_custom$lambda


# Extracting non-overlapping list of genes from LASSO models --------------
# 1. Organize results into dataframe to subsequently identify non-zero coefficient genes and their lambda
coef_df <- as.data.frame(t(coef_matrix))
coef_df$lambda <- lambda_seq  # Add lambda column
coef_df <- coef_df[ ,-1] # remove(Intercept)
coef_df <- coef_df[, c(ncol(coef_df), 1:(ncol(coef_df)-1))] # Rearrange columns to show lambda first

#non_zero_df <- coef_df[rowSums(coef_df[, -1] != 0) > 0, ] # Remove rows where all coefficients (excluding lambda) are zero
non_zero_counts <- rowSums(coef_df[, -1] != 0) # Calculate number of non-zero coefficients at each lambda
gene_names <- colnames(coef_df)[-1] # Get gene names (excluding lambda)

coef_df$non_zero_genes <- apply(coef_df[, -1, drop = FALSE], 1, function(row) {
  gene_names[row != 0]
})
coef_df$non_zero <- non_zero_counts


# Keep only lambda, non_zero, and non_zero_genes column to save memory
minimal_df <- coef_df[, c("lambda", "non_zero", "non_zero_genes")]

# Subset rows with at least 20% more non-zero genes than previously kept ones
minimal_df <- minimal_df[order(minimal_df$non_zero), ] # Start by sorting by non_zero by descending order

# Initialize the filtered list with the first row (MyGESig's row)
filtered_df <- minimal_df[1, ]
last_count <- minimal_df$non_zero[1]

# Loop through the rest of the rows and keep those with >= 1.2x more non-zero genes
for (i in 2:nrow(minimal_df)) {
  current_count <- minimal_df$non_zero[i]
  if (current_count >= 1.2 * last_count) {
    filtered_df <- rbind(filtered_df, minimal_df[i, ])
    last_count <- current_count
  }
}

# Replace minimal_df with filtered_df from now on
minimal_df <- filtered_df


# Create new column for number of non-overlapping (new) genes
seen_genes <- character()
non_overlap_counts <- integer(nrow(minimal_df))
non_overlap_genes <- vector("list", length = nrow(minimal_df))

for (i in 1:nrow(minimal_df)) {
  current_genes <- minimal_df$non_zero_genes[[i]]
  new_genes <- setdiff(current_genes, seen_genes)
  
  non_overlap_counts[i] <- length(new_genes)
  non_overlap_genes[[i]] <- new_genes
  
  seen_genes <- union(seen_genes, current_genes)
}

# Add these as columns
minimal_df$non_overlap_count <- non_overlap_counts
minimal_df$non_overlap_genes <- non_overlap_genes


# Check if the first row is really MyGESig
MyGESig <- minimal_df[1, -1]
MyGESig <-  MyGESig$non_zero_genes$s0
real_MyGESig <- get(load("Geneset/LASSO_AIC-cutoff10_Var_retained80.RData"))
setdiff(MyGESig, real_MyGESig) # okay we're good
stopifnot(all(MyGESig %in% real_MyGESig)) # okay we're good
rm(real_MyGESig)
rm(MyGESig)

# Now we have MyGESig + 13 gene list of respectable size to be tested
# Save this gene list in a RDS files
saveRDS(minimal_df, "12_Informativeness_check/Coefficients_and_lambda_table-FIXED-LASSO.rds")

