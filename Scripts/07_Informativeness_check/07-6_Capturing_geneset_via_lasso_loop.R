## ---------------------------
##
## Script name: 12.1.3_Capturing_geneset_via_lasso_loop.R
##
## Purpose of script: 
##
## Author: Hazwan Fikri
##
## Date Created: 2025-05-07
##
## Copyright (c) Hazwan Fikri, 2024
## Email: hazwan.fikri@cancerresearch.my
##
## 
##
## Notes: The max value of lambda of which all the genes are shrunk is taken from previous analysis (lambda = 0.140915679037646).
##   We might also use the value of lambda used to derive MyGESig, obtainable in the first model (lambda_for_MyGESig = 0.0318049466393572)
##
## ---------------------------


# Setting up and initialization -------------------------------------------
# 1. Set working directory
rm(list = ls())    # Clear all variables in the environment
gc()    # Garbage cleaning
setwd("/home/hazwan/R/hazwan.fikri/moml")    # Usually just use base directory for each project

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

# 6. Set the theme for ggplot
#source("../custom_ggplot_theme.R")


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

# 3. Initiate several dataframe to store results
results_df <- data.frame(lambda = numeric(),
                         non_zero_genes = I(list()),
                         non_zero_count = numeric(),
                         non_overlapping_genes = I(list()),
                         non_overlapping_count = numeric(),
                         stringsAsFactors = FALSE)

# 4. Meta variables
lambda_sequence <- seq(lambda_for_MyGESig, 0, by = -0.0000001) 
max_results_length <- 40 # Define a threshold for stopping based on the results length
MyGESig <- get(load("Geneset/LASSO_AIC-cutoff10_Var_retained80.RData"))
seen_genes <- c(MyGESig) # Set of genes already seen

# 5. Loop through lambda values
for (lambda in lambda_sequence) {
  # Fit lasso model with lambda for each loop
  iteration_model <- glmnet(x, y, lambda = lambda, family = "binomial", alpha = 1)
  
  # Extract non-zero coefficients genes
  non_zero_genes <- rownames(coef(iteration_model))[which(coef(iteration_model) != 0)]
  non_zero_genes <- setdiff(non_zero_genes, "(Intercept)")  # Remove intercept
  
  # Calculate the length of non-zero genes
  non_zero_count <- length(non_zero_genes)
  
  # Get non-overlapping genes (genes not in the "seen" set)
  non_overlapping_genes <- setdiff(non_zero_genes, seen_genes)
  non_overlapping_count <- length(non_overlapping_genes)
  
  
  print(paste("Non-overlapping count =", non_overlapping_count))
  # If the number of non-overlapping genes is greater than 70, store results
  if (non_overlapping_count >= 70) {
    # Add to seen genes
    seen_genes <- union(seen_genes, non_zero_genes)
    
    # Store results in the dataframe
    results_df <- rbind(results_df, data.frame(
      lambda = lambda,
      non_zero_genes = I(list(non_zero_genes)),
      non_zero_count = non_zero_count,
      non_overlapping_genes = I(list(non_overlapping_genes)),
      non_overlapping_count = non_overlapping_count
    ))
  }
  
  # If the results dataframe exceeds the row limit, stop the loop
  if (nrow(results_df) > max_results_length) {
    print(paste("Stopping loop at lambda =", lambda))
    break
  }
}

# Since MyGESig is not recorded, rbind it in
new_entry <- data_frame(
  lambda = lambda_for_MyGESig,
  non_zero_genes = I(list(MyGESig)),
  non_zero_count = 77,
  non_overlapping_genes = I(list(MyGESig)),
  non_overlapping_count = 77
)

results_df_final <- rbind(new_entry, results_df) %>%
  rename(non_overlap_genes = non_overlapping_genes)

saveRDS(results_df_final, "12_Informativeness_check/Coefficients_and_lambda_table-LASSO_LOOP-77.rds")
