## ---------------------------
##
## Script name: 12.0_BASE_PCA-noVisualization.R
##
## Purpose of script: Perform ONLY principal component analysis and NO VIZUALIZATION.
## also retain top 30 genes from PCs that contribute to 80% of variance
##
## Author: Hazwan Fikri
##
## Date Created: 2025-08-11
##
## Copyright (c) Hazwan Fikri, 2025
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes: 
##
##
## 
##
## ---------------------------


# Setting up and initialization -------------------------------------------
# 1. Set working directory
#rm(list = ls())    # Clear all variables in the environment
#gc()    # Garbage cleaning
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

# 5. Define configurables (hard-coded variables)
set.seed(123)

# 6. Set the theme for ggplot
source("../custom_ggplot_theme.R")


# Initialize variables----------------------------------------------------

# Perform Principal Component Analysis ------------------------------------
# 1. Read and prepare input tables (voomed counts and prognosis dataset)
voomed_ct <- read.csv("Subsetting_study_cohort/MyBrCa_subset/Full_cohort/Voomed_subset_cleaned_counts-cutoff=10.csv", row.names = 1)
voomed_mat <- as.matrix(t(voomed_ct))

metadata_file <- read.xlsx("MyBrCa_Prognosis_dataset_per_subtype-cutoff=10.xlsx", sheet = "Full_cohort")
metadata_file <- metadata_file[match(colnames(voomed_ct),metadata_file$New_ID),]
metadata <- metadata_file[ ,c("New_ID","Batch","Prognostic")]

# 2. Create PCA object
my_pca <- prcomp(voomed_mat)


# Identifying elbow point to determine PC to include ----------------------
# 1. Calculate the fraction of variance explained by each PCs
pc_eigenvalues <- my_pca$sdev^2
pc_eigenvalues <- tibble(PC = factor(1:length(pc_eigenvalues)), 
                         variance = pc_eigenvalues) %>% 
  mutate(pct = variance/sum(variance)*100) %>%   # add a new column with the percent variance
  mutate(pct_cum = cumsum(pct))  # add another column with the cumulative variance explained

# 2. Compute PCA scores
pc_scores <- my_pca$x # scores is stored as x
pc_scores <- pc_scores %>% 
  as_tibble(rownames = "New_ID")  # convert to a tibble retaining the sample names as a new column
pc_scores <- merge(pc_scores, metadata, by = "New_ID")


# Retain top 30 genes in specified PC -------------------------------------
# 1. Select top loading genes
pc_loadings <- my_pca$rotation # loading is stored as rotation

pc_loadings <- pc_loadings %>% # Convert into tibbles for visualization
  as_tibble(rownames = "gene")

pc_eigenvalues # Getting the list of PC according to my level of retention

# 3. Identify PCs that contribute to 80% of variance
PC_list_tertiary <- as.character(pc_eigenvalues$PC[pc_eigenvalues$pct_cum<=80])

PC_list <- paste0("PC", PC_list_tertiary)

# Select the loading from only the PCs that we want to retain
selected_pc_loadings <- pc_loadings %>% 
  dplyr::select(gene, all_of(PC_list))
  
long_format_loadings <- selected_pc_loadings %>%
  pivot_longer(matches("PC"), names_to = "PC", values_to = "loading")

arranged_loadings <- long_format_loadings %>%
  group_by(PC) %>% 
  arrange(desc(abs(loading)))
  
top_genes_per_pc <- arranged_loadings %>%
  slice_head(n = 30)

unique_top_genes <- top_genes_per_pc %>%
  pull(gene) %>%
  unique()


# Checking if this script output the same data as the original.... --------
# Output from 9_Featrie_selection/9.1_PCA_and_noise_reduction
#Group: Var_elbowpoint - retained genes: 362 
#Group: Var_retained100 - retained genes: 1548 
#Group: Var_retained80 - retained genes: 995 
#Group: Var_retained90 - retained genes: 1200 
#Group: Not_elbow - retained genes: 1445 

# output from this script: length(unique_top_genes) = 995


# Subset expression matrix based on selected genes in prep for LAS --------
voomed_ct_forlasso <- voomed_ct[unique_top_genes, ]
