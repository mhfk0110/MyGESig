## ---------------------------
##
## Script name: 12-Summarizing_performance.R
##
## Purpose of script: Visualizing AUCs, ROCs and assessing bias
##
## Author: Hazwan Fikri
##
## Date Created: 2025-08-09
##
## Copyright (c) Hazwan Fikri, 2024
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes: NA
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
library(openxlsx)
library(gridExtra)
library(grid)
library(cowplot)

# 4. Load functions into memory
source("Scripts/Utils/Summarizing_results.R")       # loads up all the packages we need

# 5. Define configurables (hard-coded variables)
result_dir <- list(MyGESig = "Results/ML_predictions/MyGESig/", # List defining the location of results
                   SANITY = "Results/ML_predictions/Sanity_test/",
                   ODX = "Results/ML_predictions/ODX/",
                   PAM50 = "Results/ML_predictions/PAM50/",
                   MAMMA = "Results/ML_predictions/MAMMAPRINT/",
                   GenesWellBCT = "Results/ML_predictions/EASTERN/",
                   Chengetal20216 = "Results/ML_predictions/EASTERN/")

feature_combination <- list("GE+Clin" = "", # List to define the prefixed to use for each feature
                            "GE" = "-RNAOnly",
                            "Clin" = "-Clinical")

# Defining all the candidate signatures for MyGESig
dataset_files <- list.files("Data/Geneset", pattern = "\\.RData$", full.names = FALSE)
dataset_options <- dataset_files[grep("LASSO_AICc-cutoff10", dataset_files)]
dataset_options <- sub("\\.RData$", "", dataset_options)

# 6. Set the theme for ggplot
source("../custom_ggplot_theme.R")




# Summarize results for MyGESig and candidates ----------------------------
# Initate dataframe to store results
mygesig_result_df <- data.frame()
mygesig_result_df_simple <- data.frame()

# For every specified directory, extract result for all trained feature combo
for (candidate_signature in dataset_options){
  for (feature in seq(feature_combination)){
    ## Defining required variables
    feature_combo = names(feature_combination)[feature]
    path_to_sheet <- paste0(result_dir[1], "MAIN_RESULTS-minusLR",
                            feature_combination[feature], "-LASSO_AICc-cutoff10_Var_retained90.xlsx")
    
    ## Identify median AUCs and summarize AUC table
    mygesig_result_df_indiv <- get_all_performance_metrics(path_to_sheet, feature_combo, candidate_signature)$Detailed
    mygesig_result_df <- bind_rows(mygesig_result_df, mygesig_result_df_indiv)
    
    ## Get simplified performance table
    mygesig_result_df_simple_indiv <- get_all_performance_metrics(path_to_sheet, feature_combo, candidate_signature)$Simplified
    mygesig_result_df_simple <- bind_rows(mygesig_result_df_simple, mygesig_result_df_simple_indiv)
    
  }
}

# Summarizing results for established signatures --------------------------
# Initate dataframe to store results
est_result_df <- data.frame()
est_result_df_simple <- data.frame()

# For every specified directory, extract result for all trained feature combo
for (established_signature in names(result_dir)[(3:5)]){
  for (feature in seq(feature_combination)){
    feature_combo = names(feature_combination)[feature]
    path_to_sheet = paste0(result_dir[established_signature], "MAIN_RESULTS-minusLR",
                            feature_combination[feature], "-", established_signature, ".xlsx")
    
    ## Identify median AUCs and summarize AUC table
    est_result_df_indiv <- get_all_performance_metrics(path_to_sheet, feature_combo, established_signature)$Detailed
    est_result_df <- bind_rows(est_result_df, est_result_df_indiv)
    
    ## Get simplified performance table
    est_result_df_simple_indiv <- get_all_performance_metrics(path_to_sheet, feature_combo, established_signature)$Simplified
    est_result_df_simple <- bind_rows(est_result_df_simple, est_result_df_simple_indiv)
    
  }
}


# Summarizing results for eastern signatures --------------------------
# Initate dataframe to store results
east_result_df <- data.frame()
east_result_df_simple <- data.frame()

# For every specified directory, extract result for all trained feature combo
for (eastern_signature in names(result_dir)[-(1:5)]){
  for (feature in (seq(feature_combination)[-3])){
    feature_combo = names(feature_combination)[feature]
    path_to_sheet = paste0("MOML_output/MOML/EASTERN/MAIN_RESULTS-minusLR",
                           feature_combination[feature], "-GenesWellBCT.xlsx")
    
    ## Identify median AUCs and summarize AUC table
    east_result_df_indiv <- get_all_performance_metrics(path_to_sheet, feature_combo, eastern_signature)$Detailed
    east_result_df <- bind_rows(east_result_df, east_result_df_indiv)
    
    ## Get simplified performance table
    east_result_df_simple_indiv <- get_all_performance_metrics(path_to_sheet, feature_combo, eastern_signature)$Simplified
    east_result_df_simple <- bind_rows(east_result_df_simple, east_result_df_simple_indiv)
    
  }
}


# Summarizing results for SANITY check ------------------------------------
# Initate dataframe to store results
sanity_result_df <- data.frame()
sanity_result_df_simple <- data.frame()

# For every specified directory, extract result for all trained feature combo
for (candidate_signature in dataset_options){
  for (feature in seq(feature_combination)){
    feature_combo = names(feature_combination)[feature]
    path_to_sheet = paste0(result_dir[2], "MAIN_RESULTS-minusLR",
                           feature_combination[feature], "-LASSO_AICc-cutoff10_Var_retained90.xlsx")
    
    ## Identify median AUCs and summarize AUC table
    sanity_result_df_indiv <- get_all_performance_metrics(path_to_sheet, feature_combo, candidate_signature)$Detailed
    sanity_result_df <- bind_rows(sanity_result_df, sanity_result_df_indiv)
    
    ## Get simplified performance table
    sanity_result_df_simple_indiv <- get_all_performance_metrics(path_to_sheet, feature_combo, candidate_signature)$Simplified
    sanity_result_df_simple <- bind_rows(sanity_result_df_simple, sanity_result_df_simple_indiv)
    
  }
}

# Summarizing MyGESig results for every algorithms --------------------------
# Initate dataframe to store results
algorithm_result_df <- data.frame()
algorithm_result_df_simple <- data.frame()

for (candidate_signature in dataset_options){
  for (specified_algorithm in c("ALL","RF","SVM")){
    feature_combo = "GE+Clin"
    path_to_sheet = paste0(result_dir[1], "MAIN_RESULTS-minusLR",
                           feature_combination[1], "-LASSO_AICc-cutoff10_Var_retained90.xlsx")
    
    ## Identify median AUCs and summarize AUC table
    algorithm_result_df_indiv <- get_all_performance_metrics(path_to_sheet, feature_combo, candidate_signature, algorithm = specified_algorithm)$Detailed
    algorithm_result_df <- bind_rows(algorithm_result_df, algorithm_result_df_indiv)
    
    ## Get simplified performance table
    algorithm_result_df_simple_indiv <- get_all_performance_metrics(path_to_sheet, feature_combo, candidate_signature)$Simplified
    algorithm_result_df_simple_indiv$Algorithm <- specified_algorithm
    algorithm_result_df_simple <- bind_rows(algorithm_result_df_simple, algorithm_result_df_simple_indiv)
  }
}



# Summarizing results for independent validation dataset ------------------
# Initate dataframe to store results
IND_mygesig_result_df <- data.frame()
IND_mygesig_result_df_simple <- data.frame()

# For every specified directory, extract result for all trained feature combo
for (candidate_signature in dataset_options){
  for (feature in seq(feature_combination)){
    ## Defining required variables
    feature_combo = names(feature_combination)[feature]
    
    ## Initiate a temporary dataset to store results 
    IND_mygesig_result_df_indiv <- data.frame()
    
    for (seed in seq(1:5)){
      ## Defining required variables
      path_to_sheet <- paste0("MOML_output/MOML/INDEPENDENT_DATASET/MyBrCa/Dataset_Seed_", seed,"-MAIN_RESULTS-minusLR",
                              feature_combination[feature], ".xlsx")
      
      ## Identify median AUCs and summarize AUC table
      IND_mygesig_result_df_perSet <- get_all_performance_metrics(path_to_sheet, feature_combo, candidate_signature)$Detailed
      IND_mygesig_result_df_perSet <- IND_mygesig_result_df_perSet %>% filter(Test_dataset == "Ind_MyBrCa30")
      IND_mygesig_result_df_perSet$Set <- seed
      IND_mygesig_result_df_indiv <- bind_rows(IND_mygesig_result_df_indiv, IND_mygesig_result_df_perSet)
    }
    
    ## Find which seed(s) has AUC closest to the median
    median_auc_value <- median(IND_mygesig_result_df_indiv$MedianAUC, na.rm = TRUE)
    set_with_median_auc <- IND_mygesig_result_df_indiv %>%
      mutate(diff = abs(MedianAUC - median_auc_value)) %>%  # difference from median
      arrange(diff) %>%                                     # sort by smallest difference
      slice(1) %>%                                         # take the first row
      pull(Set)                                            # get the Set value
    
    
    ## Subset the AUC table to only include only from the iteration with median performance
    IND_mygesig_result_df_indiv <- IND_mygesig_result_df_indiv %>% filter(Set == set_with_median_auc & Test_dataset == "Ind_MyBrCa30")
    
    ## Get simplified performance table
    new_path_to_sheet <- paste0("MOML_output/MOML/INDEPENDENT_DATASET/MyBrCa/Dataset_Seed_", set_with_median_auc,"-MAIN_RESULTS-minusLR",
                                feature_combination[feature], ".xlsx")
    
    IND_mygesig_result_df_simple_indiv <- get_all_performance_metrics(new_path_to_sheet, feature_combo, candidate_signature)$Simplified
    IND_mygesig_result_df_simple_indiv <- IND_mygesig_result_df_simple_indiv %>% filter(Test_dataset == "Ind_MyBrCa30")
    
    ## Bind the rows to compile results
    IND_mygesig_result_df <- bind_rows(IND_mygesig_result_df, IND_mygesig_result_df_indiv)
    IND_mygesig_result_df_simple <- bind_rows(IND_mygesig_result_df_simple, IND_mygesig_result_df_simple_indiv)
  }
}



# Saving results into Excel -----------------------------------------------
AUC_metrics_wb <- createWorkbook()
AUC_metrics_simple_wb <- createWorkbook()
AUC_metrics_sheets <- c("LASSO_AICc", "EST_SIG", "SANITY", "ALGO", "IND", "EAST")

AUC_metrics_data <- list(mygesig_result_df, est_result_df, sanity_result_df, algorithm_result_df, IND_mygesig_result_df, east_result_df)
Performance_metrics_data_simplified <- list(mygesig_result_df_simple, est_result_df_simple, 
                                            sanity_result_df_simple, algorithm_result_df_simple, IND_mygesig_result_df_simple, east_result_df_simple)

lapply(seq_along(AUC_metrics_sheets), function(i) {
  addWorksheet(AUC_metrics_wb, AUC_metrics_sheets[i])
  writeData(AUC_metrics_wb, AUC_metrics_sheets[i], AUC_metrics_data[[i]])
})

lapply(seq_along(AUC_metrics_sheets), function(i) {
  addWorksheet(AUC_metrics_simple_wb, AUC_metrics_sheets[i])
  writeData(AUC_metrics_simple_wb, AUC_metrics_sheets[i], Performance_metrics_data_simplified[[i]])
})

# Save the Workbook
saveWorkbook(AUC_metrics_wb, file = "MOML_output/MOML/AUC_PVAL_compiled.xlsx", overwrite = TRUE)
saveWorkbook(AUC_metrics_simple_wb, file = "MOML_output/MOML/Performance_compiled.xlsx", overwrite = TRUE)



# Compile all DETAILED table for easy load when visualizing ---------------
save(mygesig_result_df, 
     file = "11_Assessing_performance_and_prognostoc_value/Objects/MyGESig_candidates.RData")
save(est_result_df, 
     file = "11_Assessing_performance_and_prognostoc_value/Objects/EST.RData")
save(sanity_result_df, 
     file = "11_Assessing_performance_and_prognostoc_value/Objects/SANITY.RData")
save(algorithm_result_df, 
     file = "11_Assessing_performance_and_prognostoc_value/Objects/ALGORITHM.RData")
save(IND_mygesig_result_df, 
     file = "11_Assessing_performance_and_prognostoc_value/Objects/MyGESig_IND.RData")
save(east_result_df, 
     file = "11_Assessing_performance_and_prognostoc_value/Objects/EASTERN.RData")

