## ---------------------------
##
## Script name: Visualization_fx
##
## Purpose of script: This file stores the functions necessary to visualize MOML results
##
## Author: Hazwan Fikri
##
## Date Created: 2024-12-12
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
#rm(list = ls())    # Clear all variables in the environment
#gc()    # Garbage cleaning
#setwd()    # Usually just use base directory for each project

# 2. Set preferrables
options(scipen = 6, digits = 4) # view outputs in non-scientific notation

# 3. Load packages
library(ggplot2)
library(colorspace)
library(dplyr)
library(tidyr)
library(tibble)
library(openxlsx)
library(pheatmap)
library(gridExtra)
library(grid)
library(patchwork)
library(caret)

# 4. Load functions into memory
# source("functions/summarise_data.R") 

# 5. Define configurables (hard-coded variables)


# FX #1 PLOTTING ROC CURVES FOR ALL MODEL --------------------------------
generate_combined_roc_plot <- function(df_name,list_of_cohort,list_of_subtype,path_to_output){
  # Define plot settings
  model_pallette <- c("LR" = "#ACA4E2", # run rainbow_hcl(4) from colorspace
                      "RF" = "#39BEB1",
                      "SVM" = "#ABB065",
                      "ALL" = "#E495A5")
  
  model_lines <- c("LR" = 0.6, "RF" = 0.6, "SVM" = 0.6, "ALL" = 1)
  model_line_style <- c("LR" = "dashed", "RF" = "dashed", "SVM" = "dashed", "ALL" = "solid")
  
  for (specified_subtype in list_of_subtype){
    # Initiate a list to store data subset from every cohort
    list_of_tables <- list()
    list_of_plots <- list()
    
    for (specified_cohort in list_of_cohort){
      # Subset for each cohort (and the specified gene set)
      cohort_subset_roc_df <- subset(df_name, Cohort == specified_cohort &
                                       Test_dataset == specified_cohort &
                                       Subtype == specified_subtype &
                                       Dataset == "LASSO_AICc_FULL")[ ,c("VAL_sen","VAL_spec","Model")]
      cohort_subset_roc_df$Model <- factor(cohort_subset_roc_df$Model, levels = c("LR", "RF", "SVM", "ALL"))
      list_of_tables[[specified_cohort]] <- cohort_subset_roc_df
      
      # Generate the plot and store it in the list
      plot <- ggplot(cohort_subset_roc_df, aes(x = 1 - VAL_spec, y = VAL_sen, color = Model)) +
        geom_line() +
        scale_color_manual(values = model_pallette) +  # Custom colors
        labs(
          title = specified_cohort,
          subtitle = "",
          x = "1 - Specificity",
          y = "Sensitivity",
          color = "Algorithm"
        ) +
        theme(
          plot.subtitle = element_text(size = 4),
          legend.background = element_blank(),  # Solid white background with a black border
          legend.key = element_blank(),
          legend.position = "bottom",
        )
      
      png(paste0(path_to_output,specified_cohort,"-INDIVIDUAL_ROC_plot-",specified_subtype,".png"),
          width = (square_plot$width/3), height = (square_plot$height/2.7), res = square_plot$res, units = "in")
      print(plot)
      dev.off()
      
      list_of_plots[[specified_cohort]] <- plot
    }
    
    # Combine all plots using patchwork
    combined_plot <- wrap_plots(list_of_plots) +
      plot_layout(guides = "collect") &
      plot_annotation(title = NULL,
                      theme = theme(legend.position =  "bottom", 
                                    plot.title = element_text(size = 14, hjust = 0.5, face = "bold")))
    
    # Save the combined plot
    png(paste0(path_to_output,"COMBINED_ROC_plot-",specified_subtype,".png"),
        width = (rectangular_plot$width-2), height = (rectangular_plot$height-10), res = rectangular_plot$res, units = "in")
    print(combined_plot)
    dev.off()
  }
}

# Implementation example
# # 1. Define subtypes and cohort
# list_of_subtype = c("ERPos", "Early_ERPos", "ERNeg", "Early_ERNeg", 
#                     "HER2Pos", "Early_HER2Pos", "HRPosHER2Neg", "Early_HRPosHER2Neg", 
#                     "TNBC", "Early_TNBC", "Full_cohort")
# list_of_cohort = c("METABRIC","SCANB","MyBrCa")
# path_to_output  = "Development/Dev_figure/"
# 
# # 2. Load dataset
# roc_df <- read.xlsx("MOML_output/MOML_PREDICT/ROC_METRICS.xlsx", sheet = "AVERAGE_TESTING_ROC")
# 
# # 3. Subset for train and seed
# subset_roc_df <- subset(roc_df, Train_dataset == "MyBrCa70" & Seed == "Average")
# 
# # 4. Generate plot
# generate_roc_plot(subset_roc_df, list_of_cohort, list_of_subtype, path_to_output)



# GET AUC AND OTHER PERFORMANCE METRICS -----------------------------------
get_all_performance_metrics <- function(path_sheet_specified, specified_model, gene_signature, algorithm = "ALL"){
  # Internal variables (they are not available in every dataset and that is okay)
  list_of_cohort <- c("METABRIC","SCANB","MyBrCa","MyBrCa5Year")
  list_of_cohort_test <- c("METABRIC","SCANB","MyBrCa","MyBrCa5Year",
                           "METABRIC30","SCANB30","MyBrCa30", "Ind_MyBrCa30")
  list_of_cohort_train <- c("METABRIC70","SCANB70","MyBrCa70")
  
  # Read excel files from the path given
  auc_sheet_specified <- read.xlsx(path_sheet_specified, sheet = "ALL_AUC")[ ,c(1:6, 13:17)] # 13:17 is the position for testing auc
  pval_sheet_specified <- read.xlsx(path_sheet_specified, sheet = "ALL_wilcoxpVal")[ ,c(1:6, 13:17)] # 13:17 is the position for testing pval
  ci_sheet_specified <- read.xlsx(path_sheet_specified, sheet = "ALL_CI")[ ,c(1:7, 10:11)] # 10:11 is the position for testing ci
  threshold_sheet_specified <- read.xlsx(path_sheet_specified, sheet = "Classification_thres")[ ,c(1:6, 13:17)] # 13:17 is the position for overall threshold
  classProb_sheet_specified <- read.xlsx(path_sheet_specified, sheet = "TESTING_ClassProb")
  
  # Initiate empty dataframe to store results
  result_lists <- list()
  auc_table_all <- data.frame()
  pval_table_all <- data.frame()
  ci_table_all <- data.frame()
  performance_table_all <- data.frame()
  
  for (cohort in list_of_cohort){
    for (cohort_test in list_of_cohort_test){
      for (cohort_train in list_of_cohort_train){
        
        ## Extracting AUCs from a single iteration
        threshold_table_cohort <- threshold_sheet_specified %>%
          filter(Train_dataset == cohort_train & Test_dataset == cohort_test &
                   Cohort == cohort & Model == algorithm & Dataset == gene_signature)
        
        auc_table_cohort <- auc_sheet_specified %>% 
          filter(Train_dataset == cohort_train & Test_dataset == cohort_test &
                   Cohort == cohort & Model == algorithm & Dataset == gene_signature)
        
        auc_columns <- auc_table_cohort[, 7:11]
        
        
        ## Calculate median AUC
        median_auc <- apply(auc_columns, 1, median, na.rm = TRUE)  # Apply median along rows
        
        
        ## Identify the set with the median AUC
        median_auc_col_index <- apply(auc_columns, 1, function(x) which.min(abs(x - median_auc)))
        
        auc_table_cohort$MedianAUC <- median_auc
        auc_table_cohort$MedianSetID <- median_auc_col_index
        auc_table_cohort$threshold <- threshold_table_cohort[,6 + median_auc_col_index]
        
        auc_table_all <- rbind(auc_table_all, auc_table_cohort)
        
        
        ## Extract CIs of the corresponding set
        ci_table_cohort <- ci_sheet_specified %>%
          filter(Train_dataset == cohort_train & Test_dataset == cohort_test &
                   Cohort == cohort & Model == algorithm & Dataset == gene_signature) %>%
          filter(Seed == median_auc_col_index) # Get only median seed
        
        ci_table_cohort <- ci_table_cohort[ , c(1:6,8:9)]
        
        ci_table_all <- rbind(ci_table_all, ci_table_cohort)
        
        
        ## Extract p-values of the corresponding set
        pval_table_cohort <- pval_sheet_specified %>% 
          filter(Train_dataset == cohort_train & Test_dataset == cohort_test &
                   Cohort == cohort & Model == algorithm & Dataset == gene_signature)
        
        pval_table_cohort$MedianAUC_pval <- pval_table_cohort[, 6 + median_auc_col_index] # 6 column before pval column
        
        pval_table_all <- rbind(pval_table_all, pval_table_cohort)
        
        
        ###### CALCULATE OTHER PERFORMANCE METRICS
        ## Extract threshold for a single iteration
        classification_threshold <- auc_table_cohort$threshold
        
        ## Only proceed if threshold exists and has one value
        if (length(classification_threshold) == 1 && !is.na(classification_threshold)) {          
          ## Constructing confusion matrix
          result_df <- classProb_sheet_specified %>% 
            filter(Train_dataset == cohort_train & Test_dataset == cohort_test &
                     Cohort == cohort & Dataset == gene_signature) %>%
            filter(Seed == median_auc_col_index) %>% # this is important
            mutate(Avg_ALL = factor(ifelse(Avg_ALL > classification_threshold, 1, 0), levels = c(1,0)),
                   Actual_Prognosis = factor(ifelse(Actual_Prognosis == "Good_Prognosis", 1, 0), levels = c(1,0)))
          metric <- confusionMatrix(result_df$Avg_ALL, result_df$Actual_Prognosis)
          
          performance_table_cohort <- data.frame(
            AUC = auc_table_cohort$MedianAUC,
            Accuracy = metric$overall[["Accuracy"]],
            Kappa = metric$overall[["Kappa"]],
            Sensitivity = metric$byClass[["Sensitivity"]],
            Specificity = metric$byClass[["Specificity"]],
            Precision = metric$byClass[["Pos Pred Value"]],
            F1_Score = metric$byClass[["F1"]],
            Balanced_Accuracy = metric$byClass[["Balanced Accuracy"]],
            Train_dataset = cohort_train,
            Test_dataset = cohort_test,
            Cohort = cohort,
            Dataset = gene_signature
          )
          
          performance_table_all <- rbind(performance_table_all, performance_table_cohort)
          
        } else {
          message("Skipping ", cohort_train, " vs ", cohort_test, " for ", cohort, " — no run.")
        }
      }
    }
  }
  
  
  # Finalize AUC tables as "Detailed_result"
  auc_table_all <- merge(auc_table_all, pval_table_all)
  auc_table_all <- merge(auc_table_all, ci_table_all)
  auc_table_all$Feature <- specified_model
  
  result_lists[["Detailed"]] <- auc_table_all
  
  # Finalize performance table as "Simplified_table"
  performance_table_all$Feature <- specified_model
  result_lists[["Simplified"]] <- performance_table_all
  
  return(result_lists)
}