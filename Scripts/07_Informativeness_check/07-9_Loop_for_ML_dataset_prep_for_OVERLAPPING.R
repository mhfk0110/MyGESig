## ---------------------------
##
## Script name: 12.2_Loop_for_ML_dataset_prep_for_informativeness_check.R
##
## Purpose of script: Prepare clinical and gene expression dataset of the MyBrCa cohort for machine learning prediction
##
## Author: Mohamad Hazwan Fikri Khairi
##
## Date Created: 2025-05-05
##
## Copyright (c) Hazwan Fikri, 2024
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes: This script takes the gene set from 12.1 and 12.1.1 (good and bad genesets)
## and prepare them for machine learning. Not that they will be overlapping gene sets 
## so they are no good (AKA DON'T USE THIS SCRIPT)
##
## ---------------------------


# Setting up and initialization -------------------------------------------
# 1. Set working directory
rm(list = ls())    # Clear all variables in the environment
gc()    # Garbage cleaning

# 2. Set preferrables
options(scipen = 6, digits = 4)    # view outputs in non-scientific notation

# 3. Load packages
library(dplyr)
library(tidyverse)
library(limma)
library(edgeR)
library(openxlsx)

# 4. Load functions into memory

# 5. Define configurables (hard-coded variables)



# Preparing clinical data and subset study cohort -------------------------
source("12_Informativeness_check/12.0_BASE_Dataset_cleaning.R")

# Loop to start preparing based on different lambdas ----------------------
# 1. LOOP to subset for all cancer subtypes
for (i in seq_along(prognosis_group_simpler)){
  i = 1
  final_df <- prognosis_group_simpler[[i]]   # Set the current prognosis group as final_df
  final_df <- subset(final_df, RNAseq_QC == "PASS") # Select only those who passes QC
  
  cohort_name <- names(prognosis_group_simpler)[i]  # Use the list's names for cohort identification
  
  # Subset count data to include only subject of interest
  study_patient <- final_df$New_ID
  to_keep <- grep(paste(study_patient, collapse="|"), colnames(all_clean_count), value = T)
  subset_clean_count <- all_clean_count[, to_keep]
  dim(subset_clean_count)
  
  # Extract PersonID from the matching column names
  if (cohort_name == "Early_TNBC"){
    PersonID_cut <- sapply(to_keep, function(x) sub("_.*", "", x))  # Remove suffix after '_'
  } else {
    PersonID_cut <- sapply(to_keep, function(x) sub("(_[A-Za-z0-9]*|[A-Za-z]+)$", "", x))
  }
  
  
  metadata <- data.frame(
    New_ID = to_keep,  # Full column name from all_clean_count
    PersonID = PersonID_cut, # Extracted base PersonID
    Prognostic = final_df$Prognostic[match(PersonID_cut, final_df$New_ID)],
    Batch = final_df$Batch[match(PersonID_cut, final_df$New_ID)]
  )
  
  metadata <- metadata[, c("New_ID","Prognostic","Batch")]
  
  ## Voom the expression dataset
  # Assigning factors
  prognosis_factor <- factor(metadata$Prognostic, levels = c("Good","Bad"))
  batch <- factor(metadata$Batch)
  
  
  # this model matrix means there is no term intercept which is not necessary in
  # this sample. Term intercept is the expected mean response when all predictor
  # variables are set to zero.
  if (i == 6){
    design <- model.matrix(~0 + prognosis_factor) # in dataset where subset is unclassified, they are all from batch 1
  } else {
    design <- model.matrix(~0 + prognosis_factor + batch)
  }
  
  ## Convert my df into DGEList object
  dge <- DGEList(counts = subset_clean_count, samples = metadata, group = prognosis_factor)
  dim(dge) # 307
  
  # this will filter out genes that are not being expressed in ALL samples over
  # ALL condition. Counts per million is considered rather than count (to account for
  # the length or sequencing depth or library sizes)
  num_gen_before <- dim(dge)
  dge_keep <- filterByExpr(dge, group = prognosis_factor)
  dge <- dge[dge_keep,,keep.lib.sizes=FALSE]
  dim(dge)
  
  # Recreate design matrix
  if (i == 6){
    design <- model.matrix(~0 + prognosis_factor) # in dataset where subset is unclassified, they are all from batch 1
  } else {
    design <- model.matrix(~0 + prognosis_factor + batch)
  }
  
  # Ensure dimensions match
  stopifnot(nrow(design) == ncol(dge$counts))
  
  # Voom transformation (Normalize and Voom) ----
  # calculate normalization factor
  dge <- calcNormFactors(dge)
  
  # Perform Voom transformation to prep dataset for linear modelling
  v <- voom(dge, design, plot = T)
  voom_result <- v$E
  
  # 2. LOOP to do for all gene set
  lambda_df_good <- read.csv("12_Informativeness_check/Number_of_genes_per_lambda.csv")
  lambda_df_bad <- read.csv("12_Informativeness_check/Number_of_genes_per_lambda-BAD.csv")
  lambda_df <- bind_rows(lambda_df_good, lambda_df_bad)
  
  
  coef_df_good <- read.csv("12_Informativeness_check/Coefficients_and_lambda_table.csv")
  coef_df_bad <- read.csv("12_Informativeness_check/Coefficients_and_lambda_table-BAD.csv")
  coef_df <- bind_rows(coef_df_good, coef_df_bad)
  
  for (lamda_values in lambda_df$lambda){
    # Name for the dataset
    dataset_name <- which(lambda_df$lambda == lamda_values)
    
    # Get non-zero coefficient genes from different values of lambda
    coef_df_non_zero <- subset(coef_df, coef_df$lambda == lamda_values)
    non_zero_cols <- colSums(coef_df_non_zero[, -1] != 0) > 0
    coef_df_non_zero <- cbind(lambda = coef_df_non_zero$lambda, coef_df_non_zero[, -1][, non_zero_cols])
    
    geneset_used <- colnames(coef_df_non_zero)[-1]
    
    # Full expression data

    ExprSet <- voom_result[rownames(voom_result) %in% geneset_used,]
    ExprSet <- data.frame(t(ExprSet))
    ExprSet <- ExprSet[order(rownames(ExprSet)),]
    
    # Full clinical data
    ClinSetFull <- final_df
    ClinSetFull <- ClinSetFull[order(ClinSetFull$New_ID),]
    
    if (all(metadata$New_ID == rownames(ExprSet))) {
      print(geneset_used)
    } else {
      print("Not all New_IDs match the row names of ExprSet")
    }
    
    # Define new ML.Class variable and keep only important columns
    ClinSetFull$ML.Class <- ifelse(ClinSetFull$Prognostic == 'Good', 'Good_Prognosis','Bad_Prognosis')
    
    # We don't want to use stage (and treatment) but lets keep it for now (we need it for table of patient characteristics)
    variables_to_keep = c('New_ID','ML.Class', 'AgeDiag1','ERstatus','PRstatus','HER2status',
                          'Stage','Grade','Size','Regional.node.positive.1', # 'survival_time_years'
                          "Ki67", "Chemo_adjuvant_Regime_Generation", "Horm_adjuvant", # TREATMENT
                          "Trastuzumab_adjuvant", "Radiation") #TREATMENT 
    
    for (x in variables_to_keep){print (x %in% colnames(ClinSetFull))}
    ClinSetFinal <- ClinSetFull[,variables_to_keep] 
    
    # Merging expression and clinical dataset
    ExprSet_tibbled <- tibble::rownames_to_column(ExprSet, var = "New_ID")
    ML_dataset <- merge(ClinSetFinal, ExprSet_tibbled, by = "New_ID")
    
    # Only keep complete cases 
    num_omitted <- nrow(ML_dataset[!(complete.cases(ML_dataset)), ]) 
    EXCLUDED_dataset <- ML_dataset[(!complete.cases(ML_dataset)), ]
    
    ML_dataset <- ML_dataset[(complete.cases(ML_dataset)), ] 
    
    # Rename columns
    colnames(ML_dataset)[1] <- 'Patient.ID'
    colnames(ML_dataset)[3:15] <- c('Diagnosis.Age','ERstatus','PRstatus','HER2status',
                                    'Stage','Grade','Size.cm','Regional.node.positive.1','Ki67',
                                    'Chemo_adjuvant_Regime_Generation','Horm_adjuvant','Trastuzumab_adjuvant','Radiation')
    
    # Create cohort-specific dir
    output_dir <- paste0("12_Informativeness_check/MyBrCa_subset/", cohort_name)
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)  # Create the directory, including parent directories if needed
    }
    
    # Data for all features
    write.csv(ML_dataset, paste0("12_Informativeness_check/MyBrCa_subset/", cohort_name,
                                 '/MyBrCa_Prognosis_ML_data_', dataset_name,
                                 "-MyBrCa.csv",sep = ""))
    
    # Name and data type of each feature
    ML_features <- data.frame(Features=colnames(ML_dataset), Data='RNA')
    ML_features[1:2,2] <- 'Metadata'
    ML_features[3:15,2] <- 'Clinical'
    write.csv(ML_features, paste0("12_Informativeness_check/MyBrCa_subset/", cohort_name,
                                  '/MyBrCa_Prognosis_ML_Features_', dataset_name,
                                  "-MyBrCa.csv",sep = ""))
  } # gene set loop
} # df loop

