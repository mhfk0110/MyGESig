# Lets just take for the seed from GE+Clin for now. Had to do this manually because I don't have time

median_performing_FULL <- read.xlsx("MOML_output/MOML/AUC_PVAL_compiled.xlsx", sheet = "IND") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>% filter(Feature == "GE+Clin")

median_performing_FULL_SetID <- median_performing_FULL$Set # 5
MedianSetID_FULL <- median_performing_FULL$MedianSetID


# Full --------------------------------------------------------------------
ml_prediction_full <- read.xlsx(paste0("MOML_output/MOML/INDEPENDENT_DATASET/MyBrCa/Dataset_Seed_",median_performing_FULL_SetID,
                                    "-MAIN_RESULTS-minusLR.xlsx"), sheet = "TESTING_ClassProb")
ml_prediction_full <- ml_prediction_full %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" &
           Test_dataset == "Ind_MyBrCa30" & 
           Seed == MedianSetID_FULL & 
           Cohort == "MyBrCa")

# Get the probability of having a bad prognosis (instead of using the probability of having a good prognosis, because COX use negative events)
ml_prediction_full$Prognosis_Bad <- ifelse(ml_prediction_full$Avg_ALL < median_performing_FULL$threshold, 1, 0)
ml_prediction_full$Prognosis_Bad <- factor(ml_prediction_full$Prognosis_Bad, levels = c(0, 1))

ml_prediction_full$Avg_ALL <- 1 - ml_prediction_full$Avg_ALL


# GE ----------------------------------------------------------------------
median_performing_RNA <- read.xlsx(paste0("MOML_output/MOML/INDEPENDENT_DATASET/MyBrCa/Dataset_Seed_",median_performing_FULL_SetID,
                                          "-MAIN_RESULTS-minusLR-RNAOnly.xlsx"), sheet = "ALL_AUC") %>%
  filter(Model == "ALL" & 
           Dataset == "LASSO_AICc-cutoff10_Var_retained80" &
           Test_dataset == "Ind_MyBrCa30")


# Get AUC values
auc_values <- as.numeric(median_performing_RNA[, 13:17])
# Calculate median
median_auc <- median(auc_values)
# Find the index (column position) of the value closest to median
closest_index <- which.min(abs(auc_values - median_auc))
# Get the column name
closest_col <- colnames(median_performing_RNA[, 13:17])[closest_index]
MedianSetID_RNA <- gsub("^TESTING_AUC.set", "", closest_col)

# Get threshold
threshold_RNA <- read.xlsx(paste0("MOML_output/MOML/INDEPENDENT_DATASET/MyBrCa/Dataset_Seed_",median_performing_FULL_SetID,
                                  "-MAIN_RESULTS-minusLR-RNAOnly.xlsx"), sheet = "Classification_thres") %>%
  filter(Model == "ALL" & 
           Dataset == "LASSO_AICc-cutoff10_Var_retained80" &
           Test_dataset == "Ind_MyBrCa30") %>%
  pull(paste0("TESTING_thresOVERALL.set",MedianSetID_RNA))

# Get the table
ml_prediction_RNA <- read.xlsx(paste0("MOML_output/MOML/INDEPENDENT_DATASET/MyBrCa/Dataset_Seed_",median_performing_FULL_SetID,
                                      "-MAIN_RESULTS-minusLR-RNAOnly.xlsx"), sheet = "TESTING_ClassProb")
ml_prediction_RNA <- ml_prediction_RNA %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" &
           Test_dataset == "Ind_MyBrCa30" & 
           Seed == MedianSetID_RNA & 
           Cohort == "MyBrCa")

# Get the probability of having a bad prognosis (instead of using the probability of having a good prognosis, because COX use negative events)
ml_prediction_RNA$Prognosis_Bad <- ifelse(ml_prediction_RNA$Avg_ALL < threshold_RNA, 1, 0)
ml_prediction_RNA$Prognosis_Bad <- factor(ml_prediction_RNA$Prognosis_Bad, levels = c(0, 1))

ml_prediction_RNA$Avg_ALL <- 1 - ml_prediction_RNA$Avg_ALL



# Clin --------------------------------------------------------------------
median_performing_Clin <- read.xlsx(paste0("MOML_output/MOML/INDEPENDENT_DATASET/MyBrCa/Dataset_Seed_",median_performing_FULL_SetID,
                                          "-MAIN_RESULTS-minusLR-Clinical.xlsx"), sheet = "ALL_AUC") %>%
  filter(Model == "ALL" & 
           Dataset == "LASSO_AICc-cutoff10_Var_retained80" &
           Test_dataset == "Ind_MyBrCa30")


# Get AUC values
auc_values <- as.numeric(median_performing_Clin[, 13:17])
# Calculate median
median_auc <- median(auc_values)
# Find the index (column position) of the value closest to median
closest_index <- which.min(abs(auc_values - median_auc))
# Get the column name
closest_col <- colnames(median_performing_Clin[, 13:17])[closest_index]
MedianSetID_Clin <- gsub("^TESTING_AUC.set", "", closest_col)

# Get threshold
threshold_Clin <- read.xlsx(paste0("MOML_output/MOML/INDEPENDENT_DATASET/MyBrCa/Dataset_Seed_",median_performing_FULL_SetID,
                                  "-MAIN_RESULTS-minusLR-Clinical.xlsx"), sheet = "Classification_thres") %>%
  filter(Model == "ALL" & 
           Dataset == "LASSO_AICc-cutoff10_Var_retained80" &
           Test_dataset == "Ind_MyBrCa30") %>%
  pull(paste0("TESTING_thresOVERALL.set",MedianSetID_Clin))

# Get the table
ml_prediction_Clin <- read.xlsx(paste0("MOML_output/MOML/INDEPENDENT_DATASET/MyBrCa/Dataset_Seed_",median_performing_FULL_SetID,
                                      "-MAIN_RESULTS-minusLR-Clinical.xlsx"), sheet = "TESTING_ClassProb")
ml_prediction_Clin <- ml_prediction_Clin %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" &
           Test_dataset == "Ind_MyBrCa30" & 
           Seed == MedianSetID_Clin & 
           Cohort == "MyBrCa")

# Get the probability of having a bad prognosis (instead of using the probability of having a good prognosis, because COX use negative events)
ml_prediction_Clin$Prognosis_Bad <- ifelse(ml_prediction_Clin$Avg_ALL < threshold_Clin, 1, 0)
ml_prediction_Clin$Prognosis_Bad <- factor(ml_prediction_Clin$Prognosis_Bad, levels = c(0, 1))

ml_prediction_Clin$Avg_ALL <- 1 - ml_prediction_Clin$Avg_ALL



