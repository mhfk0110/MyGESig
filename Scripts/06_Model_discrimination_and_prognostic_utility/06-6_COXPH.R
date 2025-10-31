## ---------------------------
##
## Script name: 13-COXPH.R
##
## Purpose of script: 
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
## Notes: Note about normalizing certain variables
## plot(density(lasso_aicc_df$Diagnosis.Age)) shows normal distribution ( abit right skewed)
## plot(density(lasso_aicc_df$Regional.node.positive.1)) shows right skewed 
## plot(density(lasso_aicc_df$Size.cm)) shows right skewed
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
library(openxlsx)
library(survival)
library(forestmodel)
library(purrr)
library(survminer)
library(tidyr)
library(dplyr)
library(forcats)
library(ggplot2)
library(patchwork)  # For arranging plots
library(gridExtra)  # Alternative option

# 4. Load functions into memory
# source("functions/summarise_data.R")
read_independent_results <- function(PATH_TO_RESULTS,MODEL_SELECTED,COHORT_SELECTED){
  model_suffix <- list("GE+Clin"="", "GE"="-RNAOnly", "Clin"="-Clinical")
  
  median_performing_dataset <- read.xlsx("MOML_output/MOML/AUC_PVAL_compiled.xlsx", sheet = "IND") %>%
    filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>% filter(Feature == MODEL_SELECTED) # this is important because median-wise, they belong to diff sets hence overlap very little
  
  table_requested <- read.xlsx(paste0(PATH_TO_RESULTS,COHORT_SELECTED,"/Dataset_Seed_",median_performing_dataset$Set,
                                      "-MAIN_RESULTS-minusLR",model_suffix[[MODEL_SELECTED]],".xlsx"), sheet = "TESTING_ClassProb")
  table_requested <- table_requested %>%
    filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" &
             Test_dataset == paste0("Ind_",COHORT_SELECTED,"30") & 
             Seed == median_performing_dataset$MedianSetID & 
             Cohort == COHORT_SELECTED)
  
  # Get the probability of having a bad prognosis (instead of using the probability of having a good prognosis, because COX use negative events)
  table_requested$Prognosis_Bad <- ifelse(table_requested$Avg_ALL < median_performing_dataset$threshold, 1, 0)
  table_requested$Prognosis_Bad <- factor(table_requested$Prognosis_Bad, levels = c(0, 1))
  
  table_requested$Avg_ALL <- 1 - table_requested$Avg_ALL
  
  return(table_requested)
}


# 5. Define configurables (hard-coded variables)
opt_data_source <- "IND" # "IND", "REG", "EXPERIMENTAL"
opt_use_binary = TRUE 
opt_normalize_continuous = FALSE

# 6. Set the theme for ggplot
source("../custom_ggplot_theme.R")


# Extract class probabilities predicted by MyGESig ------------------------
# 1. Read data using predefined function
#ml_prediction_full <- read_independent_results("MOML_output/MOML/INDEPENDENT_DATASET/", "GE+Clin", "MyBrCa")
#ml_prediction_RNA <- read_independent_results("MOML_output/MOML/INDEPENDENT_DATASET/", "GE", "MyBrCa")
#ml_prediction_Clin <- read_independent_results("MOML_output/MOML/INDEPENDENT_DATASET/", "Clin", "MyBrCa")

# 2. Define cohort manually
source("11_Assessing_performance_and_prognostoc_value/14.1-Getting_cohort_for_COXPH.R")


# 1.1 Lets get their molecular subtype
# Define a named list of sheet names and corresponding subtype labels
sheets <- list(
  "TNBC" = "TNBC",
  "HRPosHER2Neg" = "HR+HER2-",
  "HRPosHER2Pos" = "HR+HER2+",
  "HER2Pos" = "HER2+",
  "Unclassified" = "Unclassified"
)

# Initialize MolecularSubtype column with "Unknown" or another default value
ml_prediction_full$MolecularSubtype <- "Other" # we don't have to do for Clin and RNA because we will rbind them anyways

# Loop through each sheet and update the MolecularSubtype column
for (sheet_name in names(sheets)) {
  # Read patient IDs from the respective sheet
  list_of_names <- read.xlsx("MyBrCa_Prognosis_dataset_per_subtype-cutoff=10.xlsx", sheet = sheet_name)$New_ID
  
  # Assign the subtype where Patient.ID matches
  ml_prediction_full$MolecularSubtype[ml_prediction_full$ID %in% list_of_names] <- sheets[[sheet_name]]
}


# 2. Create a list to make organization easier
ml_table_list <- list("Full"= ml_prediction_full, "RNA"= ml_prediction_RNA, "Clin"= ml_prediction_Clin)

# 3. Rename columns to standardize column name
ml_table_list <- Map(function(df, name) {
  colnames(df)[colnames(df) == "ID"] <- "Patient.ID"
  colnames(df)[colnames(df) == "Avg_ALL"] <- paste0(name, "_ClassProb")
  colnames(df)[colnames(df) == "Prognosis_Bad"] <- paste0(name, "_BadProg")
  
  df[, c("Patient.ID", paste0(name, "_BadProg"), paste0(name, "_ClassProb"))]
}, ml_table_list, names(ml_table_list))

ml_prediction_full_intermediate <- ml_table_list[[1]]
ml_prediction_RNA <- ml_table_list[[2]]
ml_prediction_Clin <- ml_table_list[[3]]

if(all(ml_prediction_full_intermediate$Patient.ID == ml_prediction_full$ID) == TRUE){
  ml_prediction_full_intermediate$MolecularSubtype <- ml_prediction_full$MolecularSubtype
  ml_prediction_full <- ml_prediction_full_intermediate
  rm(ml_prediction_full_intermediate)
} else {
  print("The arrangement in the intermediate table is altered")
}

rm(ml_table_list)
rm(sheets)

# Load prediction from PREDICT --------------------------------------------
predict.df <- read.xlsx("../prognostic_validation/PREDICT_prediction_results-Full_cohort.xlsx") 
threshold_surv10 <- read.xlsx("../prognostic_validation/PREDICT_prediction_results-Full_cohort.xlsx", sheet = "ROC")$Thres_10adj
if (opt_use_binary == TRUE){
  predict.df <- predict.df %>% 
    dplyr::rename(Patient.ID = New_ID, PREDICT_surv10 = overall_surv_10) %>%
    dplyr::select(Patient.ID, PREDICT_surv10) %>%
    mutate(PREDICT_surv10 = ifelse(PREDICT_surv10 > threshold_surv10, 0, 1))
  predict.df$PREDICT_surv10 <- factor(predict.df$PREDICT_surv10, levels = c(0,1))
} else if (opt_use_binary == FALSE){
  predict.df <- predict.df %>% 
    dplyr::rename(Patient.ID = New_ID, PREDICT_surv10 = overall_surv_10) %>%
    dplyr::select(Patient.ID, PREDICT_surv10) %>%
    mutate(PREDICT_surv10 = 1 - PREDICT_surv10/100)
  
}


# Load survival data ------------------------------------------------------
lasso_aicc_df <- read.csv("Subsetting_study_cohort/MyBrCa_subset/Full_cohort/MyBrCa_Prognosis_ML_data_LASSO_AICc-cutoff10_Var_retained80-MyBrCa-PREDICT.csv", 
                          row.names = 1)[, c(1:10)]
lasso_aicc_df$Grade <- ifelse(lasso_aicc_df$Grade == 9, NA, lasso_aicc_df$Grade)

survival_data <- read.xlsx("MyBrCa_Prognosis_dataset_per_subtype-cutoff=10.xlsx", sheet = "Full_cohort")
survival_data$Grade <- ifelse(survival_data$Grade == 9, NA, survival_data$Grade)
survival_data$Ki67 <- ifelse(survival_data$Ki67 == 9, NA, survival_data$Ki67)
survival_data$Patient.ID <- survival_data$New_ID

lasso_aicc_df <- merge(lasso_aicc_df, survival_data[, c("Patient.ID", "survival_time_years", "VitalStatus1")], by = "Patient.ID")
lasso_aicc_df <- merge(lasso_aicc_df, predict.df, by = "Patient.ID")
lasso_aicc_df <- merge(lasso_aicc_df, ml_prediction_full, by = "Patient.ID")
lasso_aicc_df <- merge(lasso_aicc_df, ml_prediction_RNA, by = "Patient.ID")
lasso_aicc_df <- merge(lasso_aicc_df, ml_prediction_Clin, by = "Patient.ID")


# Prep lasso_aicc_df for Cox PH model -------------------------------------
# 1. Code for HR positivity molecular subtypes (just in case), and inverting probability of survival into probability of death 
lasso_aicc_df$HRstatus <- ifelse(lasso_aicc_df$ERstatus == 1 | lasso_aicc_df$PRstatus == 1, 1, 0)
lasso_aicc_df$HER2 <- ifelse(lasso_aicc_df$MolecularSubtype == "HER2+", 1, 0)
lasso_aicc_df$HRPosHER2Pos <- ifelse(lasso_aicc_df$MolecularSubtype == "HR+HER2+", 1, 0)
lasso_aicc_df$TNBC <- ifelse(lasso_aicc_df$MolecularSubtype == "TNBC", 1, 0)

lasso_aicc_df$Full_ClassProb <- 1 - lasso_aicc_df$Full_ClassProb
lasso_aicc_df$RNA_ClassProb <- 1 - lasso_aicc_df$RNA_ClassProb
lasso_aicc_df$Clin_ClassProb <- 1 - lasso_aicc_df$Clin_ClassProb

# 2. Converting variables into factors
lasso_aicc_df$HRstatus <- factor(lasso_aicc_df$HRstatus, levels = c(0,1), labels = c("Negative","Positive"))
lasso_aicc_df$HER2status <- factor(lasso_aicc_df$HER2status, levels = c(0,1), labels = c("Negative","Positive"))

lasso_aicc_df$Full_BadProg <- factor(lasso_aicc_df$Full_BadProg, levels = c(0,1), labels = c("Good prognosis","Bad prognosis"))
lasso_aicc_df$RNA_BadProg <- factor(lasso_aicc_df$RNA_BadProg, levels = c(0,1), labels = c("Good prognosis","Bad prognosis"))
lasso_aicc_df$Clin_BadProg <- factor(lasso_aicc_df$Clin_BadProg, levels = c(0,1), labels = c("Good prognosis","Bad prognosis"))


# 3. Compiling the dataset according to opt_use_binary and opt_normalize_continuous
if (opt_normalize_continuous == TRUE){
  lasso_aicc_df <- lasso_aicc_df %>%
    mutate(
      # Apply log transformation to right-skewed variables
      Size.cm_log = log1p(Size.cm),
      Regional.node.positive.1_log = log1p(Regional.node.positive.1),
      
      # Standardize all variables (convert scale() output to numeric)
      Size.cm_scaled = as.numeric(scale(Size.cm_log)),
      Regional.node.positive.1_scaled = as.numeric(scale(Regional.node.positive.1_log)),
      Diagnosis.Age_scaled = as.numeric(scale(Diagnosis.Age))
    ) %>%
    select(-Size.cm, -Regional.node.positive.1, -Diagnosis.Age) %>%  # Drop original columns
    rename(
      Size.cm = Size.cm_scaled,
      Regional.node.positive.1 = Regional.node.positive.1_scaled,
      Diagnosis.Age = Diagnosis.Age_scaled
    )
} else if (opt_normalize_continuous == FALSE){
  print("Size, nodes and age are not normalized")
}

if (opt_use_binary == TRUE){
  variables_to_retain <- c("survival_time_years","VitalStatus1",
                           "Stage", "Grade",
                           "HRstatus", "HER2status",
                           "Full_BadProg","RNA_BadProg","Clin_BadProg",
                           "PREDICT_surv10")
  variables_to_test <- setdiff(variables_to_retain,c("survival_time_years", "VitalStatus1"))
  lasso_aicc_df<- lasso_aicc_df[, variables_to_retain]
  
} else if (opt_use_binary == FALSE){
#  lasso_aicc_df$Stage <- factor(lasso_aicc_df$Stage, levels = c(1,2,3,4), ordered = F) # worst to best
#  lasso_aicc_df$Grade <- factor(lasso_aicc_df$Grade, levels = c(2,3), ordered = F) # worst to best
  variables_to_retain <- c("survival_time_years","VitalStatus1",
                           "Stage", "Grade",
                           "HRstatus", "HER2status",
                           "Full_ClassProb","RNA_ClassProb","Clin_ClassProb",
                           "PREDICT_surv10")
  variables_to_test <- setdiff(variables_to_retain,c("survival_time_years", "VitalStatus1"))
  lasso_aicc_df<- lasso_aicc_df[, variables_to_retain]
  
}


# Cox PH: Univivariate ----------------------------------------------------
univ_formulas <- sapply(variables_to_test,
                        function(x) as.formula(paste('Surv(survival_time_years, VitalStatus1)~', x)))
univ_models <- lapply(univ_formulas, function(x){coxph(x, data = lasso_aicc_df)})
variable_names <- list("Stage" = "Stage", "Grade" = "Grade", "HRstatus" = "HR positivity", "HER2status" = "HER2 positivity",
                       "Full_ClassProb" = "ML:MyGESig+Clinical","RNA_ClassProb" = "ML:MyGESig","Clin_ClassProb" = "ML:Clinical",
                       "PREDICT_surv10" = "PREDICTv3.0") 

res_df <- data.frame()
forest_plots <- list()
for (predictor in variables_to_test) {
  model.summary <- summary(univ_models[[predictor]])
  
  # Extract all rows
  res_df_ind <- data.frame(
    Features = rownames(model.summary$coef),  # Capture row names dynamically
    coeff.univ = round(model.summary$coef[, 1]),  # Coefficients
    HR.univ = round(model.summary$coef[, 2], digits = 3),  # Hazard Ratio
    HR.univ.lower95 = round(model.summary$conf.int[, 3], digits = 3),  # Lower 95% CI
    HR.univ.upper95 = round(model.summary$conf.int[, 4], digits = 3),  # Upper 95% CI
    p.value.univ = as.numeric(model.summary$coef[, 5]), # P-value
    n.event.univ = model.summary$nevent, # number of event
    concordance.univ = as.numeric(model.summary$concordance)[1], # concordance index
    global.p.value = as.numeric(model.summary$logtest)[3]
  )
  
  res_df_ind$Significance <- ifelse(res_df_ind$p.value.univ < 0.001, "***",
                                         ifelse(res_df_ind$p.value.univ < 0.01, "**",
                                                ifelse(res_df_ind$p.value.univ < 0.05, "*", "NS")))
  
  res_df <- rbind(res_df, res_df_ind)
  
  # Generate and save individual forest plot to arrange them all into a single plot
  ## Using ggforest
  #theme_set(theme_bw())
  #forest_plot <- survminer::ggforest(model = univ_models[[predictor]], data = lasso_aicc_df, main = variable_names[[predictor]])
  #forest_plots[[predictor]] <- forest_plot  # Store plot in list
  
#  png(paste0("MOML_output/MOML/COXPH/Univariate_forest/Univ_ggforest_",predictor,".png"), res = 300, width = 8, height = 2.5, units = "in")
#  print(forest_plot)
#  dev.off()
  
}

# Combine all forest plots into one figure
#combined_plot <- wrap_plots(forest_plots, ncol = 2)  # Adjust layout as needed
#print(combined_plot)

# Saving results
if (opt_use_binary == TRUE){
  write.csv(res_df, "MOML_output/MOML/COXPH/COXPH_uni_results-binary.csv", row.names = F)
} else if (opt_use_binary == FALSE){
  write.csv(res_df, "MOML_output/MOML/COXPH/COXPH_uni_results-NONbinary.csv", row.names = F)
}



# Plot publication-ready forest plot --------------------------------------
source("Development/Visualize_univariate_forest_plot.R")

svg("MOML_output/MOML/COXPH/Univariate_forest/Fig6b-Univ_custom_combined.svg", width = 11, height = 5)
print(p_final)
dev.off()



# Cox PH : Multivariate ---------------------------------------------------
multi_formulas <- as.formula(paste("Surv(survival_time_years, VitalStatus1) ~", 
                                   paste(c("Stage","HRstatus", "RNA_BadProg"), collapse = " + ")))
cox_model_multi <- coxph(multi_formulas, data = lasso_aicc_df)
model.summary.multi <- summary(cox_model_multi)

res_df_multi <- data.frame(
  Features = rownames(model.summary.multi$coef),  # Capture row names dynamically
  coeff.multiv = round(model.summary.multi$coef[, 1]),  # Coefficients
  HR.multiv = round(model.summary.multi$coef[, 2], digits = 3),  # Hazard Ratio
  HR.multiv.lower95 = round(model.summary.multi$conf.int[, 3], digits = 3),  # Lower 95% CI
  HR.multiv.upper95 = round(model.summary.multi$conf.int[, 4], digits = 3),  # Upper 95% CI
  p.value.multiv = as.numeric(model.summary.multi$coef[, 5]), # P-value
  n.event.multiv = model.summary.multi$nevent, # number of event
  concordance.multiv = as.numeric(model.summary.multi$concordance)[1], # concordance index
  global.p.value = as.numeric(model.summary.multi$logtest)[3]
)

write.csv(res_df_multi, "MOML_output/MOML/COXPH/COXPH_multi_results.csv")


#variable_names <- list("Stage" = "Stage", "Grade" = "Grade", "HRstatus" = "HR positivity", "HER2status" = "HER2 positivity",
#                       "Full_ClassProb" = "ML:MyGESig+Clinical","RNA_ClassProb" = "ML:MyGESig","Clin_ClassProb" = "ML:Clinical",
#                       "PREDICT_surv10" = "PREDICTv3.0") 


# Survival plot -----------------------------------------------------------

km_variables <- list("Full_BadProg"="MyGESig + Clinical","RNA_BadProg" = "MyGESig","Clin_BadProg" = "Clinical data","PREDICT_surv10" = "PREDICTv3.0")
# we just want to look at PREDICT vs ML (so we don't need the other 2)
# km_variables <- list("Full_BadProg"="MyGESig + Clinical","PREDICT_surv10" = "PREDICTv3.0") 

# Be sure to check the number of patients for lasso_aicc_df (they should be 77)
for (variable in names(km_variables)){ 
  # Correctly construct formula
  km_formula <- reformulate(variable, response = "Surv(survival_time_years, VitalStatus1)")
  
  # Fit Kaplan-Meier model
  km_fit <- do.call(survfit, args = list(formula = km_formula, data = lasso_aicc_df))
  km_plot <- ggsurvplot(km_fit,
                        conf.int = FALSE,  # Show confidence intervals
                        risk.table = TRUE,  # Show number at risk
                        pval = TRUE,
                        title = km_variables[[variable]],
                        palette = c(cbb_palette[3], cbb_palette[7]),# custom color palettes
                        risk.table.col = "strata",# Risk table color by groups
                        #legend.labs = c("Full_BadProg=0" = "Good prognosis", "Full_BadProg=1" = "Poor prognosis"),    # Change legend labels
                        ggtheme = theme_bw() +      # Change ggplot2 theme
                          theme(plot.title = element_text(hjust = 0.5)) # Center title
  )
  #svg(paste0("MOML_output/MOML/COXPH/Fig6a-COXPH_KM_plot-",variable,"-",opt_data_source,".svg"))
  print(km_plot)
  #dev.off()
}

