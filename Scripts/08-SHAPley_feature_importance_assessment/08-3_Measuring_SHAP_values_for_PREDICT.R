#!/usr/bin/env Rscript

## ---------------------------
##
## Script name: 13.2-Measuring_SHAP_values_for_PREDICT.R
##
## Purpose of script: Calculate SHAP values for PREDICT3.0
## 
##
## Author: Hazwan Fikri
##
## Date Created: 2025-07-03
##
## Copyright (c) Hazwan Fikri, 2024
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes: The probability generated here is surg + TREATMENT_BENEFIT
## 
##   
##
## ---------------------------


# Setting up and initialization -------------------------------------------
# 1. Set working directory
rm(list = ls())    # Clear all variables in the environment
gc()    # Garbage cleaning
setwd("/home/hazwan/R/hazwan.fikri/moml/")    # Usually just use base directory for each project

# 2. Set preferrables
options(scipen = 6, digits = 4) # view outputs in non-scientific notation

# 3. Load packages
library("PREDICT3")
library(dplyr)
library(openxlsx)
library(iml)

# 4. Load functions into memory
# source("functions/summarise_data.R") 

# 5. Define configurables (hard-coded variables)
cohort <- "Full_cohort"


tryCatch({
  
  # Load PREDICT's cohort ---------------------------------------------------
  MyBrCa_dataset <- read.csv(paste0("../prognostic_validation/MyBrCa_subset_cleaned_for_PREDICT/", cohort,
                                    "/MyBrCa_forPREDICT_KM-",cohort,"-new.csv"), row.names = 1)
  
  col_for_benefit30 <- c("AgeDiag1","detection","Size","Grade",
                         "Regional.node.positive.1","ERstatus", "HER2status", "PRstatus", "smokingCurrent", "Ki67",
                         "Chemo_adjuvant_Regime_Generation", "Horm_adjuvant", "Trastuzumab_adjuvant", "bis.t", "Radiation", "grays")
  MyBrCa_PREDICT30 <- MyBrCa_dataset[, col_for_benefit30]
  
  # Define the PREDICT prediction function to be used by iml ----------------
  predict_PREDICT10yr_surv <- function(newdata) {
    apply(newdata, 1, function(row){
      result <- benefits30(
        age.start.in = row["AgeDiag1"],
        screen.in = row["detection"],
        size.in = row["Size"],
        grade.in = row["Grade"],
        nodes.in = row["Regional.node.positive.1"],
        er.in = row["ERstatus"],
        her2.in = row["HER2status"],
        ki67.in = row["Ki67"],
        pr.in = row["PRstatus"],
        generation.in = row["Chemo_adjuvant_Regime_Generation"],
        horm.in = row["Horm_adjuvant"],
        traz.in = row["Trastuzumab_adjuvant"],
        bis.in = row["bis.t"],
        radio.in = row["Radiation"],
        heart.gy.in = row["grays"],
        smoker.in = row["smokingCurrent"]
      )
      return(result$benefits30[10, "surg"])  # "surg" or use "hrctb" for total benefit
    })
  }
  
  # Create SHAP object and compute SHAP values ------------------------------
  SHAP_model <- Predictor$new(
    data = MyBrCa_PREDICT30,
    predict.fun = predict_PREDICT10yr_surv
  )
  
  # Getting SHAP values for every observation
  SHAP_value_df <- data.frame()
  
  for (obv in 1:nrow(MyBrCa_PREDICT30)) {
    print(paste("Observation no", obv))
    SHAP_object <- Shapley$new(predictor = SHAP_model, 
                               x.interest = MyBrCa_PREDICT30[obv, ])
    
    SHAP_phi <- SHAP_object$results %>%
      dplyr::select(feature, phi)
    
    SHAP_phi <- setNames(SHAP_phi$phi, SHAP_phi$feature)
    SHAP_phi <- as.data.frame(t(SHAP_phi))
    
    SHAP_value_df <- bind_rows(SHAP_value_df, SHAP_phi)
    
  }
  
  # Compute feature importance ----------------------------------------------
  # Define Y values (for now we can either use OS from KM or use a proxy)
  y_pred <- predict_PREDICT10yr_surv(MyBrCa_PREDICT30) # a proxy
  
  # Redefine SHAP model, this time including Y
  SHAP_model <- Predictor$new(
    data = MyBrCa_PREDICT30,
    y = y_pred,
    predict.fun = predict_PREDICT10yr_surv
  )
  
  # Compute feature importance
  imp <- FeatureImp$new(SHAP_model, loss = "mse")  # "mae" or "mse"
  
  svg("13-SHAPley_feature_importance_assessment/Figures/FeaImp_plot-PREDICT.svg", width = 12, height = 6)
  imp$plot()
  dev.off()
  
}, error = function(e) {
  # Save the session for troubleshooting/debugging
  save.image(paste0("Sessions/13_SHAPley_values/Stopped_sessions/ERROR_SHAP-PREDICT_Run_",
                    cohort,".RData"))
  message("Error occurred: ", conditionMessage(e))
  stop(e)
}

) # TRYCATCH BLOCK

save.image(paste0("Sessions/13_SHAPley_values/SHAP_Run_PREDICT.RData"))

