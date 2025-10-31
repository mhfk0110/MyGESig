#!/usr/bin/env Rscript

## ---------------------------
##
## Script name: 13.0-Measuring_SHAPley_values.R
##
## Purpose of script: Initiating ML model and computing SHAPleys values
##
## Author: Hazwan Fikri
##
## Date Created: 2025-06-19
##
## Copyright (c) Hazwan Fikri, 2024
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes:
##   
##
## ---------------------------


# Setting up and initialization -------------------------------------------
# 1. Set working directory
rm(list = ls())    # Clear all variables in the environment
gc()    # Garbage cleaning
setwd("/home/hazwan/R/hazwan.fikri/moml") # Usually just use base directory for each project

# 2. Set preferrables
options(scipen = 6, digits = 4) # view outputs in non-scientific notation

# 3. Load packages
library(iml)
library(dplyr)

# 4. Load functions into memory
# Defining prediciton function for ensemble model
# Models are defined in reference to custom_predictProba in Putri_functions
# I have checked:
#all(predict(modelAll_ALL[[1]][["SVM_Linear"]], as.data.frame(X_val[1]), type = "prob")[, "Good_Prognosis"] == probAll_val[[1]][["SVM_Linear"]])
#[1] TRUE

ensemble_predict <- function(newdata) {
  # Probabilities for each model
  preds <- cbind(
    RF = predict(modelAll_ALL[[s]][["RF"]], newdata, type = "prob")[, "Good_Prognosis"],
    SVM_Lin = predict(modelAll_ALL[[s]][["SVM_Linear"]], newdata, type = "prob")[, "Good_Prognosis"],
    SVM_Rad = predict(modelAll_ALL[[s]][["SVM_Radial"]], newdata, type = "prob")[, "Good_Prognosis"],
    SVM_Poly = predict(modelAll_ALL[[s]][["SVM_Polynomial"]], newdata, type = "prob")[, "Good_Prognosis"]
  )
  
  # FORCE IT TO BE A DATA FRAME
  preds <- as.data.frame(preds)
  
  # SVM average
  preds_SVM <- rowMeans(preds[, c("SVM_Lin", "SVM_Rad", "SVM_Poly")])
  
  # Final average
  if (opt_model == "minusLR") {
    final_avg <- rowMeans(cbind(preds[, "RF"], preds_SVM))
  } else {
    final_avg <- rowMeans(cbind(preds[, "LR"], preds[, "RF"], preds_SVM))
  }
  
  final_avg
}

# 5. Define configurables (hard-coded variables)
seeds <- c(1:5) #5 sets of data
#opt_cohort_selection = c("MyBrCa", "METABRIC", "SCANB") # VALUE: MyBrCa, METABRIC, TCGA, SCANB, GSE6532
opt_cohort_selection = c("MyBrCa") # VALUE: MyBrCa, METABRIC, TCGA, SCANB, GSE6532
opt_subtype = c("Full_cohort")
opt_features = "Clinical" # VALUE: Full, RNA, Clinical(EXCEPT TCGA)
opt_model = "minusLR" # VALUE: All, minusLR
opt_geneset_pattern = "^LASSO_AICc-cutoff10_Var_retained80" #"ODX","PAM50","MAMMA","^LASSO_AICc_FULL",
opt_control = F

# Big loop to allow single execution -------------------------------------
tryCatch({
  for (geneset_pattern in opt_geneset_pattern){
    for (opt_cohort in opt_cohort_selection) {
      
      # Defining parameters based on configuration ------------------------------
      if (opt_control == T){
        control_suffix = "-controlAdded"
      } else {
        control_suffix = ""
      }
      
      if (opt_geneset_pattern == "^LASSO_AICc-cutoff10_Var_retained80"){
        geneset_suffix = "-MyGESig"
      }
      
      # Initiating ML models based on defined set of configs --------------------
      source("10_Machine_learning_model/HELPER-Initiate_run_parameters.R")
      rdata_path <- paste0("Sessions/13_SHAPley_values/SHAP_", 
                           feature_suffix, "_Run_", 
                           geneset_suffix, control_suffix, ".RData")
      
      if (file.exists(rdata_path)) {
        load(rdata_path)
      } else {
        source("13-SHAPley_feature_importance_assessment/13.1-Base_ML_predictor-SHAPLEY.R")
      }  
      
      # Defining models into SHAP object ----------------------------------------
      # First, initiate list to store SHAP objects for all four models and for all 5 iterations
      SHAP_list <- vector(mode = "list", length = length(seeds))
      FeaImp_list <- vector(mode = "list", length = length(seeds))
      X_list <- vector(mode = "list", length = length(seeds))
      Y_list <- vector(mode = "list", length = length(seeds))
      
      for (s in 1:length(seeds)){
        set.seed(s)
        
        # Need to redefine X and Y properly. We want:
        # X = 1 (70% of MyBrCa)
        # Y = 1 (30% of MyBrCa)
        X_list[[s]] <- val_data_final[[1]][[s]][,-c(1:2)]
        Y_list[[s]] <- val_data_final[[1]][[s]][,"ML.Class"]
        
        for (iterated_model in 1:length(names_modelALL)){
          SHAP_model <- Predictor$new(
            model = modelAll_ALL[[s]][[iterated_model]],
            data = as.data.frame(X_list[[s]]),
            y = as.data.frame(Y_list[[s]]),
            type = "prob")
          
          # Computing SHAP values for every observation
          SHAP_value_df <- data.frame()
          
          for (obv in 1:nrow(X_list[[s]])) {
            print(paste("Calculating SHAP for Seed:", s, 
                        "| Model:", names_modelALL[[iterated_model]],
                        "| Obv:", obv))
            
            SHAP_object <- Shapley$new(
              predictor = SHAP_model,
              x.interest = X_list[[s]][obv, ]
            )
            
            # Calculating SHAP value for contribution of features when predicting the
            # probability of having a good prognosis
            SHAP_phi <- SHAP_object$results %>%
              dplyr::filter(class == "Good_Prognosis") %>%
              dplyr::select(feature, phi)
            SHAP_phi <- setNames(SHAP_phi$phi, SHAP_phi$feature)
            SHAP_phi <- as.data.frame(t(SHAP_phi))
            
            SHAP_value_df <- bind_rows(SHAP_value_df, SHAP_phi)
          }
          SHAP_list[[s]][[iterated_model]] <- SHAP_value_df
          
          # Computing feature importance
          model_imp <- FeatureImp$new(predictor = SHAP_model, loss = "ce")
          FeaImp_list[[s]][[iterated_model]] <- model_imp
          
        } # MODEL LOOP
        
        names(SHAP_list[[s]]) <- names_modelALL
        names(FeaImp_list[[s]]) <- names_modelALL
        
        
        # Defining SHAP object for ensemble model ---------------------------------
        # needs to be done because ensemble_predict is not a model
        SHAP_model_ensemble <- Predictor$new(
          model = ensemble_predict,
          data = as.data.frame(X_list[[s]]),
          y = as.data.frame(Y_list[[s]]),
          type = "prob",
          predict.function = function(model, newdata) {
            prob_good <- ensemble_predict(newdata)
            cbind(
              Bad_Prognosis  = 1 - prob_good,
              Good_Prognosis = prob_good
            )
          }
        )
        
        # Compute Shapley values for the ensemble model
        SHAP_value_df_ensemble <- data.frame()
        for (obv in 1:nrow(X_list[[s]])) {
          print(paste("Calculating ENSEMBLE SHAP for Seed:", s, "| Obv:", obv))
          SHAP_object_ensemble <- Shapley$new(
            predictor = SHAP_model_ensemble,
            x.interest = X_list[[s]][obv, ]
          )
          
          SHAP_phi_ensemble <- SHAP_object_ensemble$results %>%
            dplyr::filter(class == "Good_Prognosis") %>%
            dplyr::select(feature, phi) %>%
            tibble::column_to_rownames("feature") %>%
            t() %>%
            as.data.frame()
          
          #SHAP_phi_ensemble <- setNames(SHAP_phi_ensemble$phi, SHAP_phi_ensemble$feature)
          #SHAP_phi_ensemble <- as.data.frame(t(SHAP_phi_ensemble))
          SHAP_value_df_ensemble <- bind_rows(SHAP_value_df_ensemble, SHAP_phi_ensemble)
        }
        
        # Computing feature importance for the ensemble model
        model_imp_ensemble <- FeatureImp$new(predictor = SHAP_model_ensemble, loss = "ce")
        
        # Save the ensemble SHAP results
        SHAP_list[[s]][["Ensemble"]] <- SHAP_value_df_ensemble
        FeaImp_list[[s]][["Ensemble"]] <- model_imp_ensemble
        
      } # SEED LOOP
      
      # Saving lists of SHAP values as R objects --------------------------------
      saveRDS(SHAP_list,
              paste0("13-SHAPley_feature_importance_assessment/Objects/",
                     opt_cohort,
                     "/SHAPvalues",
                     model_suffix,
                     feature_suffix,
                     geneset_suffix,
                     control_suffix,
                     ".rds"))
      saveRDS(FeaImp_list,
              paste0("13-SHAPley_feature_importance_assessment/Objects/",
                     opt_cohort,
                     "/FeaImp",
                     model_suffix,
                     feature_suffix,
                     geneset_suffix,
                     control_suffix,
                     ".rds"))
      saveRDS(X_list,
              paste0("13-SHAPley_feature_importance_assessment/Objects/",
                     opt_cohort,
                     "/X_list",
                     model_suffix,
                     feature_suffix,
                     geneset_suffix,
                     control_suffix,
                     ".rds"))
      saveRDS(Y_list,
              paste0("13-SHAPley_feature_importance_assessment/Objects/",
                     opt_cohort,
                     "/Y_list",
                     model_suffix,
                     feature_suffix,
                     geneset_suffix,
                     control_suffix,
                     ".rds"))
      
    } # COHORT LOOP
  } # GENESET LOOP
  
  }, error = function(e) {
    # Save the session for troubleshooting/debugging
    save.image(paste0("Sessions/13_SHAPley_values/Stopped_sessions/ERROR_SHAP-", 
                      feature_suffix,"_Run_",geneset_suffix,control_suffix,".RData"))
    message("Error occurred: ", conditionMessage(e))
    stop(e)

}) # TRYCATCH BLOCK

save.image(paste0("Sessions/13_SHAPley_values/SHAP_",feature_suffix,"_Run_",geneset_suffix,control_suffix,".RData"))
