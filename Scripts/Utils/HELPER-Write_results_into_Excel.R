# SAVING TABLES INTO EXCEL SHEETS -----------------------------------------
# ---- Create & Write AUC p-value Workbook ----
AUC_pval_wb <- createWorkbook()
AUC_pval_sheets <- c("ALL_AUC", "ALL_wilcoxpVal", "ALL_CI", "Classification_thres", "TRAINING_ClassProb", "TESTING_ClassProb")
AUC_pval_data <- list(ALL_AUC_table, ALL_PVAL_table, ALL_CI_table, THRESHOLD_table, TRAIN_PROB_tableAll, VAL_PROB_tableAll)

lapply(seq_along(AUC_pval_sheets), function(i) {
  addWorksheet(AUC_pval_wb, AUC_pval_sheets[i])
  writeData(AUC_pval_wb, AUC_pval_sheets[i], AUC_pval_data[[i]])
})

# ---- Create & Write ROC Metrics Workbook ----
ROC_metrics_wb <- createWorkbook()
ROC_metrics_sheets <- c("TRAINING_ROC", "TESTING_ROC", "AVERAGE_TRAINING_ROC", "AVERAGE_TESTING_ROC")
ROC_metrics_data <- list(TRAIN_ROC_table, VAL_ROC_table, PLOT_TRAIN_ROC, PLOT_VAL_ROC)

lapply(seq_along(ROC_metrics_sheets), function(i) {
  addWorksheet(ROC_metrics_wb, ROC_metrics_sheets[i])
  writeData(ROC_metrics_wb, ROC_metrics_sheets[i], ROC_metrics_data[[i]])
})

# ---- Create & Write Hyperparameter Workbook ----
hyperparameter_wb <- createWorkbook()
hyperparameter_sheets <- c("RF_HYPERPARAMETERS", "SVM_HYPERPARAMETERS")
hyperparameter_data <- list(OPTIMIZED_rf, OPTIMIZED_svm)

lapply(seq_along(hyperparameter_sheets), function(i) {
  addWorksheet(hyperparameter_wb, hyperparameter_sheets[i])
  writeData(hyperparameter_wb, hyperparameter_sheets[i], hyperparameter_data[[i]])
})

# ---- Create & Write Dataset Distribution Workbook ----
# Don't record dataset partitioning if running for independent datasets (the file will get too big, will prompt writing error)
if (opt_run != "IND") {
  distribution_wb <- createWorkbook()
  distribution_sheets <- c("Class_distribution-train", "Class_distribution-test")
  distribution_data <- list(TRAIN_dataset_distrib, VAL_dataset_distrib)
  
  lapply(seq_along(distribution_sheets), function(i) {
    addWorksheet(distribution_wb, distribution_sheets[i])
    writeData(distribution_wb, distribution_sheets[i], distribution_data[[i]])
  })
}

# If block because IND has a very different directory setups, also IND doesn't record class distribution
if (opt_run != "IND") {
  ### AUC & PVAL
  saveWorkbook(AUC_pval_wb, file = paste0("Results/ML_predictions/",directory_str,"MAIN_RESULTS",
                                          model_suffix,
                                          feature_suffix,
                                          "-", dataset_to_use,
                                          ".xlsx"), overwrite = T)
  
  ### ROC
  saveWorkbook(ROC_metrics_wb, file = paste0("Results/ML_predictions/",directory_str,"ROC_METRICS",
                                             model_suffix,
                                             feature_suffix,
                                             "-", dataset_to_use,
                                             ".xlsx"), overwrite = T)
  
  ### HYPERPARAMETERS
  saveWorkbook(hyperparameter_wb, file = paste0("Results/ML_predictions/",directory_str,"HYPERPARAMETERS",
                                                model_suffix,
                                                feature_suffix,
                                                "-", dataset_to_use,
                                                ".xlsx"), overwrite = T)
  
  ### DATASET DISTRIBUTION
  saveWorkbook(distribution_wb, file = paste0("Results/ML_predictions/",directory_str,"CLASS_DISTRIBUTION",
                                              model_suffix,
                                              feature_suffix,
                                              "-", dataset_to_use,
                                              ".xlsx"), overwrite = T)
  
} else {
  ### PVAL
  dir.create(paste0("Results/ML_predictions/Independent_MyBrCa/",opt_cohort))
  saveWorkbook(AUC_pval_wb, file = paste0("Results/ML_predictions/Independent_MyBrCa/", opt_cohort, "/Dataset_Seed_", seeding, "-MAIN_RESULTS",
                                          model_suffix,
                                          feature_suffix,
                                          ".xlsx"), overwrite = T)
  
  
  ### ROC
  saveWorkbook(ROC_metrics_wb, file = paste0("Results/ML_predictions/Independent_MyBrCa/", opt_cohort, "/Dataset_Seed_", seeding, "-ROC_METRICS",
                                             model_suffix,
                                             feature_suffix,
                                             ".xlsx"), overwrite = T)
  

}


  
  
  
# SAVING R SESSIONS FOR TROUBLESHOOTING CONVENIENCE -----------------------
save.image(paste0("Sessions/ML_PRED-",opt_run,"Run_",dataset_to_use,".RData"))

