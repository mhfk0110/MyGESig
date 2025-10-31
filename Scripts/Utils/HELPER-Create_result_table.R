#---- STEP 9 : CREATING TABLES TO BE SAVED ----
# PVAL AND AUC
for (m in names_4model) {
  ALL_PVAL_table_INDI <- data.frame(Train_dataset = training_set_name[i],
                                    Test_dataset = validation_set_name[j],
                                    Subtype = "Full cohort",
                                    Cohort = opt_cohort,
                                    Dataset = dataset_to_use,
                                    Model = m,
                                    TRAINING_pVAL = pValAll_train_INDI[[m]],
                                    TESTING_pVAL = pValAll_val_INDI[[m]])
  ALL_PVAL_table <- bind_rows(ALL_PVAL_table,ALL_PVAL_table_INDI)
  
  ALL_AUC_table_INDI <- data.frame(Train_dataset = training_set_name[i],
                                   Test_dataset = validation_set_name[j],
                                   Subtype = "Full cohort",
                                   Cohort = opt_cohort,
                                   Dataset = dataset_to_use,
                                   Model = m,
                                   TRAINING_AUC = aucAll_train_INDI[[m]],
                                   TESTING_AUC = aucAll_val_INDI[[m]])
  ALL_AUC_table <- bind_rows(ALL_AUC_table,ALL_AUC_table_INDI)
  
  # CI FOR AUROC OF EVERY SET
  for (s in 1:length(seeds)) {
    ALL_CI_table_INDI <- data.frame(Train_dataset = training_set_name[i],
                                    Test_dataset = validation_set_name[j],
                                    Subtype = "Full cohort",
                                    Cohort = opt_cohort,
                                    Dataset = dataset_to_use,
                                    Model = m,
                                    Seed = s,
                                    TRAINING_LOWER_CI = rocAll_train_INDI[[m]][[s]]$ci[[1]],
                                    TRAINING_UPPER_CI = rocAll_train_INDI[[m]][[s]]$ci[[2]],
                                    TESTING_LOWER_CI = rocAll_val_INDI[[m]][[s]]$ci[[1]],
                                    TESTING_UPPER_CI = rocAll_val_INDI[[m]][[s]]$ci[[2]])
    ALL_CI_table <- bind_rows(ALL_CI_table,ALL_CI_table_INDI)
  }
}

# CLASSIFICATION THRESHOLD
for (m in names_4model) {
  THRESHOLD_table_INDI <- data.frame(Train_dataset = training_set_name[i],
                                     Test_dataset = validation_set_name[j],
                                     Subtype = "Full cohort",
                                     Cohort = opt_cohort,
                                     Dataset = dataset_to_use,
                                     Model = m,
                                     TESTING_thresINDI = aucAll_val_INDI_meta[[m]]$optimumThreshold,
                                     TESTING_thresOVERALL = aucAll_val_OVERALL_meta$optimumThreshold)
  THRESHOLD_table <- bind_rows(THRESHOLD_table,THRESHOLD_table_INDI)
}

for (s in 1:length(seeds)) {
  # Dataset partitioning
  # Don't record dataset partitioning if running for independent datasets (the file will get too big, will prompt writing error)
  if (opt_run != "IND") {
    TRAIN_dataset_distrib_INDI <- data.frame(Train_dataset = training_set_name[i],
                                             Subtype = "Full cohort",
                                             Cohort = opt_cohort,
                                             Dataset = dataset_to_use,
                                             Seed = s,
                                             BAD_prognosis = table(train_data_final[[i]][[s]][,2])[1],
                                             GOOD_prognosis = table(train_data_final[[i]][[s]][,2])[2],
                                             SampleID = paste(train_data_final[[i]][[s]][, 1], collapse = ";"))
    TRAIN_dataset_distrib <- bind_rows(TRAIN_dataset_distrib, TRAIN_dataset_distrib_INDI)
    
    VAL_dataset_distrib_INDI <- data.frame(Test_dataset = validation_set_name[i],
                                           Subtype = "Full cohort",
                                           Cohort = opt_cohort,
                                           Dataset = dataset_to_use,
                                           Seed = s,
                                           BAD_prognosis = table(val_data_final[[i]][[s]][,2])[1],
                                           GOOD_prognosis = table(val_data_final[[i]][[s]][,2])[2],
                                           SampleID = paste(val_data_final[[i]][[s]][, 1], collapse = ", "))
    VAL_dataset_distrib <- bind_rows(VAL_dataset_distrib, VAL_dataset_distrib_INDI)
  }
  
  ## PREDICTION OUTPUT
  # ROC
  for (m in names_4model) {
    TRAIN_ROC_table_INDI <- data.frame(Train_dataset = training_set_name[i],
                                       Test_dataset = validation_set_name[j],
                                       Subtype = "Full cohort",
                                       Cohort = opt_cohort,
                                       Dataset = dataset_to_use,
                                       Seed = s,
                                       Model = m,
                                       TRAIN_sen = rocAll_train_INDI[[m]][[s]]$sensitivities,
                                       TRAIN_spec = rocAll_train_INDI[[m]][[s]]$specificities)
    TRAIN_ROC_table <- bind_rows(TRAIN_ROC_table,TRAIN_ROC_table_INDI)
    
    VAL_ROC_table_INDI <- data.frame(Train_dataset = training_set_name[i],
                                     Test_dataset = validation_set_name[j],
                                     Subtype = "Full cohort",
                                     Cohort = opt_cohort,
                                     Dataset = dataset_to_use,
                                     Seed = s,
                                     Model = m,
                                     VAL_sen = rocAll_val_INDI[[m]][[s]]$sensitivities,
                                     VAL_spec = rocAll_val_INDI[[m]][[s]]$specificities)
    VAL_ROC_table <- bind_rows(VAL_ROC_table, VAL_ROC_table_INDI)
  }
  
  # AVERAGE SENSITIVITY AND SPECIFICITY 
  for (m in names_4model) {
    PLOT_TRAIN_ROC_INDI <- data.frame(Train_dataset = training_set_name[i],
                                      Test_dataset = validation_set_name[j],
                                      Subtype = "Full cohort",
                                      Cohort = opt_cohort,
                                      Dataset = dataset_to_use,
                                      Seed = "Average",
                                      Model = m,
                                      TRAIN_sen = aucAll_train_INDI_meta[[m]]$sensitivity$Avg,
                                      TRAIN_spec = aucAll_train_INDI_meta[[m]]$specificity$Avg)
    PLOT_TRAIN_ROC <- bind_rows(PLOT_TRAIN_ROC,PLOT_TRAIN_ROC_INDI)
    
    PLOT_VAL_ROC_INDI <- data.frame(Train_dataset = training_set_name[i],
                                    Test_dataset = validation_set_name[j],
                                    Subtype = "Full cohort",
                                    Cohort = opt_cohort,
                                    Dataset = dataset_to_use,
                                    Seed = "Average",
                                    Model = m,
                                    VAL_sen = aucAll_val_INDI_meta[[m]]$sensitivity$Avg,
                                    VAL_spec = aucAll_val_INDI_meta[[m]]$specificity$Avg)
    PLOT_VAL_ROC <- bind_rows(PLOT_VAL_ROC, PLOT_VAL_ROC_INDI)
  }
  
  
  # CLASS PROBABILITIES
  TRAIN_PROB_table <- data.frame(Train_dataset = training_set_name[i],
                                 Test_dataset = validation_set_name[j],
                                 Subtype = "Full cohort",
                                 Cohort = opt_cohort,
                                 Dataset = dataset_to_use,
                                 Seed = s,
                                 probAll_train[[s]]$OVERALL
  )
  TRAIN_PROB_tableAll <- bind_rows(TRAIN_PROB_tableAll,TRAIN_PROB_table)
  
  VAL_PROB_table <- data.frame(Train_dataset = training_set_name[i],
                               Test_dataset = validation_set_name[j],
                               Subtype = "Full cohort",
                               Cohort = opt_cohort,
                               Dataset = dataset_to_use,
                               Seed = s,
                               probAll_val[[s]]$OVERALL
  )
  VAL_PROB_tableAll <- bind_rows(VAL_PROB_tableAll,VAL_PROB_table)
  
  ## TUNING PARAMETERS
  # RANDOM FOREST
  RF_PARAM_resampling <- data.frame(Model = "RF",
                                    Train_dataset = training_set_name[i],
                                    Test_dataset = validation_set_name[j],
                                    Subtype = "Full cohort",
                                    Cohort = opt_cohort,
                                    Dataset = dataset_to_use,
                                    Seed = s,
                                    modelAll_rf[[s]]$results)
  RF_PARAM_bestTune <- data.frame(Model = "RF",
                                  Train_dataset = training_set_name[i],
                                  Test_dataset = validation_set_name[j],
                                  Subtype = "Full cohort",
                                  Cohort = opt_cohort,
                                  Dataset = dataset_to_use,
                                  Seed = s,
                                  modelAll_rf[[s]]$bestTune)
  colnames(RF_PARAM_bestTune) <- c("Model", "Train_dataset", "Test_dataset", "Subtype", "Cohort", 
                                   "Dataset", "Seed", "bestTune.mtry")
  OPTIMIZED_rf_per_outer <- bind_rows(RF_PARAM_resampling,RF_PARAM_bestTune)
  OPTIMIZED_rf <- bind_rows(OPTIMIZED_rf_per_outer,OPTIMIZED_rf)
  
  # SVM
  SVM_LIN_PARAM_resampling <- data.frame(Model = "SVM_L",
                                         Train_dataset = training_set_name[i],
                                         Test_dataset = validation_set_name[j],
                                         Subtype = "Full cohort",
                                         Cohort = opt_cohort,
                                         Dataset = dataset_to_use,
                                         Seed = s,
                                         modelAll_svmLin[[s]]$results)
  colnames(SVM_LIN_PARAM_resampling) <- c("Model", "Train_dataset", "Test_dataset", "Subtype", "Cohort", 
                                          "Dataset", "Seed", "svmLin.C","svmLin.ROC",
                                          "svmLin.Sens","svmLin.Spec","svmLin.ROCSD","svmLin.SensSD", "svmLin.SpecSD")
  SVM_LIN_PARAM_bestTune <- data.frame(Model = "SVM_L",
                                       Train_dataset = training_set_name[i],
                                       Test_dataset = validation_set_name[j],
                                       Subtype = "Full cohort",
                                       Cohort = opt_cohort,
                                       Dataset = dataset_to_use,
                                       Seed = s,
                                       modelAll_svmLin[[s]]$bestTune)
  colnames(SVM_LIN_PARAM_bestTune) <- c("Model", "Train_dataset", "Test_dataset", "Subtype", "Cohort", 
                                        "Dataset", "Seed", "bestTune.C")
  OPTIMIZED_svmL_per_outer <- bind_rows(SVM_LIN_PARAM_resampling,SVM_LIN_PARAM_bestTune)
  
  
  SVM_RAD_PARAM_resampling <- data.frame(Model = "SVM_R",
                                         Train_dataset = training_set_name[i],
                                         Test_dataset = validation_set_name[j],
                                         Subtype = "Full cohort",
                                         Cohort = opt_cohort,
                                         Dataset = dataset_to_use,
                                         Seed = s,
                                         modelAll_svmRad[[s]]$results)
  colnames(SVM_RAD_PARAM_resampling) <- c("Model", "Train_dataset", "Test_dataset", "Subtype", "Cohort", 
                                          "Dataset", "Seed", "svmRad.sigma", "svmRad.C","svmRad.ROC",
                                          "svmRad.Sens","svmRad.Spec","svmRad.ROCSD","svmRad.SensSD", "svmRad.SpecSD")
  SVM_RAD_PARAM_bestTune <- data.frame(Model = "SVM_R",
                                       Train_dataset = training_set_name[i],
                                       Test_dataset = validation_set_name[j],
                                       Subtype = "Full cohort",
                                       Cohort = opt_cohort,
                                       Dataset = dataset_to_use,
                                       Seed = s,
                                       modelAll_svmRad[[s]]$bestTune)
  colnames(SVM_RAD_PARAM_bestTune) <- c("Model", "Train_dataset", "Test_dataset", "Subtype", "Cohort", 
                                        "Dataset", "Seed", "bestTune.sigma", "bestTune.C")
  OPTIMIZED_svmR_per_outer <- bind_rows(SVM_RAD_PARAM_resampling,SVM_RAD_PARAM_bestTune)
  
  
  SVM_POLY_PARAM_resampling <- data.frame(Model = "SVM_P",
                                          Train_dataset = training_set_name[i],
                                          Test_dataset = validation_set_name[j],
                                          Subtype = "Full cohort",
                                          Cohort = opt_cohort,
                                          Dataset = dataset_to_use,
                                          Seed = s,
                                          modelAll_svmPoly[[s]]$results)
  colnames(SVM_POLY_PARAM_resampling) <- c("Model", "Train_dataset", "Test_dataset", "Subtype", "Cohort", 
                                           "Dataset", "Seed", "svmPoly.degree", "svmPoly.scale",
                                           "svmPoly.C","svmPoly.ROC", "svmPoly.Sens", "svmPoly.Spec",
                                           "svmPoly.ROCSD","svmPoly.SensSD", "svmPoly.SpecSD")
  SVM_POLY_PARAM_bestTune <- data.frame(Model = "SVM_P",
                                        Train_dataset = training_set_name[i],
                                        Test_dataset = validation_set_name[j],
                                        Subtype = "Full cohort",
                                        Cohort = opt_cohort,
                                        Dataset = dataset_to_use,
                                        Seed = s,
                                        modelAll_svmPoly[[s]]$bestTune)
  colnames(SVM_POLY_PARAM_bestTune) <- c("Model", "Train_dataset", "Test_dataset", "Subtype", "Cohort",
                                         "Dataset", "Seed","bestTune.degree","bestTune.scale", "bestTune.C")
  OPTIMIZED_svmP_per_outer <- bind_rows(SVM_POLY_PARAM_resampling,SVM_POLY_PARAM_bestTune)
  
  OPTIMIZED_svm <- bind_rows(OPTIMIZED_svm, OPTIMIZED_svmP_per_outer, 
                             OPTIMIZED_svmL_per_outer, OPTIMIZED_svmR_per_outer)
}
