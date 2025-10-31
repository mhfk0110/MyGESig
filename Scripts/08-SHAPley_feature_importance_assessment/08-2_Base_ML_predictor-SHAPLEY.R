#!/usr/bin/env Rscript

## ---------------------------
##
## Script name: 13.1-Base_ML_predictor.R
##
## Purpose of script: This script perform basic model training to generate ML models
##  for SHAPley computation. IN ADDITION, THIS SCRIPT ADDS A VARIABLE TO BE USED AS CONTROL VARIABLE
##
## Author: Hazwan Fikri
##
## Date Created: 2025-07-03
##
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes:
##
## ---------------------------

# Setting up and initialization -------------------------------------------
# 1. Set working directory
#rm(list = ls())    # Clear all variables in the environment
#gc()    # Garbage cleaning
#setwd("/home/hazwan/R/hazwan.fikri/moml")

# 2. Set preferrables
options(scipen = 6, digits = 4) # view outputs in non-scientific notation

# 3. Load packages
library(dplyr) # data manipulation
library(plyr) # data manipulation
library(caret) # ML models & other functions
library(splitTools) # data partition
library(pROC) # for AUC calculations
library(randomForest) # ML model
library(caTools) # trapz function
library(openxlsx) # for results saving 

# 4. Load functions into memory
source("Putri_functions.R")

# ------------------ START ------------------
for (dataset_to_use_simplified in dataset_options) {
  
  print(paste("Running script for dataset:", dataset_to_use_simplified))
  
  #---- LOADING DATASET ----
  #a) LOAD TRAINING DATA
  data_ALL <- read.csv(paste0("Subsetting_study_cohort/MyBrCa_subset/", opt_subtype,
                              "/MyBrCa_Prognosis_ML_data_",
                              dataset_to_use_simplified,"-MyBrCa-PREDICT.csv"),
                       header = T, stringsAsFactors = F, row.names = 1)
  
  featureMeta <- read.csv(paste0("Subsetting_study_cohort/MyBrCa_subset/", opt_subtype,
                                 "/MyBrCa_Prognosis_ML_Features_",
                                 dataset_to_use_simplified,"-MyBrCa-PREDICT.csv"),
                          header = T, stringsAsFactors = F, row.names = 1)
  
  #a) LOAD TEST DATA
  TEST_data_ALL <- read.csv(paste0(path_to_dataset, opt_subtype, "/MyBrCa_Prognosis_ML_data_",
                                   dataset_to_use_simplified,"-",opt_cohort,"-PREDICT.csv",
                                   sep = ""), header = T, stringsAsFactors = F, row.names = 1) 
  
  TEST_featureMeta <- read.csv(paste0(path_to_dataset, opt_subtype, "/MyBrCa_Prognosis_ML_Features_",
                                      dataset_to_use_simplified,"-",opt_cohort,"-PREDICT.csv",
                                      sep = ""), header = T, stringsAsFactors = F, row.names = 1)
  
  # DATASET CLEANING --------------------------------------------------------
  # Perform a final round of cleaning
  data_ALL <- clean_dataset(data_ALL, featureMeta, opt_cohort)$data
  featureMeta <- clean_dataset(data_ALL, featureMeta, opt_cohort)$features
  
  TEST_data_ALL <- clean_dataset(TEST_data_ALL, TEST_featureMeta, opt_cohort)$data
  TEST_featureMeta <- clean_dataset(TEST_data_ALL, TEST_featureMeta, opt_cohort)$features
  
  # HARMONIZE FEATURES TO BE USED FOR CROSS-COHORT PREDICTION -------------
  # Across two different cohorts, there are features (gene or clinical information)
  # that are unavailable. So for cross-cohort prediction, we take consensus
  harmonized_dataset <- harmonize_features(training_feature = featureMeta, testing_feature = TEST_featureMeta, 
                                           training_dataframe = data_ALL, testing_dataframe = TEST_data_ALL)
  
  data_SEL <- harmonized_dataset$training
  TEST_data_SEL <- harmonized_dataset$testing
  consensus_feature_SEL <- harmonized_dataset$consensus_features
  
  # REMOVE ZERO-VARIANCE FEATURE --------------------------------------------
  # I use a wrapper function to help custom_zeroVar() to (again) standardize the features
  # used in training and testing after removing zero-variance features
  data_SEL <- align_features_after_zeroVar(data_SEL, TEST_data_SEL)$training
  TEST_data_SEL <- align_features_after_zeroVar(data_SEL, TEST_data_SEL)$testing
  
  # ADD CONTROL VARIABLE ----------------------------------------------------
  if (opt_control == T){
    data_SEL$Rando <- sample(1:3, nrow(data_SEL), replace = TRUE)
    TEST_data_SEL$Rando <- sample(1:3, nrow(TEST_data_SEL), replace = TRUE)
  }
  
  # DATA PARTITIONING AND SPLITTING -----------------------------------------
  # Split the data set into training (70%) and validation (30%), in each partition (5). 
  seeds <- c(1:5) #5 sets of data
  train_data_part <- vector(mode = "list", length = length(seeds))
  train_data_all <- vector(mode = "list", length = length(seeds))
  validation_data <- vector(mode = "list", length = length(seeds))
  TEST_data <- vector(mode = "list", length = length(seeds))
  
  # 5 training, validation and test sets for five-fold cross-validation
  for (s in 1:length(seeds)) {
    set.seed(s)
    dataPartition_metafor90TRAIN <- custom_dataPartition(seed = s,
                                                         data = data_SEL,
                                                         outcome = "ML.Class",
                                                         ratio = 0.9) #90:10 split
    
    dataPartition_metafor100TEST <- custom_dataPartition(seed = s,
                                                         data = TEST_data_SEL,
                                                         outcome = "ML.Class",
                                                         ratio = 1.0) #No split
    
    dataPartition_meta <- custom_dataPartition(seed = s,
                                               data = data_SEL,
                                               outcome = "ML.Class",
                                               ratio = 0.7) #70:30 split
    
    train_data_part[[s]] <- dataPartition_meta$data$train
    train_data_all[[s]] <- dataPartition_metafor90TRAIN$data$train
    validation_data[[s]]  <- dataPartition_meta$data$val
    TEST_data[[s]] <- dataPartition_metafor100TEST$data$train
  }
  
  # NOTES[1]: 
  ## a) seed number can be changed at 'seeds'.
  ## b) data splitting ratio can be adjusted at 'ratio' in custom_dataPartition function
  
  # Partial training set or full training set
  train_data <- list()
  train_data[[1]] <- train_data_part # 70% of total MyBrCa dataset
  train_data[[2]] <- train_data_all # Full MyBrCa dataset
  training_set_name <- c('MyBrCa70','MyBrCa90')
  
  # Validation sets used
  val_data <- list()
  val_data[[1]] <- validation_data # 30% of total MyBrCa dataset
  val_data[[2]] <- TEST_data # Full METABRIC/SCANB set
  validation_set_name <- c('MyBrCa30', opt_cohort)
  
  # LOOPS FOR TRAINING AND CV ------------------------------------------------
  for (i in 1:length(train_data)) { # Train on either the whole MyBrCa dataset and then 70% of the MyBrCa dataset
    for (j in 1:length(val_data)) { # Test on either 30% of the MyBrCa dataset or the METABRIC/SCANB dataset
      
      # NORMALIZE CONTINUOUS FEATURES -------------------------------------------
      # The next step is normalizing the features to be used. Only continuous features need to be normalized.
      # IF function to define consensus continuous features between test and training dataset under feature selection
      
      if (opt_features == "RNA") {
        cont_fet <- c(featureMeta$Features[featureMeta$Data == "RNA"])
        TEST_cont_fet <- c(TEST_featureMeta$Features[TEST_featureMeta$Data == "RNA"])
        consensus_cont_fet <- intersect(cont_fet,TEST_cont_fet)
      } else if (opt_features == "Clinical") {
        cont_fet <- c("Size.cm","Diagnosis.Age","Regional.node.positive.1")
        TEST_cont_fet <- c(cont_fet_cohort_specific)
        consensus_cont_fet <- intersect(cont_fet,TEST_cont_fet)
      } else {
        cont_fet <- c("Size.cm","Diagnosis.Age","Regional.node.positive.1",featureMeta$Features[featureMeta$Data == "RNA"])
        TEST_cont_fet <- c(cont_fet_cohort_specific, TEST_featureMeta$Features[TEST_featureMeta$Data == "RNA"])
        consensus_cont_fet <- intersect(cont_fet,TEST_cont_fet)
      }
      
      ls_data_notNorm <- list(train = train_data[[i]],
                              val = val_data[[j]]) # for each seed, combine the training and test dataset for easier processing
      
      normFeats_meta <- custom_featuresNorm(data = ls_data_notNorm, # data must be list
                                            features = consensus_cont_fet, # features to normalize
                                            norm_method = "zscore")
      
      train_data[[i]] <- normFeats_meta$data$train # new (normalized) trining dataset
      val_data[[j]] <- normFeats_meta$data$val # new (normalized) test dataset
      
      
      # NOTES[2] : features for normalization can be changed at 'cont_fet' variable
      
      # Collinearity (or multicollinearity) occurs when two or more predictor variables in a model are highly correlated.
      
      
      
      # COLLINEARITY REMOVAL ----------------------------------------------------
      # Collinearity (or multicollinearity) occurs when two or more predictor variables in a model are highly correlated.
      
      corr <- vector(mode = "list", length = length(seeds)) # empty list to store highly correlated feature
      highlyCorDescr <- vector(mode = "list", length = length(seeds)) # empty list to store highly correlated feature
      
      # Create duplicate sets train_data_final and val_Data_final so the original train_data and val_data are untouched
      train_data_final <- train_data 
      val_data_final <- val_data
      # If not done, the 1st loop will result in an error as it cannot index the 2nd, still completed val_data using the truncated train_data
      
      for (s in 1:length(seeds)) {
        # Find highly correlated features (only include features, no other metadata)
        corr[[s]] <- cor(train_data[[i]][[s]][,-c(1:2)]) #pearson correlation
        highlyCorDescr[[s]] <- findCorrelation(corr[[s]], 
                                               cutoff = .8) # returns correlated columns to be removed
        
        # Remove strong correlated features (if any)
        ifelse(length(highlyCorDescr[[s]]) == 0, 
               train_data_final[[i]][[s]] <- train_data[[i]][[s]],
               train_data_final[[i]][[s]] <- train_data[[i]][[s]][,-c(highlyCorDescr[[s]]+2)])
        ifelse(length(highlyCorDescr[[s]]) == 0, 
               val_data_final[[j]][[s]] <- val_data[[j]][[s]],
               val_data_final[[j]][[s]] <- val_data[[j]][[s]][,-c(highlyCorDescr[[s]]+2)])
      }
      
      
      # NOTES[3] : 
      ## a) Pearson correlation cutoff can be change at 'cutoff' in findCorrelation function
      ## b) check if correlated features is removed correctly (differs based on data)
      
      # SPLITTING FEATURES (X) FROM OUTCOME (Y) ---------------------------------
      # Split data into features and outcomes.
      
      X_train <- vector(mode = "list", length = length(seeds))
      X_val <- vector(mode = "list", length = length(seeds))
      
      Y_train <- vector(mode = "list", length = length(seeds))
      Y_val <- vector(mode = "list", length = length(seeds))
      
      for (s in 1:length(seeds)) {
        # Only features
        X_train[[s]] <- train_data_final[[i]][[s]][,-c(1:2)]
        X_val[[s]] <- val_data_final[[j]][[s]][,-c(1:2)]
        
        # Only outcomes
        Y_train[[s]] <- train_data_final[[i]][[s]][,2]
        Y_val[[s]] <- val_data_final[[j]][[s]][,2]
      }
      
      print(paste("Subtype :",opt_subtype,",Cohort :",opt_cohort))
      print("Beginning to train the model...")
      
      # MODEL BUILDING : LOGISTIC REGRESSION ------------------------------------            
      modelAll_lr <- vector(mode = "list", length = length(seeds)) #to store data associated with the logistic regressions for each of the five datasets
      
      # Cross validation
      trCtrl <- trainControl(method="cv", number=5, #5cv
                             classProbs = T, # True for classification
                             savePrediction = T, # To store predictions metadata
                             summaryFunction=twoClassSummary) 
      
      
      # Fit the model
      for (s in 1:length(seeds)) {
        ## Selected variables
        set.seed(0)
        modelAll_lr[[s]] <- train(ML.Class~., #outcome
                                  data = train_data_final[[i]][[s]][,-1], #data
                                  method = "glm",
                                  family="binomial",
                                  trControl = trCtrl,
                                  metric = "ROC") #can change to other metric
      }
      print(paste("Subtype :",opt_subtype,",Cohort :",opt_cohort,"| Training LR: done"))
      
      # NOTES[4] : fold number for cross validation can be change at 'number' in trainControl function
      
      # MODEL BUILDING : RANDOM FOREST ------------------------------------------
      modelAll_rf <- vector(mode = "list", length = length(seeds))
      
      # Cross validation
      trCtrl <- trainControl(method="cv", number=5,
                             classProbs = T,savePrediction = T, 
                             summaryFunction=twoClassSummary) 
      
      # Fit the model
      for (s in 1:length(seeds)) {
        ## Selected variables
        set.seed(0)
        modelAll_rf[[s]] <- train(ML.Class~.,
                                  data = train_data_final[[i]][[s]][,-1],
                                  method = "rf",
                                  ntree=1000, #tree number (need to manually change)
                                  trControl = trCtrl,
                                  metric = "ROC")
      }
      print(paste("Subtype :",opt_subtype,",Cohort :",opt_cohort,"| Training RF: done"))
      
      # NOTES: fold number for cross validation can be change at 'number' in trainControl function
      
      # MODEL BUILDING : SUPPORT VECTOR MACHINE (LINEAR) ------------------------
      modelAll_svmLin <- vector(mode = "list", length = length(seeds))
      
      # Cross validation
      trCtrl <- trainControl(method="cv", number=5,
                             classProbs = T,savePrediction = T, 
                             summaryFunction=twoClassSummary) 
      
      # Fit the model
      for (s in 1:length(seeds)) {
        ## Selected variables
        set.seed(0)
        modelAll_svmLin[[s]] <- train(ML.Class~.,
                                      data = train_data_final[[i]][[s]][,-1],
                                      method = "svmLinear", #SVM linear kernel
                                      trControl = trCtrl,
                                      metric = "ROC")
      }
      print(paste("Subtype :",opt_subtype,",Cohort :",opt_cohort,"| Training SVM-Lin: done"))
      
      # NOTES: fold number for cross validation can be change at 'number' in trainControl function
      
      # MODEL BUILDING : SUPPORT VECTOR MACHINE (RADIAL) ------------------------
      modelAll_svmRad <- vector(mode = "list", length = length(seeds))
      
      # Cross validation
      trCtrl <- trainControl(method="cv", number=5,
                             classProbs = T,savePrediction = T, 
                             summaryFunction=twoClassSummary) 
      
      # Fit the model
      for (s in 1:length(seeds)) {
        ## Selected variables
        set.seed(0)
        modelAll_svmRad[[s]] <- train(ML.Class~.,
                                      data = train_data_final[[i]][[s]][,-1],
                                      method = "svmRadial", #SVM RBF kernel
                                      trControl = trCtrl,
                                      metric = "ROC")
      }
      print(paste("Subtype :",opt_subtype,",Cohort :",opt_cohort,"| Training SVM-Rad: done"))
      
      # NOTES: fold number for cross validation can be change at 'number' in trainControl function
      
      # MODEL BUILDING : SUPPORT VECTOR MACHINE (POLYNOMIAL) ------------------------
      modelAll_svmPoly <- vector(mode = "list", length = length(seeds))
      
      # Cross validation
      trCtrl <- trainControl(method="cv", number=5,
                             classProbs = T,savePrediction = T, 
                             summaryFunction=twoClassSummary) 
      
      # Fit the model
      for (s in 1:length(seeds)) {
        ## Selected variables
        set.seed(0)
        modelAll_svmPoly[[s]] <- train(ML.Class~.,
                                       data = train_data_final[[i]][[s]][,-1],
                                       method = "svmPoly", #SVM Polynomial kernel
                                       trControl = trCtrl,
                                       metric = "ROC")
      }
      print(paste("Subtype :",opt_subtype,",Cohort :",opt_cohort,"| Training SVM-Poly: done"))          
      
      # NOTES: fold number for cross validation can be change at 'number' in trainControl function
      
      # PREDICT USING ENSEMBLE FRAMEWORK ----------------------------------------
      
      #a) Combine models
      modelAll_ALL <- vector(mode = "list", length = length(seeds))
      names_modelALL <- opt_model_tmp
      
      # combine the models by seed number
      for (s in 1:length(seeds)) {
        if (opt_model == "minusLR") {
          modelAll_ALL[[s]] <- list(modelAll_rf[[s]], 
                                    modelAll_svmLin[[s]], 
                                    SVM_Radial=modelAll_svmRad[[s]],
                                    modelAll_svmPoly[[s]])
          names(modelAll_ALL[[s]]) <- names_modelALL
        } else {
          modelAll_ALL[[s]] <- list(modelAll_lr[[s]], 
                                    modelAll_rf[[s]], 
                                    modelAll_svmLin[[s]], 
                                    SVM_Radial=modelAll_svmRad[[s]],
                                    modelAll_svmPoly[[s]])
          names(modelAll_ALL[[s]]) <- names_modelALL
        }
      }
      
      
      #b) Get the probabilities of each prediction 
      probAll_train <- modelAll_ALL #make the base same structure as model 
      probAll_val <- modelAll_ALL 
      
      print(paste("Subtype :",opt_subtype,",Cohort :",opt_cohort,"| Predicting class probabilities"))
      for (s in 1:length(seeds)) { # for each seed
        #a) Get each model prob (predictProba function imported from "functions.R")
        # NOTE: These are the predicted probability that each person has a GOOD PROGNOSIS
        for (m in 1:length(names_modelALL)) { 
          print(paste0("Prediciting (",names_modelALL[m],") ....."))
          probAll_train[[s]][[m]] <- custom_predictProba(type = "train",
                                                         model = modelAll_ALL[[s]][[m]])[,"Good_Prognosis"]
          probAll_val[[s]][[m]] <- custom_predictProba(type = "test",
                                                       model = modelAll_ALL[[s]][[m]],
                                                       newdata = X_val[[s]])[,"Good_Prognosis"]
        }
        
        #b) Combine all into a dataframe
        if (opt_model == "minusLR"){
          probAll_train[[s]]$OVERALL <- data.frame(ID=train_data_final[[i]][[s]]$Patient.ID,
                                                   Actual_Prognosis=Y_train[[s]],
                                                   RF=probAll_train[[s]]$RF,
                                                   SVM_Lin=probAll_train[[s]]$SVM_Linear,
                                                   SVM_Rad=probAll_train[[s]]$SVM_Radial,
                                                   SVM_Poly=probAll_train[[s]]$SVM_Polynomial)
          probAll_val[[s]]$OVERALL <- data.frame(ID=val_data_final[[j]][[s]]$Patient.ID,
                                                 Actual_Prognosis=Y_val[[s]],
                                                 RF=probAll_val[[s]]$RF,
                                                 SVM_Lin=probAll_val[[s]]$SVM_Linear,
                                                 SVM_Rad=probAll_val[[s]]$SVM_Radial,
                                                 SVM_Poly=probAll_val[[s]]$SVM_Polynomial)
        } else {
          probAll_train[[s]]$OVERALL <- data.frame(ID=train_data_final[[i]][[s]]$Patient.ID,
                                                   Actual_Prognosis=Y_train[[s]],
                                                   LR=probAll_train[[s]]$LR,
                                                   RF=probAll_train[[s]]$RF,
                                                   SVM_Lin=probAll_train[[s]]$SVM_Linear,
                                                   SVM_Rad=probAll_train[[s]]$SVM_Radial,
                                                   SVM_Poly=probAll_train[[s]]$SVM_Polynomial)
          probAll_val[[s]]$OVERALL <- data.frame(ID=val_data_final[[j]][[s]]$Patient.ID,
                                                 Actual_Prognosis=Y_val[[s]],
                                                 LR=probAll_val[[s]]$LR,
                                                 RF=probAll_val[[s]]$RF,
                                                 SVM_Lin=probAll_val[[s]]$SVM_Linear,
                                                 SVM_Rad=probAll_val[[s]]$SVM_Radial,
                                                 SVM_Poly=probAll_val[[s]]$SVM_Polynomial)
        }
        
        rownames(probAll_train[[s]]$OVERALL) <- NULL
        rownames(probAll_val[[s]]$OVERALL) <- NULL
        
        #c) SVM Average
        names_SVM <- c("SVM_Lin", "SVM_Rad", "SVM_Poly")
        probAll_train[[s]]$OVERALL$SVM_ALL <- rowMeans(probAll_train[[s]]$OVERALL[,names_SVM])
        probAll_val[[s]]$OVERALL$SVM_ALL <- rowMeans(probAll_val[[s]]$OVERALL[,names_SVM])
        
        #d) LR, RF, SVM Average
        if (opt_model == "minusLR") {
          names_3models <- c("RF", "SVM_ALL")
        } else {
          names_3models <- c("LR", "RF", "SVM_ALL")
        }
        
        probAll_train[[s]]$OVERALL$Avg_ALL <- rowMeans(probAll_train[[s]]$OVERALL[,names_3models])
        probAll_val[[s]]$OVERALL$Avg_ALL <- rowMeans(probAll_val[[s]]$OVERALL[,names_3models])
        
      }
      
    } # VALIDATION LOOP
  } # TRAINING LOOP
} # DATASET LOOP

save.image(paste0("Sessions/13_SHAPley_values/SHAP_",feature_suffix,"_TEMPRun_",geneset_suffix,control_suffix,".RData"))
