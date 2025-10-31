## ---------------------------
##
## Script name: 12.3_ML_prediction_based_on_informativeness_genesets.R
##
## Purpose of script: Run ML prediction for different gene sets for informativeness test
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
## Notes: NA
##   
##
## ---------------------------

#!/usr/bin/env Rscript
##   THIS IS THE LATEST ONE
rm(list=ls())
setwd("/home/hazwan/R/hazwan.fikri/moml")

#---- CONFIGURABLES ----
opt_cohort_selection = c("MyBrCa") # VALUE: MyBrCa, METABRIC, TCGA, SCANB, GSE6532
opt_features = "RNA" # VALUE: Full, RNA, Clinical(EXCEPT TCGA)
opt_model = "minusLR" # VALUE: All, minusLR
opt_dataset = "LASSO-LOOP" # NON-OVERLAPPING, OVERLAPPING, LASSO-LOOP, FIXED-LOOP

subtype = "Full_cohort"
opt_run = "BASIC"

# Packages
library(dplyr) #data manipulation
library(plyr) #data manipulation
library(caret) # ML models
library(splitTools) #data partition
library(pROC) # for AUC calculations
library(randomForest)
library(caTools) #trapz function
library(openxlsx)

source("Putri_functions.R")


#---- INITIATING LIST TO STORE PERFORMANCE METRICS ----
## RESAMPLED AND OPTIMIZED HYPERPARAMETERS FOR EVERY SEEDS
OPTIMIZED_rf <- data.frame()
OPTIMIZED_svm <- data.frame()
TRAIN_ROC_table <- data.frame()
VAL_ROC_table <- data.frame()
PLOT_VAL_ROC <- data.frame()
PLOT_TRAIN_ROC <- data.frame()


## PERFORMANCE RELATED METRICS
TRAIN_dataset_distrib <- data.frame()
VAL_dataset_distrib <- data.frame()
TRAIN_learning_df <- data.frame()


## CLASS PROBABILITIES, AUCs, ROCs, PVALs
TRAIN_PROB_tableAll <- data.frame()
VAL_PROB_tableAll <- data.frame()
ALL_PVAL_table <- data.frame()
ALL_AUC_table <- data.frame()
ALL_CI_table <- data.frame()
THRESHOLD_table <- data.frame()


# ------------------ START ------------------
# Wrap the entire loop in tryCatch to catch any fatal error and save the session
tryCatch({
  
  for (opt_cohort in opt_cohort_selection) {
  #---- DEFINING PARAMETERS BASED ON CONFIGURATION ----
  if (opt_cohort == "MyBrCa") {
    path_to_dataset <- "12_Informativeness_check/MyBrCa_subset/"
    cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age","Regional.node.positive.1")
  } else if (opt_cohort == "METABRIC") {
    path_to_dataset <- "12_Informativeness_check/MyBrCa_subset/"
    cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age","Regional.node.positive.1") # REGIONAL NODE EXAMINED IS NOW CONTINUOUS COMPARED TO PREVIOUSLY SO WE CAN INCLUDE
  } else if (opt_cohort == "SCANB") {
    path_to_dataset <- "12_Informativeness_check/MyBrCa_subset/"
    cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age","Regional.node.positive.1") # REGIONAL NODE EXAMINED IS NOW CONTINUOUS COMPARED TO PREVIOUSLY SO WE CAN INCLUDE 
  } else if (opt_cohort == "TCGA") {
    path_to_dataset <-"12_Informativeness_check/MyBrCa_subset/" # AVAILABLE
    cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age") # REGIONAL NODE IS ONLY ONE AND ZERO
  } else if (opt_cohort == "GSE6532") {
    path_to_dataset <- "/shared/hazwan/moml/Data/External_Validation_Cohorts/GSE6532_Microarray/hazwans/ML_datasets/" # NOT AVAILABLE
    cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age")
  } else {
    print("the variable opt_cohort is not defined correctly")
  }
  
  if (opt_features == "Full") {
    selected_features <- c("Metadata", "Clinical","RNA")
    feature_suffix <- ""
    figure_description <- "Selected feature : Gene expression and Clinical variables"
  } else if (opt_features == "Clinical") {
    selected_features <- c("Metadata", "Clinical")
    feature_suffix <- "-Clinical"
    figure_description <- "Selected feature : Clinical variables"
  } else if (opt_features == "RNA") {
    selected_features <- c("Metadata", "RNA")
    feature_suffix <- "-RNAOnly"
    figure_description <- "Selected feature : Gene expression"
  } else {
    print("the variable opt_features is not defined correctly")
  }
  
  if (opt_model == "All") {
    opt_model_tmp <- c("LR", "RF", "SVM_Linear", "SVM_Radial", "SVM_Polynomial")
    model_suffix <- ""
    names_4model <- c("LR", "RF", "SVM", "ALL")
  } else if (opt_model == "minusLR") {
    opt_model_tmp <- c("RF", "SVM_Linear", "SVM_Radial", "SVM_Polynomial")
    model_suffix <- "-minusLR"
    names_4model <- c("RF", "SVM", "ALL")
  } else {
    print("the variable opt_model is not defined correctly")
  }
  
  if (opt_dataset == "FIXED-LASSO"){
    dataset_options = "FIXED-LASSO"
    dataset_range = 41:54
  } else if (opt_dataset == "OVERLAPPING"){
    dataset_options = "OVERLAPPING"
    dataset_range = 2:40 # Dataset 1 has no gene (lambda is too strong)
  } else if (opt_dataset == "LASSO-LOOP"){
    dataset_options = "LASSO-LOOP"
    dataset_range = 55:63
  }
  
  # ----
  
  for (dataset_to_use_simplified in dataset_range) {
    print(paste("Running script for dataset:", dataset_to_use_simplified))
    
    # DATASET LOAD ------------------------------------------------------------
    #a) LOAD TRAINING DATA
    data_ALL <- read.csv(paste0("12_Informativeness_check/MyBrCa_subset/", subtype,
                                "/MyBrCa_Prognosis_ML_data_",
                                dataset_to_use_simplified,"-MyBrCa.csv"),
                         header = T, stringsAsFactors = F, row.names = 1)
    
    featureMeta <- read.csv(paste0("12_Informativeness_check/MyBrCa_subset/", subtype,
                                   "/MyBrCa_Prognosis_ML_Features_",
                                   dataset_to_use_simplified,"-MyBrCa.csv"),
                            header = T, stringsAsFactors = F, row.names = 1)
    #a) LOAD TEST DATA
    TEST_data_ALL <- read.csv(paste0(path_to_dataset, subtype, "/MyBrCa_Prognosis_ML_data_",
                                     dataset_to_use_simplified,"-",opt_cohort,".csv",
                                     sep = ""), header = T, stringsAsFactors = F, row.names = 1) 
    
    TEST_featureMeta <- read.csv(paste0(path_to_dataset, subtype, "/MyBrCa_Prognosis_ML_Features_",
                                        dataset_to_use_simplified,"-",opt_cohort,".csv",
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
    
    ## DATA PARTITIONING AND SPLITTING -----------------------------------------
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
    ## a) seed number can be changed at 'seeds.
    ## b) data splitting ratio can be adjusted at 'ratio' in custom_dataPartition function
    
    # Partial training set or full training set
    train_data <- list()
    train_data[[1]] <- train_data_part # 70% of total MyBrCa dataset
    train_data[[2]] <- train_data_all # Full MyBrCa dataset
    training_set_name <- c('MyBrCa70','MyBrCa90') # to save in the correct folder later
    
    # Validation sets used
    val_data <- list()
    val_data[[1]] <- validation_data # 30% of total MyBrCa dataset
    val_data[[2]] <- TEST_data # Full METABRIC/SCANB set
    validation_set_name <- c('MyBrCa30', opt_cohort) # to save in the correct folder later
    
    # LOOPS FOR TRAINING AND CV ------------------------------------------------
    for (i in 1:length(train_data)) { # Train on either 90% or 70% of the MyBrCa dataset
      for (j in 1:length(val_data)) { # Test on either 30% of the MyBrCa dataset or the EXTERNAL dataset
        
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
        
        # COLLINEARITY REMOVAL ----------------------------------------------------
        # Collinearity (or multicollinearity) occurs when two or more predictor variables in a model are highly correlated.
        corr <- vector(mode = "list", length = length(seeds)) # empty list to store highly correlated feature
        highlyCorDescr <- vector(mode = "list", length = length(seeds)) # empty list to store highly correlated feature
        
        # Create duplicate sets train_data_final and val_Data_final so the original train_data and val_data are untouched
        # If not done, the 1st loop will result in an error as it cannot index the 2nd, still completed val_data using the truncated train_data
        train_data_final <- train_data 
        val_data_final <- val_data
        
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
        
        print(paste("Subtype :",subtype,",Cohort :",opt_cohort))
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
        
        print(paste("Subtype :",subtype,",Cohort :",opt_cohort,"| Training LR: done"))
        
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
        
        print(paste("Subtype :",subtype,",Cohort :",opt_cohort,"| Training RF: done"))
        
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
        
        print(paste("Subtype :",subtype,",Cohort :",opt_cohort,"| Training SVM-Lin: done"))
        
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
        
        print(paste("Subtype :",subtype,",Cohort :",opt_cohort,"| Training SVM-Rad: done"))
        
        # NOTES: fold number for cross validation can be change at 'number' in trainControl function
        
        # MODEL BUILDING : SUPPORT VECTOR MACHINE (POLYNOMIAL) --------------------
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
        
        print(paste("Subtype :",subtype,",Cohort :",opt_cohort,"| Training SVM-Poly: done"))          
        
        # NOTES: fold number for cross validation can be change at 'number' in trainControl function
        
        # PREDICT USING ENSEMBLE FRAMEWORK ----------------------------------------
        modelAll_ALL <- vector(mode = "list", length = length(seeds))
        names_modelALL <- opt_model_tmp
        
        #a) combine the models by seed number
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
        
        print(paste("Subtype :",subtype,",Cohort :",opt_cohort,"| Predicting class probabilities"))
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
        
        # EVALUATION - ENSEMBLE MODEL : COMPUTING AUROC AND WILCOXON TEST ---------
        # First, we will plot the ROC and get the area under the ROC. The higher the model the better 
        # ROC
        rocAll_train_OVERALL <- vector(mode = "list", length = length(seeds))
        rocAll_val_OVERALL <- vector(mode = "list", length = length(seeds))
        
        print(paste("Subtype :",subtype,",Cohort :",opt_cohort,"| Evaluating performance using ROC as metric"))
        for (s in 1:length(seeds)) {
          rocAll_train_OVERALL[[s]] <- roc(probAll_train[[s]]$OVERALL$Actual_Prognosis,
                                           probAll_train[[s]]$OVERALL$Avg_ALL,
                                           ci = T)
          rocAll_val_OVERALL[[s]] <- roc(probAll_val[[s]]$OVERALL$Actual_Prognosis,
                                         probAll_val[[s]]$OVERALL$Avg_ALL,
                                         ci = T)
          
        }
        
        # AUC
        ## custom_aucAverage only works for multiple sets to get average of the set (if 1 set use the normal roc result)
        ## roc input must be in list where each element in list represent each set/seed (refer tutorial page for details)
        
        ## Threshold (need to define custom threshold, each set usually have different value)
        threshold <- c(-Inf, sort(seq(0,1,.002)), Inf) 
        
        aucAll_train_OVERALL_meta <- custom_aucAverage(threshold=threshold,
                                                       rocModel=rocAll_train_OVERALL)
        aucAll_train_OVERALL <- aucAll_train_OVERALL_meta$auc
        aucAll_val_OVERALL_meta <- custom_aucAverage(threshold=threshold,
                                                     rocModel=rocAll_val_OVERALL)
        aucAll_val_OVERALL <- aucAll_val_OVERALL_meta$auc
        
        
        # Secondly we will use a Wilcox test.
        # Specifically, we test whether the predicted probability that a patient has good survival
        # is significantly different between patients known to have good survival and bad survival. 
        # If the classifier is good, the predicted survival should be significantly different.
        # Those with actually good survival should have a significantly higher predicted probability
        # than those with actually bad survival. 
        
        wilcoxAll_train_OVERALL <- vector(mode = "list", length = length(seeds))
        wilcoxAll_val_OVERALL <- vector(mode = "list", length = length(seeds))
        
        for (s in 1:length(seeds)) {
          ## train
          wilcoxAll_train_OVERALL[[s]] <- wilcox.test(probAll_train[[s]]$OVERALL$Avg_ALL~
                                                        probAll_train[[s]]$OVERALL$Actual_Prognosis)
          
          ## val
          wilcoxAll_val_OVERALL[[s]] <- wilcox.test(probAll_val[[s]]$OVERALL$Avg_ALL~
                                                      probAll_val[[s]]$OVERALL$Actual_Prognosis)
        }
        
        # P-val (based on wilcox)
        ## custom_pValAverage only works for multiple sets to get average of the set (if 1 set use the normal wilcox result)
        ## wilcox input must be in list where each element in list represent each set/seed (refer tutorial page for details)
        
        pValAll_train_OVERALL <- custom_pValAverage(wilcox_data = wilcoxAll_train_OVERALL)
        pValAll_val_OVERALL <- custom_pValAverage(wilcox_data = wilcoxAll_val_OVERALL)
        
        # AUC & P-Val combination   
        aucPvalAll_OVERALL <- list(train=vector(mode = "list", length = length(pValAll_train_OVERALL)),
                                   val=vector(mode = "list", length = length(pValAll_val_OVERALL)))
        
        for (s in 1:length(pValAll_train_OVERALL)) {
          aucPvalAll_OVERALL$train[[s]] <- sprintf("%.2f (p = %s)",
                                                   aucAll_train_OVERALL[,s],
                                                   formatC(pValAll_train_OVERALL[,s], 
                                                           format = "e", 
                                                           digits = 2))
          aucPvalAll_OVERALL$val[[s]] <- sprintf("%.2f (p = %s)",
                                                 aucAll_val_OVERALL[,s],
                                                 formatC(pValAll_val_OVERALL[,s], 
                                                         format = "e", 
                                                         digits = 2))
        }
        
        namesSet <- c(sprintf("set%s",seq(1:length(seeds))),"Avg")
        names(aucPvalAll_OVERALL$train) <- namesSet
        names(aucPvalAll_OVERALL$val) <- namesSet
        aucPvalAll_OVERALL$train <- as.data.frame(aucPvalAll_OVERALL$train)
        aucPvalAll_OVERALL$val <- as.data.frame(aucPvalAll_OVERALL$val)
        
        result_clinical_RNA_OVERALL <- data.frame(train=t(aucPvalAll_OVERALL$train),
                                                  val=t(aucPvalAll_OVERALL$val))
        
        # EVALUATION - INDIVIDUAL MODELS ------------------------------------------
        # Probability
        probAll_train_INDI <- vector(mode = "list", length = length(seeds))
        probAll_val_INDI <- vector(mode = "list", length = length(seeds))
        
        for (s in 1:length(seeds)) {
          if (opt_model == "minusLR") {
            probAll_train_INDI[[s]] <- probAll_train[[s]]$OVERALL[,c("Actual_Prognosis", 
                                                                     "RF", "SVM_ALL", 
                                                                     "Avg_ALL")]
            
            probAll_val_INDI[[s]] <- probAll_val[[s]]$OVERALL[,c("Actual_Prognosis", 
                                                                 "RF", "SVM_ALL", 
                                                                 "Avg_ALL")]  
          } else {
            probAll_train_INDI[[s]] <- probAll_train[[s]]$OVERALL[,c("Actual_Prognosis", "LR", 
                                                                     "RF", "SVM_ALL", 
                                                                     "Avg_ALL")]
            
            probAll_val_INDI[[s]] <- probAll_val[[s]]$OVERALL[,c("Actual_Prognosis", "LR", 
                                                                 "RF", "SVM_ALL", 
                                                                 "Avg_ALL")]  
          }
        }
        
        # ROC
        rocAll_train_INDI <- vector(mode = "list", length = length(names_4model))
        rocAll_val_INDI <- vector(mode = "list", length = length(names_4model))
        names(rocAll_train_INDI) <- names_4model
        names(rocAll_val_INDI) <- names_4model
        
        print(paste("Subtype :",subtype,",Cohort :",opt_cohort,"| Calculating performance for each model"))
        for (m in 1:length(names_4model)) {
          print(paste("Model :", names_modelALL[m]))
          
          ## Create empty list to store roc for each model (for each set)
          rocAll_train_INDI[[m]] <- vector(mode = "list", length = length(seeds))
          rocAll_val_INDI[[m]] <- vector(mode = "list", length = length(seeds))
          
          for (s in 1:length(seeds)) {
            rocAll_train_INDI[[m]][[s]] <- roc(probAll_train_INDI[[s]]$Actual_Prognosis,
                                               probAll_train_INDI[[s]][,m+1],
                                               ci = T)
            rocAll_val_INDI[[m]][[s]] <- roc(probAll_val_INDI[[s]]$Actual_Prognosis,
                                             probAll_val_INDI[[s]][,m+1],
                                             ci = T)
          }
        }
        
        # AUC
        ## custom_aucAverage only works for multiple sets to get average of the set (if 1 set use the normal roc result)
        ## roc input must be in list where each element in list represent each set/seed (refer tutorial page for details)
        
        ## Threshold (need to define custom threshold, each set usually have different value)
        threshold <- c(-Inf, sort(seq(0,1,.002)), Inf) 
        aucAll_train_INDI_meta <- vector(mode = "list", length = length(names_4model))
        aucAll_train_INDI <- vector(mode = "list", length = length(names_4model))
        aucAll_val_INDI_meta <- vector(mode = "list", length = length(names_4model))
        aucAll_val_INDI <- vector(mode = "list", length = length(names_4model))
        
        names(aucAll_train_INDI_meta) <- names_4model
        names(aucAll_train_INDI) <- names_4model
        names(aucAll_val_INDI_meta) <- names_4model
        names(aucAll_val_INDI) <- names_4model
        
        
        for (m in 1:length(names_4model)) {
          #train
          aucAll_train_INDI_meta[[m]] <- custom_aucAverage(threshold=threshold,
                                                           rocModel=rocAll_train_INDI[[m]])
          aucAll_train_INDI[[m]] <- aucAll_train_INDI_meta[[m]]$auc
          
          #val
          aucAll_val_INDI_meta[[m]] <- custom_aucAverage(threshold=threshold,
                                                         rocModel=rocAll_val_INDI[[m]])
          aucAll_val_INDI[[m]] <- aucAll_val_INDI_meta[[m]]$auc
          
        }
        
        # Wilcox Test 
        wilcoxAll_train_INDI <- vector(mode = "list", length = length(names_4model))
        wilcoxAll_val_INDI <- vector(mode = "list", length = length(names_4model))
        names(wilcoxAll_train_INDI) <- names_4model
        names(wilcoxAll_val_INDI) <- names_4model
        
        for (m in 1:length(names_4model)) {
          ## Create empty list to store wilcox for each model (for each set)
          wilcoxAll_train_INDI[[m]] <- vector(mode = "list", length = length(seeds))
          wilcoxAll_val_INDI[[m]] <- vector(mode = "list", length = length(seeds))
          
          for (s in 1:length(seeds)) {
            wilcoxAll_train_INDI[[m]][[s]] <- wilcox.test(probAll_train_INDI[[s]][,m+1]~
                                                            probAll_train_INDI[[s]]$Actual_Prognosis)
            wilcoxAll_val_INDI[[m]][[s]] <- wilcox.test(probAll_val_INDI[[s]][,m+1]~
                                                          probAll_val_INDI[[s]]$Actual_Prognosis)
          }
        }
        
        # P-val (based on wilcox)
        ## custom_pValAverage only works for multiple sets to get average of the set (if 1 set use the normal wilcox result)
        ## wilcox input must be in list where each element in list represent each set/seed (refer tutorial page for details)
        pValAll_train_INDI <- vector(mode = "list", length = length(names_4model))
        pValAll_val_INDI <- vector(mode = "list", length = length(names_4model))
        names(pValAll_train_INDI) <- names_4model
        names(pValAll_val_INDI) <- names_4model
        
        for (m in 1:length(names_4model)) {
          pValAll_train_INDI[[m]] <- custom_pValAverage(wilcox_data = wilcoxAll_train_INDI[[m]])
          pValAll_val_INDI[[m]] <- custom_pValAverage(wilcox_data = wilcoxAll_val_INDI[[m]])
        }
        
        # AUC & P-Val combination   
        aucPvalAll_train_INDI <- vector(mode = "list", length = length(names_4model))
        aucPvalAll_val_INDI <- vector(mode = "list", length = length(names_4model))
        names(aucPvalAll_train_INDI) <- names_4model
        names(aucPvalAll_val_INDI) <- names_4model
        
        for (m in 1:length(names_4model)) {
          ## Create empty list for each model (for each set)
          aucPvalAll_train_INDI[[m]] <- vector(mode = "list", length = length(seeds))
          aucPvalAll_val_INDI[[m]] <- vector(mode = "list", length = length(seeds))
          
          for (s in 1:length(pValAll_train_INDI[[m]])) {
            aucPvalAll_train_INDI[[m]][[s]] <- sprintf("%.2f (p = %s)",
                                                       aucAll_train_INDI[[m]][,s],
                                                       formatC(pValAll_train_INDI[[m]][,s],
                                                               format = "e",
                                                               digits = 2))
            aucPvalAll_val_INDI[[m]][[s]] <- sprintf("%.2f (p = %s)",
                                                     aucAll_val_INDI[[m]][,s],
                                                     formatC(pValAll_val_INDI[[m]][,s],
                                                             format = "e",
                                                             digits = 2))
          }
          
          names(aucPvalAll_train_INDI[[m]]) <- namesSet
          names(aucPvalAll_val_INDI[[m]]) <- namesSet
          aucPvalAll_train_INDI[[m]] <- as.data.frame(aucPvalAll_train_INDI[[m]])
          aucPvalAll_val_INDI[[m]] <- as.data.frame(aucPvalAll_val_INDI[[m]])
        }
        
        aucPvalAll_train_INDI <- Reduce(rbind,aucPvalAll_train_INDI)
        aucPvalAll_train_INDI <- cbind(data=rep("train",nrow(aucPvalAll_train_INDI)),
                                       data.frame(model=names_4model),
                                       aucPvalAll_train_INDI)
        aucPvalAll_val_INDI <- Reduce(rbind,aucPvalAll_val_INDI)
        aucPvalAll_val_INDI <- cbind(data=rep("val",nrow(aucPvalAll_val_INDI)),
                                     data.frame(model=names_4model),
                                     aucPvalAll_val_INDI)
        result_clinical_RNA_INDI <- rbind(aucPvalAll_train_INDI,aucPvalAll_val_INDI)
        
        #---- STEP 9 : CREATING TABLES TO BE SAVED ----
        source("10_Machine_learning_model/HELPER-Create_result_table.R")
        
      } # VALIDATION LOOP
    } # TRAINING LOOP
  } # DATASET LOOP
} # COHORT LOOP
  
  }, error = function(e) {
  # Save the session for troubleshooting/debugging
  save.image(paste0("Sessions/12_Informativeness_test/Stopped_sessions/ERROR_PRED-", 
                    opt_run, "_Run_", opt_dataset, ".RData"))
  message("Error occurred: ", conditionMessage(e))
  stop(e)
  
}) # TRYCATCH BLOCK

# SAVING R SESSIONS FOR TROUBLESHOOTING CONVENIENCE -----------------------
save.image(paste0("Sessions/12_Informativeness_test/PRED-",opt_run,"Run_",opt_dataset,".RData"))

  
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
distribution_wb <- createWorkbook()
distribution_sheets <- c("Class_distribution-train", "Class_distribution-test")
distribution_data <- list(TRAIN_dataset_distrib, VAL_dataset_distrib)

lapply(seq_along(distribution_sheets), function(i) {
  addWorksheet(distribution_wb, distribution_sheets[i])
  writeData(distribution_wb, distribution_sheets[i], distribution_data[[i]])
})

### AUC & PVAL
saveWorkbook(AUC_pval_wb, file = paste0("12_Informativeness_check/TEST_OUTPUT/","MAIN_RESULTS",
                                        model_suffix,
                                        feature_suffix,
                                        "-", dataset_options,
                                        ".xlsx"), overwrite = T)

### ROC
saveWorkbook(ROC_metrics_wb, file = paste0("12_Informativeness_check/TEST_OUTPUT/","ROC_METRICS",
                                           model_suffix,
                                           feature_suffix,
                                           "-", dataset_options,
                                           ".xlsx"), overwrite = T)

### HYPERPARAMETERS
saveWorkbook(hyperparameter_wb, file = paste0("12_Informativeness_check/TEST_OUTPUT/","HYPERPARAMETERS",
                                              model_suffix,
                                              feature_suffix,
                                              "-", dataset_options,
                                              ".xlsx"), overwrite = T)

### DATASET DISTRIBUTION
saveWorkbook(distribution_wb, file = paste0("12_Informativeness_check/TEST_OUTPUT/","CLASS_DISTRIBUTION",
                                            model_suffix,
                                            feature_suffix,
                                            "-", dataset_options,
                                            ".xlsx"), overwrite = T)
