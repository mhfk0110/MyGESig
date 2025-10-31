## ---------------------------
##
## Script name: 11.1-Iterate_learning_and_assess_learning.R
##
## Purpose of script: Iterate model training and prediction across partitioned 
##  training and test dataset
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
## Notes: This script is written by copying parts of the 10.2-ML_predictor+PREDICT.R
##  scripts. It is meant to assess model learning across different dataset sizes.
##  Manual to Brier score calculation: https://search.r-project.org/CRAN/refmans/DescTools/html/BrierScore.html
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
library (DescTools) # calculate Briers score
library(dplyr) #data manipulation
library(plyr) #data manipulation
library(caret) # ML models
library(splitTools) #data partition
library(pROC) # for AUC calculations
library(randomForest)
library(caTools) #trapz function
library(openxlsx)



# 4. Load functions into memory
# source("functions/summarise_data.R") 

# 5. Define configurables (hard-coded variables)
opt_cohort_selection = c("MyBrCa","METABRIC","SCANB") # We should be able to compare curves across different cohort
subtype = "Full_cohort" # Only one subtype
opt_features = "Full" # VALUE: Full, RNA, Clinical
opt_model = "All" # VALUE: All, minusLR
geneset_pattern = "^LASSO_AICc_FULL" #"^LASSO_AICc_FULL" # We select the one with the most consistent AUCs based on prelim

# 6. Defining empty data frames and lists to store results
## BRIERS Score tables
BRIER_DF_TRAIN_ALL <- data_frame()
BRIER_DF_VAL_ALL <- data_frame()


# Running ML prediction and calculate Brier score -------------------------
#----
for (opt_cohort in opt_cohort_selection){
  
  #---- DEFINING PARAMETERS BASED ON CONFIGURATION ----
  if (opt_cohort == "MyBrCa") {
    path_to_dataset <- "Subsetting_study_cohort/MyBrCa_subset/"
  } else if (opt_cohort == "METABRIC") {
    path_to_dataset <- "Subsetting_study_cohort/External_dataset/"
  } else if (opt_cohort == "SCANB") {
    path_to_dataset <- "Subsetting_study_cohort/External_dataset/"
  } else {
    print("the variable opt_cohort is not defined correctly")
  }
  
  
  if (opt_features == "Full") {
    selected_features <- c("Metadata","RNA")
    feature_suffix <- ""
    figure_description <- "Selected feature : Gene expression and Clinical variables"
  } else if (opt_features == "Clinical") {
    selected_features <- c("Metadata")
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
  
  # Defining dataset_options
  dataset_options <- read.csv("Analysis_results/COMPILED_GENELIST_NAMES_20241218.csv", header = F)[[1]]
  dataset_to_use_simplified <- dataset_options[grep(geneset_pattern, dataset_options)]
  
  print(paste("Running script for dataset:", dataset_to_use_simplified, "-",opt_cohort, "-", subtype))
  source("Putri_functions.R")
  source("PREDICTv3_benefit30.R")
  
  #---- LOADING DATASET ----
  #a) LOAD TRAINING DATA
  data_ALL <- read.csv(paste0("Subsetting_study_cohort/MyBrCa_subset/", subtype,
                              "/MyBrCa_Prognosis_ML_data_",
                              dataset_to_use_simplified,"-MyBrCa-PREDICT.csv"),
                       header = T, stringsAsFactors = F, row.names = 1)
  
  featureMeta <- read.csv(paste0("Subsetting_study_cohort/MyBrCa_subset/", subtype,
                                 "/MyBrCa_Prognosis_ML_Features_",
                                 dataset_to_use_simplified,"-MyBrCa-PREDICT.csv"),
                          header = T, stringsAsFactors = F, row.names = 1) 
  
  # gsub to make things work
  colnames(data_ALL) <- gsub("-", ".", colnames(data_ALL))
  featureMeta$Features <- gsub("-", ".", featureMeta$Features)
  
  colnames(data_ALL) <- gsub("^X(\\d+)", "\\1", colnames(data_ALL))
  featureMeta$Features <- gsub("^X(\\d+)", "\\1", featureMeta$Features)
  
  #a) LOAD TEST DATA
  TEST_data_ALL <- read.csv(paste0(path_to_dataset, subtype, "/MyBrCa_Prognosis_ML_data_",
                                   dataset_to_use_simplified,"-",opt_cohort,"-PREDICT.csv",
                                   sep = ""), header = T, stringsAsFactors = F, row.names = 1) 
  
  TEST_featureMeta <- read.csv(paste0(path_to_dataset, subtype, "/MyBrCa_Prognosis_ML_Features_",
                                      dataset_to_use_simplified,"-",opt_cohort,"-PREDICT.csv",
                                      sep = ""), header = T, stringsAsFactors = F, row.names = 1)
  
  # gsub to make things work
  colnames(TEST_data_ALL) <- gsub("-", ".", colnames(TEST_data_ALL))
  TEST_featureMeta$Features <- gsub("-", ".", TEST_featureMeta$Features)
  
  colnames(TEST_data_ALL) <- gsub("^X(\\d+)", "\\1", colnames(TEST_data_ALL))
  TEST_featureMeta$Features <- gsub("^X(\\d+)", "\\1", TEST_featureMeta$Features)
  
  #---- CALCULATING PREDICT'S PROGNOSTIC INDEX ----
  data_ALL$PREDICT.pi <- benefits30(
    age.start.in = data_ALL$Diagnosis.Age,
    screen.in = 2, # 2 IS FOR MISSING DATA
    size.in = data_ALL$Size.cm*10, # SIZE NEEDS TO BE IN MM
    grade.in = data_ALL$Grade,
    nodes.in = data_ALL$Regional.node.positive.1,
    er.in = data_ALL$ERstatus,
    her2.in = data_ALL$HER2status,
    ki67.in = data_ALL$Ki67,
    pr.in = data_ALL$PRstatus,
    generation.in = data_ALL$Chemo_adjuvant_Regime_Generation,
    horm.in = data_ALL$Horm_adjuvant,
    traz.in = data_ALL$Trastuzumab_adjuvant,
    bis.in = 0, # ASSUME 0
    radio.in = data_ALL$Radiation,
    heart.gy.in = 0, # ASSUME 0
    smoker.in = 0 # ASSUME 0
  )$pi
  
  TEST_data_ALL$PREDICT.pi <- benefits30(
    age.start.in = TEST_data_ALL$Diagnosis.Age,
    screen.in = 2, # 2 IS FOR MISSING DATA
    size.in = TEST_data_ALL$Size.cm*10, # SIZE NEEDS TO BE IN MM
    grade.in = TEST_data_ALL$Grade,
    nodes.in = TEST_data_ALL$Regional.node.positive.1,
    er.in = TEST_data_ALL$ERstatus,
    her2.in = TEST_data_ALL$HER2status,
    ki67.in = TEST_data_ALL$Ki67,
    pr.in = TEST_data_ALL$PRstatus,
    generation.in = TEST_data_ALL$Chemo_adjuvant_Regime_Generation,
    horm.in = TEST_data_ALL$Horm_adjuvant,
    traz.in = data_ALL$Trastuzumab_adjuvant,
    bis.in = 0, # ASSUME 0
    radio.in = TEST_data_ALL$Radiation,
    heart.gy.in = 0, # ASSUME 0
    smoker.in = 0 # ASSUME 0
  )$pi
  
  
  #---- SELECT ONLY SELECTED FEATURES AND REMOVE ZERO VARIANCE VARIABLES ----
  features_SEL <- featureMeta$Features[featureMeta$Data %in% selected_features]
  TEST_features_SEL <- TEST_featureMeta$Features[TEST_featureMeta$Data %in% selected_features]
  
  # Take intersect between TRAIN and TEST gene list because their numbers aren't equal
  intersect_features_SEL <- intersect(TEST_features_SEL, features_SEL)
  
  if (opt_features == "RNA"){
    data_SEL <- data_ALL[,intersect_features_SEL]
    TEST_data_SEL <- TEST_data_ALL[,intersect_features_SEL]
  } else {
    data_SEL <- data_ALL[,c(intersect_features_SEL,"PREDICT.pi")]
    TEST_data_SEL <- TEST_data_ALL[,c(intersect_features_SEL,"PREDICT.pi")] 
  }
  
  # Reorder data_SEL to match the column order of TEST_data_SEL
  data_SEL <- data_SEL[, colnames(TEST_data_SEL)]
  
  #b) Declare factors (in this case, outcome)
  data_SEL$ML.Class <- factor(data_SEL$ML.Class)
  TEST_data_SEL$ML.Class <- factor(TEST_data_SEL$ML.Class)
  
  #c) Check for zero variance features & removes them
  zeroVar_meta <- custom_zeroVar(data_SEL) 
  data_SEL <- zeroVar_meta$result_data #data with removed features
  
  TEST_zeroVar_meta <- custom_zeroVar(TEST_data_SEL) 
  TEST_data_SEL <- TEST_zeroVar_meta$result_data #data with removed features
  
  
  #---- STEP 2: Data Partition & Splitting ----
  # Split the data set into training (70%) and validation (30%), in each partition (5). 
  
  seeds <- c(1:5) #5 sets of data
  train.index <- vector(mode = "list", length = length(seeds))
  train_data_part <- vector(mode = "list", length = length(seeds))
  train_data_all <- vector(mode = "list", length = length(seeds))
  validation_data <- vector(mode = "list", length = length(seeds))
  TEST_data <- vector(mode = "list", length = length(seeds))
  
  # 5 training, validation and test sets for five-fold cross-validation
  for (s in 1:length(seeds)) {
    set.seed(s)
    dataPartition_metafor100TRAIN <- custom_dataPartition(seed = s,
                                                          data = data_SEL,
                                                          outcome = "ML.Class",
                                                          ratio = 0.9) #No split
    
    dataPartition_metafor100TEST <- custom_dataPartition(seed = s,
                                                         data = TEST_data_SEL,
                                                         outcome = "ML.Class",
                                                         ratio = 1.0) #No split
    
    dataPartition_meta <- custom_dataPartition(seed = s,
                                               data = data_SEL,
                                               outcome = "ML.Class",
                                               ratio = 0.7) #70/30 split
    train.index[[s]] <- dataPartition_meta$index #index
    train_data_part[[s]] <- dataPartition_meta$data$train
    train_data_all[[s]] <- dataPartition_metafor100TRAIN$data$train
    validation_data[[s]]  <- dataPartition_meta$data$val
    TEST_data[[s]] <- dataPartition_metafor100TEST$data$train
  }
  
  # NOTES[1]: 
  ## a) seed number can be changed at 'seeds.
  ## b) data splitting ratio can be adjusted at 'ratio' in custom_dataPartition function
  
  #---- STEP 2b: Initiate double for loop to run each training set:validation/test set pair ----
  
  # Partial training set or full training set
  train_data <- list()
  train_data[[1]] <- train_data_part # 70% of total MyBrCa dataset
  train_data[[2]] <- train_data_all # 90% of total MyBrCa dataset
  training_set_name <- c('MyBrCa70','MyBrCa90') # to save in the correct folder later
  
  # Validation sets used
  val_data <- list()
  val_data[[1]] <- validation_data # 30% of total MyBrCa dataset
  val_data[[2]] <- TEST_data # Full METABRIC set
  validation_set_name <- c('MyBrCa30', opt_cohort) # to save in the correct folder later
  
  # Make and test ML models
  for (i in 1:length(train_data)) { # Train on either the whole MyBrCa dataset and then 70% of the MyBrCa dataset
    for (j in 1:length(val_data)) { # Test on either 30% of the MyBrCa dataset or the METABRIC dataset
      
      #---- STEP 3: Data normalization (Standardization /Z-score) ----
      # The next step is normalizing the features to be used. Only continuous features need to be normalized.
      # IF function to define consensus continuous features between test and training dataset under feature selection
      
      if (opt_features == "RNA") {
        cont_fet <- c(featureMeta$Features[featureMeta$Data == "RNA"])
        TEST_cont_fet <- c(TEST_featureMeta$Features[TEST_featureMeta$Data == "RNA"])
        consensus_cont_fet <- intersect(cont_fet,TEST_cont_fet)
      } else if (opt_features == "Clinical") {
        consensus_cont_fet <- "PREDICT.pi"
      } else {
        cont_fet <- c("PREDICT.pi", featureMeta$Features[featureMeta$Data == "RNA"])
        TEST_cont_fet <- c("PREDICT.pi", TEST_featureMeta$Features[TEST_featureMeta$Data == "RNA"])
        consensus_cont_fet <- intersect(cont_fet,TEST_cont_fet)
      }
      
      ls_data_notNorm <- list(train = train_data[[i]],
                              val = val_data[[j]]) # for each seed, combine the training and test dataset for easier processing
      
      normFeats_meta <- custom_featuresNorm(data = ls_data_notNorm, # data must be list
                                            features = consensus_cont_fet, # features to normalize
                                            norm_method = "zscore")
      
      train_data[[i]] <- normFeats_meta$data$train # new (normalized) trining dataset
      val_data[[j]] <- normFeats_meta$data$val # new (normalized) test dataset
      
      
      #---- STEP 4: Collinearity removal ----
      # Collinearity (or multicollinearity) occurs when two or more predictor variables in a model are highly correlated.
      corr <- vector(mode = "list", length = length(seeds)) # empty list to store highly correlated feature
      highlyCorDescr <- vector(mode = "list", length = length(seeds)) # empty list to store highly correlated feature
      
      # Create duplicate sets train_data_final and val_Data_final so the original train_data and val_data are untouched
      train_data_final <- train_data 
      val_data_final <- val_data
      # If not done, the 1st loop will result in an error as it cannot index the 2nd, still completed val_data using the truncated train_data
      
      if (opt_features == "Clinical"){
        message("Skipping feature correlation removal because clinical variable is only PROGNOSIS.pi")
      } else {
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
      }
      
      
      #---- STEP 4+1 : ITERATE TRAINING AND PREDICTION INTO DIFFERENT SIZES ----
      nrow_train <- nrow(train_data_final[[i]][[s]])
      nrow_val <- nrow(val_data_final[[j]][[s]])
      
      PERCENTILE_train_data_final <- vector(mode = "list", length = length(seeds))
      PERCENTILE_val_data_final <- vector(mode = "list", length = length(seeds))
      
      for (s in 1:length(seeds)){
        for (percent in 1:10){
          train_subset_size <- round(nrow_train * (percent / 10))
          PERCENTILE_train_data_final[[s]][[percent]] <- train_data_final[[i]][[s]][1:train_subset_size, ]
          
          val_subset_size <- round(nrow_val * (percent / 10))
          PERCENTILE_val_data_final[[s]][[percent]] <- val_data_final[[j]][[s]][1:val_subset_size, ]
        }
      }
      
      
      #---- STEP 5: Data splitting ----
      # Split data into features and outcomes.
      
      X_train <- vector(mode = "list", length = length(seeds))
      X_val <- vector(mode = "list", length = length(seeds))
      
      Y_train <- vector(mode = "list", length = length(seeds))
      Y_val <- vector(mode = "list", length = length(seeds))
      
      for (s in 1:length(seeds)) {
        for (percent in 1:10){
          # Only features
          X_train[[s]][[percent]] <- PERCENTILE_train_data_final[[s]][[percent]][,-c(1:2), drop = FALSE]
          X_val[[s]][[percent]] <- PERCENTILE_val_data_final[[s]][[percent]][,-c(1:2), drop = FALSE]
          
          # Only outcomes
          Y_train[[s]][[percent]] <- PERCENTILE_train_data_final[[s]][[percent]][,2, drop = FALSE]
          Y_val[[s]][[percent]] <- PERCENTILE_val_data_final[[s]][[percent]][,2, drop = FALSE]
        }
      }
      
      
      #---- STEP 6 - Model Building : Logistic Regression ----
      modelAll_lr <- vector(mode = "list", length = length(seeds)) #to store data associated with the logistic regressions for each of the five datasets
      
      # Cross validation
      trCtrl <- trainControl(method="cv", number=5, #5cv
                             classProbs = T, # True for classification
                             savePrediction = T, # To store predictions metadata
                             summaryFunction=twoClassSummary) 
      
      
      # Fit the model
      for (s in 1:length(seeds)) {
        for (percent in 1:10){
          ## Selected variables
          set.seed(0)
          modelAll_lr[[s]][[percent]] <- train(ML.Class~., #outcome
                                    data = PERCENTILE_train_data_final[[s]][[percent]][,-1], #data
                                    method = "glm",
                                    family="binomial",
                                    trControl = trCtrl,
                                    metric = "ROC") #can change to other metric
          print(paste0(s,":done model LR"))
        }
      }
      
      print(paste("Training Logistic Regression: DONE"))
      
      # NOTES[4] : fold number for cross validation can be change at 'number' in trainControl function
      
      #---- STEP 6 - Model Building : Random Forest   ----
      modelAll_rf <- vector(mode = "list", length = length(seeds))
      
      # Cross validation
      trCtrl <- trainControl(method="cv", number=5,
                             classProbs = T,savePrediction = T, 
                             summaryFunction=twoClassSummary) 
      
      # Fit the model
      for (s in 1:length(seeds)) {
        for (percent in 1:10){
          ## Selected variables
          set.seed(0)
          modelAll_rf[[s]][[percent]] <- train(ML.Class~.,
                                    data = PERCENTILE_train_data_final[[s]][[percent]][,-1],
                                    method = "rf",
                                    ntree=1000, #tree number (need to manually change)
                                    trControl = trCtrl,
                                    metric = "ROC")
          print(paste0(s,":done model RF"))
        }
      }
      
      print(paste("Training Random Forest: DONE"))
      
      # NOTES: fold number for cross validation can be change at 'number' in trainControl function
      
      #---- STEP 6 - Model Building : SVM (Linear) ----
      modelAll_svmLin <- vector(mode = "list", length = length(seeds))
      
      # Cross validation
      trCtrl <- trainControl(method="cv", number=5,
                             classProbs = T,savePrediction = T, 
                             summaryFunction=twoClassSummary) 
      
      # Fit the model
      for (s in 1:length(seeds)) {
        for (percent in 1:10){
          ## Selected variables
          set.seed(0)
          modelAll_svmLin[[s]][[percent]] <- train(ML.Class~.,
                                        data = PERCENTILE_train_data_final[[s]][[percent]][,-1],
                                        method = "svmLinear", #SVM linear kernel
                                        trControl = trCtrl,
                                        metric = "ROC")
          print(paste0(s,":done model SVMLin"))
        }
      }
      
      print(paste("Training SVMLinear: DONE"))
      
      # NOTES: fold number for cross validation can be change at 'number' in trainControl function
      
      #---- STEP 6 - Model Building : SVM (Radial) ----
      modelAll_svmRad <- vector(mode = "list", length = length(seeds))
      
      # Cross validation
      trCtrl <- trainControl(method="cv", number=5,
                             classProbs = T,savePrediction = T, 
                             summaryFunction=twoClassSummary) 
      
      # Fit the model
      for (s in 1:length(seeds)) {
        for (percent in 1:10){
          ## Selected variables
          set.seed(0)
          modelAll_svmRad[[s]][[percent]] <- train(ML.Class~.,
                                        data = PERCENTILE_train_data_final[[s]][[percent]][,-1],
                                        method = "svmRadial", #SVM RBF kernel
                                        trControl = trCtrl,
                                        metric = "ROC")
          print(paste0(s,":done model SVMRad"))
        }
      }
      
      print(paste("Training SVMRadial: DONE"))
      
      # NOTES: fold number for cross validation can be change at 'number' in trainControl function
      
      #---- STEP 6 - Model Building : SVM (Polynomial) ----
      modelAll_svmPoly <- vector(mode = "list", length = length(seeds))
      
      # Cross validation
      trCtrl <- trainControl(method="cv", number=5,
                             classProbs = T,savePrediction = T, 
                             summaryFunction=twoClassSummary) 
      
      # Fit the model
      for (s in 1:length(seeds)) {
        for (percent in 1:10){
          ## Selected variables
          set.seed(0)
          modelAll_svmPoly[[s]][[percent]] <- train(ML.Class~.,
                                         data = PERCENTILE_train_data_final[[s]][[percent]][,-1],
                                         method = "svmPoly", #SVM Polynomial kernel
                                         trControl = trCtrl,
                                         metric = "ROC")
          print(paste0(s,":done model SVMPoly"))
        }
      }
      
      print(paste("Training SVMPoly: DONE"))
      
      # NOTES: fold number for cross validation can be change at 'number' in trainControl function
      
      #---- STEP 7 : Ensemble Model Prediction ----
      
      #a) Combine models
      modelAll_ALL <- vector(mode = "list", length = length(seeds))
      names_modelALL <- opt_model_tmp
      
      # combine the models by seed number
      for (s in 1:length(seeds)) {
        for (percent in 1:10){
          if (opt_model == "minusLR") {
            modelAll_ALL[[s]][[percent]] <- list(modelAll_rf[[s]][[percent]], 
                                                 modelAll_svmLin[[s]][[percent]],
                                                 modelAll_svmRad[[s]][[percent]],
                                                 modelAll_svmPoly[[s]][[percent]])
            names(modelAll_ALL[[s]][[percent]]) <- names_modelALL
          } else {
            modelAll_ALL[[s]][[percent]] <- list(modelAll_lr[[s]][[percent]], 
                                                 modelAll_rf[[s]][[percent]], 
                                                 modelAll_svmLin[[s]][[percent]],
                                                 modelAll_svmRad[[s]][[percent]],
                                                 modelAll_svmPoly[[s]][[percent]])
            names(modelAll_ALL[[s]][[percent]]) <- names_modelALL
          }
        }
      }
      
      
      #b) Get the probabilities of each prediction 
      probAll_train <- modelAll_ALL #make the base same structure as model 
      probAll_val <- modelAll_ALL 
      
      for (s in 1:length(seeds)){
        for (percent in 1:10){
          for (m in 1:length(names_modelALL)) { 
            probAll_train[[s]][[percent]][[m]] <- custom_predictProba(type = "train",
                                                                      model = modelAll_ALL[[s]][[percent]][[m]])[,"Good_Prognosis"]
            probAll_val[[s]][[percent]][[m]] <- custom_predictProba(type = "test",
                                                                    model = modelAll_ALL[[s]][[percent]][[m]],
                                                                    newdata = X_val[[s]][[percent]])[,"Good_Prognosis"]
          }
          
          #b) Combine all into a dataframe
          if (opt_model == "minusLR"){
            probAll_train[[s]][[percent]]$OVERALL <- data.frame(ID=PERCENTILE_train_data_final[[s]][[percent]]$Patient.ID,
                                                                Actual_Prognosis=Y_train[[s]][[percent]]$ML.Class,
                                                                RF=probAll_train[[s]][[percent]]$RF,
                                                                SVM_Lin=probAll_train[[s]][[percent]]$SVM_Linear,
                                                                SVM_Rad=probAll_train[[s]][[percent]]$SVM_Radial,
                                                                SVM_Poly=probAll_train[[s]][[percent]]$SVM_Polynomial)
            probAll_val[[s]][[percent]]$OVERALL <- data.frame(ID=PERCENTILE_val_data_final[[s]][[percent]]$Patient.ID,
                                                              Actual_Prognosis=Y_val[[s]][[percent]]$ML.Class,
                                                              RF=probAll_val[[s]][[percent]]$RF,
                                                              SVM_Lin=probAll_val[[s]][[percent]]$SVM_Linear,
                                                              SVM_Rad=probAll_val[[s]][[percent]]$SVM_Radial,
                                                              SVM_Poly=probAll_val[[s]][[percent]]$SVM_Polynomial)
          } else {
            probAll_train[[s]][[percent]]$OVERALL <- data.frame(ID=PERCENTILE_train_data_final[[s]][[percent]]$Patient.ID,
                                                                Actual_Prognosis=Y_train[[s]][[percent]]$ML.Class,
                                                                LR=probAll_train[[s]][[percent]]$LR,
                                                                RF=probAll_train[[s]][[percent]]$RF,
                                                                SVM_Lin=probAll_train[[s]][[percent]]$SVM_Linear,
                                                                SVM_Rad=probAll_train[[s]][[percent]]$SVM_Radial,
                                                                SVM_Poly=probAll_train[[s]][[percent]]$SVM_Polynomial)
            probAll_val[[s]][[percent]]$OVERALL <- data.frame(ID=PERCENTILE_val_data_final[[s]][[percent]]$Patient.ID,
                                                              Actual_Prognosis=Y_val[[s]][[percent]]$ML.Class,
                                                              LR=probAll_val[[s]][[percent]]$LR,
                                                              RF=probAll_val[[s]][[percent]]$RF,
                                                              SVM_Lin=probAll_val[[s]][[percent]]$SVM_Linear,
                                                              SVM_Rad=probAll_val[[s]][[percent]]$SVM_Radial,
                                                              SVM_Poly=probAll_val[[s]][[percent]]$SVM_Polynomial)
          }
          
          rownames(probAll_train[[s]][[percent]]$OVERALL) <- NULL
          rownames(probAll_val[[s]][[percent]]$OVERALL) <- NULL
          
          #c) SVM Average
          names_SVM <- c("SVM_Lin", "SVM_Rad", "SVM_Poly")
          probAll_train[[s]][[percent]]$OVERALL$SVM_ALL <- rowMeans(probAll_train[[s]][[percent]]$OVERALL[,names_SVM])
          probAll_val[[s]][[percent]]$OVERALL$SVM_ALL <- rowMeans(probAll_val[[s]][[percent]]$OVERALL[,names_SVM])
          
          #d) LR, RF, SVM Average
          if (opt_model == "minusLR") {
            names_3models <- c("RF", "SVM_ALL")
          } else {
            names_3models <- c("LR", "RF", "SVM_ALL")
          }
          
          probAll_train[[s]][[percent]]$OVERALL$Avg_ALL <- rowMeans(probAll_train[[s]][[percent]]$OVERALL[,names_3models])
          probAll_val[[s]][[percent]]$OVERALL$Avg_ALL <- rowMeans(probAll_val[[s]][[percent]]$OVERALL[,names_3models])
        }
      } 
      
      #---- STEP 8 : Calculate Brier score ----
      Brier_TRAIN <- vector(mode = "list", length = length(seeds))
      Brier_VAL <- vector(mode = "list", length = length(seeds))
      
      for (s in 1:length(seeds)) {
        Brier_TRAIN[[s]] <- vector(mode = "list", length = 10)  # Pre-allocate for `percent`
        Brier_VAL[[s]] <- vector(mode = "list", length = 10)    # Pre-allocate for `percent`
        
        for (percent in 1:10){
          Brier_TRAIN[[s]][[percent]] <- vector(mode = "list", length = length(names_modelALL))
          Brier_VAL[[s]][[percent]] <- vector(mode = "list", length = length(names_modelALL))
          
          for (m in 1:length(names_modelALL)) {
            train_obs <- ifelse(probAll_train[[s]][[percent]]$OVERALL$Actual_Prognosis == "Good_Prognosis",1,0)
            train_prediction <- probAll_train[[s]][[percent]][[m]]
            
            Brier_TRAIN[[s]][[percent]][[m]] <- BrierScore(train_obs, train_prediction)
            names(Brier_TRAIN[[s]][[percent]])[[m]] <- names_modelALL[[m]]
            
            
            val_obs <- ifelse(probAll_val[[s]][[percent]]$OVERALL$Actual_Prognosis == "Good_Prognosis",1,0)
            val_prediction <- probAll_val[[s]][[percent]][[m]]
            
            Brier_VAL[[s]][[percent]][[m]] <- BrierScore(val_obs, val_prediction)
            names(Brier_VAL[[s]][[percent]])[[m]] <- names_modelALL[[m]]
          } 
        }
      }
      
      
      #---- STEP 9 : Generate dataframe for Brier scores ----
      for (s in 1:length(seeds)) {
        for (percent in 1:10){
          Brier_TRAIN_df <- data.frame(Seed = s,
                                       Percentile = (percent*10),
                                       Cohort = opt_cohort,
                                       Train_dataset = training_set_name[i],
                                       Test_dataset = validation_set_name[j],
                                       LR = Brier_TRAIN[[s]][[percent]]$LR,
                                       RF = Brier_TRAIN[[s]][[percent]]$RF,
                                       SVMLin = Brier_TRAIN[[s]][[percent]]$SVM_Linear,
                                       SVMRad = Brier_TRAIN[[s]][[percent]]$SVM_Radial,
                                       SVMPoly = Brier_TRAIN[[s]][[percent]]$SVM_Polynomial)
          
          Brier_VAL_df <- data.frame(Seed = s,
                                     Percentile = (percent*10),
                                     Cohort = opt_cohort,
                                     Train_dataset = training_set_name[i],
                                     Test_dataset = validation_set_name[j],
                                     LR = Brier_VAL[[s]][[percent]]$LR,
                                     RF = Brier_VAL[[s]][[percent]]$RF,
                                     SVMLin = Brier_VAL[[s]][[percent]]$SVM_Linear,
                                     SVMRad = Brier_VAL[[s]][[percent]]$SVM_Radial,
                                     SVMPoly = Brier_VAL[[s]][[percent]]$SVM_Polynomial)
          
          BRIER_DF_TRAIN_ALL <- bind_rows(BRIER_DF_TRAIN_ALL, Brier_TRAIN_df)
          BRIER_DF_VAL_ALL <- bind_rows(BRIER_DF_VAL_ALL, Brier_VAL_df)
        }
      }
      
    } # VALIDATION LOOP
  } # TRAINING LOOP
} # COHORT LOOP


# Saving results in excel -------------------------------------------------
generalization_wb <- createWorkbook()
addWorksheet(generalization_wb, "TRAINING_BRIER")
addWorksheet(generalization_wb, "VALIDATION_BRIER")

writeData(generalization_wb, "TRAINING_BRIER", BRIER_DF_TRAIN_ALL)
writeData(generalization_wb, "VALIDATION_BRIER", BRIER_DF_VAL_ALL)

saveWorkbook(generalization_wb, file = paste0("MOML_output/MOML_PREDICT/LEARNING",
                                           model_suffix,
                                           feature_suffix,
                                           ".xlsx"), overwrite = T)
