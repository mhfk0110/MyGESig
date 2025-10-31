############################ Clean dataset function ############################
# Usage : Standardize feature names and remove samples with missing clinical data
# Input : 
  ## data_dataframe = main dataset with features measurements
  ## feature_dataframe = dataframe containing feature names and types
  ## cohort_name = string indicating the data source (e.g., "TCGA")

clean_dataset <- function(data_dataframe, feature_dataframe, cohort_name){
  # Fix column names
  # 1) Column elements with "-" gets converted into "." in previous stage, so lets 
  # standardize them
  colnames(data_dataframe) <- gsub("-", ".", colnames(data_dataframe))
  feature_dataframe$Features <- gsub("-", ".", feature_dataframe$Features)
  
  # 2) this removes the leading "X" added by read.csv() on numeric gene names
  colnames(data_dataframe) <- gsub("^X(\\d+)", "\\1", colnames(data_dataframe))
  feature_dataframe$Features <- gsub("^X(\\d+)", "\\1", feature_dataframe$Features)
  
  # This section should be removed after I re-run the whole pipeline
  # with updated dataset (because updated dataset should removed it before it reach this)
  # Remove patients with incomplete information (if any). NA is coded as 
  # 9 for grade and stage, but in TCGA, there are no data for Grade
  if (cohort_name =="TCGA"){
    data_dataframe <- data_dataframe %>% filter(!(Stage == 9))
  } else {
    data_dataframe <- data_dataframe %>% filter(!(Grade == 9 | Stage == 9))
  }
  
  return(list(data = data_dataframe, features = feature_dataframe))
}

############################ Harmonize features function ############################
# Usage : Align training and testing datasets using selected and shared features
# Input : 
  ## training_feature = feature table for training set
  ## testing_feature = feature table for testing set
  ## training_dataframe = full training dataset with features and labels
  ## testing_dataframe = full testing dataset with features and labels
  ## selected_features = vector of selected feature types to keep (e.g., "Gene", "Clinical")

harmonize_features <- function(training_feature, testing_feature, training_dataframe, testing_dataframe, features = selected_features){
  # Extract features that we select previously (whether it is clinical or gene expression or both)
  features_SEL <- training_feature$Features[training_feature$Data %in% features]
  TEST_features_SEL <- testing_feature$Features[testing_feature$Data %in% features]
  
  # Get consensus features
  consensus_feature_SEL <- intersect(features_SEL, TEST_features_SEL)
  
  # Remove treatment data (I only included them just in case I would like to run PREDICT)
  # by the way, lets remove Stage too
  consensus_feature_SEL <- consensus_feature_SEL[!consensus_feature_SEL %in% 
                                                   c("Ki67", "Chemo_adjuvant_Regime_Generation", 
                                                     "Horm_adjuvant", "Trastuzumab_adjuvant", 
                                                     "Radiation","Stage")]
  
  testing_dataframe <- testing_dataframe[,consensus_feature_SEL]
  training_dataframe <- training_dataframe[,consensus_feature_SEL]
  
  # Reorder training_dataframe to match the column order of testing_dataframe
  training_dataframe <- training_dataframe[, colnames(testing_dataframe)]
  
  # Declare factors for outcomes
  training_dataframe$ML.Class <- factor(training_dataframe$ML.Class)
  testing_dataframe$ML.Class <- factor(testing_dataframe$ML.Class)
  
  return(list(training = training_dataframe, testing = testing_dataframe, consensus_features = consensus_feature_SEL))
}

############################ Zero variance function ############################
# Usage : Identify features with zero variance and remove them from data
# Input : Data with all features

custom_zeroVar <- function(data){
  
  ## Check variance summary
  variance_df <-  nearZeroVar(data, saveMetrics = T)
  
  ## Extract features with zero variance
  feats_zeroVariance <- rownames(variance_df)[grep("TRUE",variance_df$zeroVar)]
  
  
  ## Remove features with zero variance (if any)
  ifelse(length(feats_zeroVariance) == 0, 
         data <- data,
         data <- data[,!(colnames(data) == feats_zeroVariance)])
  
  ## Return as list
  return_list <- list(variance_df = variance_df,
                      feats_zeroVariance = feats_zeroVariance,
                      result_data = data)
  return(return_list)
}

############################ Align features after zero-variance removal function ############################
# Usage : Remove zero-variance features and align train/test datasets by shared columns
# Input : 
  ## train_dataframe = training data after preprocessing
  ## test_dataframe = testing data after preprocessing

align_features_after_zeroVar <- function(train_dataframe, test_dataframe) {
  # Check for zero variance features & removes them
  train_clean <- custom_zeroVar(train_dataframe)$result_data # custom_zeroVar needs to be loaded
  test_clean <- custom_zeroVar(test_dataframe)$result_data # custom_zeroVar needs to be loaded
  
  # Get consensus/common features after removal
  common_features <- intersect(colnames(train_clean), colnames(test_clean))
  
  train_clean <- train_clean[, common_features, drop = FALSE]
  test_clean <- test_clean[, common_features, drop = FALSE]
  
  return(list(training = train_clean, testing = test_clean))
}

######################### Data Partition function ##############################
# Usage : Do stratified kfold sampling and split data into train and validation
# Input : 
  ## seed = seed number
  ## data = data with features and outcomes
  ## outcome = column name for outcome
  ## ratio = set ratio for splitting 

custom_dataPartition <- function(seed, data, outcome, ratio){
  ## set seed number
  set.seed(seed)
  
  ## Do stratified kfold sampling 
  data.index <- createDataPartition(factor(data[,outcome]), 
                                    p = ratio, 
                                    list = FALSE)
  
  ## Extract samples based on index
  train <- data[data.index,]
  val  <- data[-data.index,]
  
  ## Return as list
  return_list <- list(index = data.index,
                      data = list(train=train,
                                  val=val))
  return(return_list)
}

######################## Data Normalization function ########################
# Usage : Do normalization on continuous features
# Input : 
  ## data = LIST of data (first element will be used as predictor)
  ## features = column name of continuous features
  ## method = normalization method (zscore / minMax)

custom_featuresNorm <- function(data, features, norm_method) {
  ## Define the normalization method
  if (norm_method == "zscore"){ #if z-score normalization
    method <- c("center", "scale")
  } else if (norm_method == "minMax"){ #if minMax normalization
    method <- "range"
  } else { #stop function if other value imputted
    stop("Invalid normalization method. Only zscore or minMax method allowed")
  }
  
  ## Perform normalization based on the data types (list / vector)
      if (is.list(data[[1]]) == F) { # Data is vector - this part does not work - the i for loop is not implemented correctly
        ### get the range of train data (first element will be used as predictors)
        range <- preProcess(data[[1]][,features],
                            method=method)
        
        ### normalize based on range
        data[[i]][,features] <- predict(range,
                                        data[[i]][,features])
      } else { # Data is list
        range <- vector(mode = "list", length = length(seeds))
        
        ### get the length of first element in the list
        idx = length(data[[1]])
        
        for(s in 1:idx){#for each element in list
          # get the range of train data (first element will be used as predictors)
          range[[s]] <- preProcess(as.data.frame(data[[1]][[s]][,features ,drop = FALSE]), # HAZWAN: as.data.frame( , drop = FALSE)
                                   method=method)
          
          # normalize each element based on range
          for (i in 1:length(data)) {
            data[[i]][[s]][,features] <- predict(range[[s]],
                                                 as.data.frame(data[[i]][[s]][,features, drop = FALSE])) # HAZWAN: as.data.frame( , drop = FALSE)
          }
        }
      }

  ## Return as list
  return_list <- list(range=range,
                      method=method,
                      data=data)
  return(return_list)
}

######################## Probability Predictions function ########################
# Usage : Removes strong correlated features
# Input : ONLY accept data with FEATURES (no other metadata such as outcomes and ID)
  ## type = Accept "train" / "test" as value. If train, no data will be used as prediction
  ##        but the result within the model will be used as output. If test, newdata
  ##        will be used for doing predictions.
  ## model : model used for doing predictions
  ## newdata : a new set of data for performing predictions using model provided. Used if
  ##           type="test".

custom_predictProba <- function(type,model,newdata=0){
  library(caret)
  
  ## If type = train
  if(type=="train"){
    ## For model trained with SBF function
    if (sum(grep("sbf", model$call)) > 0) {
      ### RF Model
      if(sum(grep("rf", model$fit$method)) > 0) { 
        probability <- predict(model$fit$finalModel,
                               type="prob")
      } 
      ### Other Models
      else { 
        probability <- predict(model$fit,
                               type="prob")
      }
    }
    
    ## For model trained with SBF function
    else {
      ### RF Model
      if(sum(grep("rf", model$method)) > 0) { 
        probability <- predict(model$finalModel,
                               type="prob")
      } 
      ### Other Models
      else { 
        probability <- predict(model,
                               type="prob")
      }
    }
  }
  
  ## If type = test
  else if (type=="test"){
    probability <- predict(model, newdata = newdata, type="prob")
  }
  
  ## If invalid input
  else {
    stop("Invalid input for type. Only 'train' or 'test' input are allowed")
  }
  
  ## Return the result
  return(probability)
}

###################### Custom AUC calculation function #######################
# Usage : Calculate and averaged the AUC for multiple set using trapezoid function
# Input : 
  ## threshold : custom threshold to be used for all the set
  ## rocModel : object returned from roc() function in pROC package

custom_aucAverageOLD <- function(threshold, rocModel){
  library(pROC)
  
  ##a) Check number of sets
  setNum = length(rocModel)
  
  ##b) Calculate sensitivity and specificity
  coordNew <- vector(mode = "list", length = setNum)
  coordSens <- vector(mode = "list", length = setNum)#sensitivity
  coordSpec <- vector(mode = "list", length = setNum)#specificity
  
  for (s in 1:setNum) { #for each set
    ### Get new coordinates based on custom threshold
    coordNew[[s]] <- coords(rocModel[[s]], 
                            threshold, 
                            input="threshold", 
                            ret=c("specificity", "sensitivity"))
    
    ### Extract sensitivity and specificity from the coordinates
    coordSens[[s]] <- as.numeric(coordNew[[s]]$sensitivity)
    coordSpec[[s]] <- as.numeric(coordNew[[s]]$specificity)
  }
  
    ### combine each set as data frames
    namesSet <- c(sprintf("set%s",seq(1:setNum)))
    names(coordSens) <- namesSet
    names(coordSpec) <- namesSet
    coordSens <- as.data.frame(coordSens)
    coordSpec <- as.data.frame(coordSpec)
    
    ### Reverse the scores if sens does not starts with 0, spec starts 1 (-Inf)
    reversed_col <- c()
    for (s in 1:setNum) {
      if(coordSens[1,s]==1){
        reversed_col = append(reversed_col,colnames(coordSens[[s]]))#get the col which reversed
        coordSens[,s] <- rev(coordSens[,s])
        coordSpec[,s] <- rev(coordSpec[,s])
      }
    }
    
    ### Calculate average sensitivity and specificity for the set
    coordSens$Avg <- rowSums(coordSens)/setNum
    coordSpec$Avg <- rowSums(coordSpec)/setNum
    
  ## b) Calculate AUC
  aucAvg <- vector(mode = "list", length = setNum)
  
  for (s in 1:setNum) {
    ### Calculate AUC for each set 
    aucAvg[[s]] <- trapz(1-coordSpec[,s], coordSens[,s])
  }
    ### combine each set as data frames
    names(aucAvg) <- namesSet
    aucAvg <- as.data.frame(aucAvg)
    aucAvg$Avg <- trapz(1-coordSpec$Avg, coordSens$Avg)

  ## Return as list
  return_list <- list(set=setNum,
                      coordinate=coordNew,
                      sensitivity=coordSens,
                      specificity=coordSpec,
                      reversed_col=reversed_col,
                      auc=aucAvg)
  return(return_list)
}

############################ Custom Wilcox P-Value function ############################
# Usage : Calculate and averaged the p-value from wilcox test for multiple set
# Input : object returned from wilcox.test() function. Must be in list format. 
#         Each element in list represent each set.

custom_pValAverage <- function(wilcox_data){
  ## Identify the number of sets
  setNum <- length(wilcox_data)
  
  ## Get the p-value for each set from wilcox data
  pVal <- vector(mode = "list", length = setNum)
  for (s in 1:setNum) {
    pVal[[s]] <- wilcox_data[[s]]$p.value
  }
  
  ## Combine as dataframe
  namesSet <- c(sprintf("set%s",seq(1:setNum)))
  names(pVal) <- namesSet
  pVal <- as.data.frame(pVal)
  
  ## Get the average p-Value
  if (length(pVal[,pVal != "NaN"]) == 1) {
    pVal$Avg <- mean(pVal[,pVal != "NaN"])
  } else {
    pVal$Avg <- rowMeans(pVal[,pVal != "NaN"])
  }
  
  ## Return object
  return(pVal)
}

###################### Custom learning_curve_dat function ######################
# Usage : A modified learning_curve_dat function to deal with the lack of $finalModel$obsLevels in svm models
# Input : Same as the regular learning_curve_dat function
learning_curve_dat_MOD <- function(dat,
                               outcome = NULL,
                               proportion = (1:10)/10,
                               test_prop = 0,
                               verbose = TRUE, ...) {
  if(is.null(outcome))
    stop("Please give a character stirng for the outcome column name")
  proportion <- sort(unique(proportion))
  n_size <- length(proportion)
  
  if(test_prop > 0) {
    for_model <- createDataPartition(dat[, outcome], p = 1 - test_prop, list = FALSE)
  } else for_model <- 1:nrow(dat)
  
  n <- length(for_model)
  
  resampled <- vector(mode = "list", length = n_size)
  tested <- if(test_prop > 0) resampled else NULL
  apparent <- resampled
  for(i in seq(along = proportion)) {
    if(verbose) cat("Training for ", round(proportion[i]*100, 1),
                    "% (n = ", floor(n*proportion[i]), ")\n", sep = "")
    in_mod <- if(proportion[i] < 1) sample(for_model, size = floor(n*proportion[i])) else for_model
    mod <- train(x = dat[in_mod, colnames(dat) != outcome, drop = FALSE],
                 y = dat[in_mod, outcome],
                 ...)
    if (mod$control$method == "none")
      stop("`learning_curve_dat` uses resampling so please choose a value of ",
           "`method` that is not 'none'", call. = FALSE)
    
    if(i == 1) perf_names <- mod$perfNames
    resampled[[i]] <- merge(mod$resample, mod$bestTune)
    resampled[[i]]$Training_Size <- length(in_mod)
    
    if(test_prop > 0) {
      if(!mod$control$classProbs) {
        test_preds <- extractPrediction(list(model = mod),
                                        testX = dat[-for_model, colnames(dat) != outcome, drop = FALSE],
                                        testY = dat[-for_model, outcome])
      } else {
        test_preds <- extractProb(list(model = mod),
                                  testX = dat[-for_model, colnames(dat) != outcome, drop = FALSE],
                                  testY = dat[-for_model, outcome])
      }
      test_perf <- mod$control$summaryFunction(test_preds, lev = c("Bad_Prognosis","Good_Prognosis")) # EDITED
      test_perf <- as.data.frame(t(test_perf), stringsAsFactors = FALSE)
      test_perf$Training_Size <- length(in_mod)
      tested[[i]] <- test_perf
      try(rm(test_preds, test_perf), silent = TRUE)
    }
    
    if(!mod$control$classProbs) {
      app_preds <- extractPrediction(list(model = mod),
                                     testX = dat[in_mod, colnames(dat) != outcome, drop = FALSE],
                                     testY = dat[in_mod, outcome])
    } else {
      app_preds <- extractProb(list(model = mod),
                               testX = dat[in_mod, colnames(dat) != outcome, drop = FALSE],
                               testY = dat[in_mod, outcome])
    }
    app_perf <- mod$control$summaryFunction(app_preds, lev = c("Bad_Prognosis","Good_Prognosis")) # EDITED
    app_perf <- as.data.frame(t(app_perf), stringsAsFactors = FALSE)
    app_perf$Training_Size <- length(in_mod)
    apparent[[i]] <- app_perf
    
    try(rm(mod, in_mod, app_preds, app_perf), silent = TRUE)
  }
  
  resampled <- do.call("rbind", resampled)
  resampled <- resampled[, c(perf_names, "Training_Size")]
  resampled$Data <- "Resampling"
  apparent <- do.call("rbind", apparent)
  apparent <- apparent[, c(perf_names, "Training_Size")]
  apparent$Data <- "Training"
  out <- rbind(resampled, apparent)
  if(test_prop > 0) {
    tested <- do.call("rbind", tested)
    tested <- tested[, c(perf_names, "Training_Size")]
    tested$Data <- "Testing"
    out <- rbind(out, tested)
  }
  out
}

###################### Custom AUC calculation function v2.0 #######################
# Usage : Calculate and averaged the AUC for multiple set using trapezoid function AND RETURN A LOT OF OTHER STUFFS
# Input : 
  # threshold : custom threshold to be used for all the set
  # rocModel : object returned from roc() function in pROC package

custom_aucAverage <- function(threshold, rocModel){
  library(pROC)
  
  ##a) Check number of sets
  setNum = length(rocModel)
  
  ##b) Calculate sensitivity, specificity, accuracy, precision, and recall
  coordNew <- vector(mode = "list", length = setNum)
  coordSens <- vector(mode = "list", length = setNum)#sensitivity
  coordSpec <- vector(mode = "list", length = setNum)#specificity
  coordYouden <- vector(mode = "list", length = setNum)#youden's index
  coordThreshold <- vector(mode = "list", length = setNum)#threshold
  
  for (s in 1:setNum) { #for each set
    ### Get new coordinates based on custom threshold
    coordNew[[s]] <- coords(rocModel[[s]], 
                            threshold, 
                            input="threshold", 
                            ret=c("specificity", "sensitivity", "threshold", "youden")) # instead of just c("specificity", "sensitivity")
    
    ### Extract sensitivity, specificity, accuracy, precision, and recall from the coordinates
    coordSens[[s]] <- as.numeric(coordNew[[s]]$sensitivity)
    coordSpec[[s]] <- as.numeric(coordNew[[s]]$specificity)
    coordYouden[[s]] <- as.numeric(coordNew[[s]]$youden)
    coordThreshold[[s]] <- as.numeric(coordNew[[s]]$threshold)
  }
  
  ### combine each set as data frames
  namesSet <- c(sprintf("set%s",seq(1:setNum)))
  names(coordSens) <- namesSet
  names(coordSpec) <- namesSet
  names(coordYouden) <- namesSet
  names(coordThreshold) <- namesSet
  coordSens <- as.data.frame(coordSens)
  coordSpec <- as.data.frame(coordSpec)
  coordYouden <- as.data.frame(coordYouden)
  coordThreshold <- as.data.frame(coordThreshold)
  
  ### Reverse the scores if sens does not starts with 0, spec starts 1 (-Inf)
  reversed_col <- c()
  for (s in 1:setNum) {
    if(coordSens[1,s]==1){
      reversed_col = append(reversed_col,colnames(coordSens[[s]]))#get the col which reversed
      coordSens[,s] <- rev(coordSens[,s])
      coordSpec[,s] <- rev(coordSpec[,s])
    }
  }
  
  ### Calculate average sensitivity and specificity for the set
  coordSens$Avg <- rowSums(coordSens)/setNum
  coordSpec$Avg <- rowSums(coordSpec)/setNum
  
  ## b) Calculate AUC
  aucAvg <- vector(mode = "list", length = setNum)
  
  for (s in 1:setNum) {
    ### Calculate AUC for each set 
    aucAvg[[s]] <- trapz(1-coordSpec[,s], coordSens[,s])
  }
  ### combine each set as data frames
  names(aucAvg) <- namesSet
  aucAvg <- as.data.frame(aucAvg)
  aucAvg$Avg <- trapz(1-coordSpec$Avg, coordSens$Avg)
  
  ### Determine the optimum threshold that maximize youdens index
  optimumThreshold <- vector(mode = "list", length = setNum)
  
  for (s in 1:setNum) {
    ### Threshold at which Youdens index is the max
    optimumThreshold[[s]] <- threshold[which.max(coordYouden[[s]])]
  }
  ### combine each set as data frames
  names(optimumThreshold) <- namesSet
  optimumThreshold <- as.data.frame(optimumThreshold)
  optimumThreshold$Avg <- rowSums(optimumThreshold)/setNum
  
  ## Return as list
  return_list <- list(set=setNum,
                      coordinate=coordNew,
                      sensitivity=coordSens,
                      specificity=coordSpec,
                      reversed_col=reversed_col,
                      optimumThreshold=optimumThreshold,
                      auc=aucAvg)
  return(return_list)
}


