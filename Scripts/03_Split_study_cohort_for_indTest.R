rm(list=ls())

library(caret)
source("Scripts/Utils/ML_functions.R")

opt_subtype = c("Full_cohort") # lets just do in full cohort and not waste time
opt_seeding = c(1:5)
opt_geneset_pattern = "^LASSO_AICc-cutoff10"


dataset_files <- list.files("Data/Geneset", pattern = "\\.RData$", full.names = FALSE)
dataset_options <- dataset_files[grep(opt_geneset_pattern, dataset_files)]
dataset_options <- sub("\\.RData$", "", dataset_options)

for (seeding in opt_seeding){
  for(subtype in opt_subtype){
    # Split MyBrCa ------------------------------------------------------------
    for (geneset_pattern in dataset_options) {
      original.df <- read.csv(paste0("Data/Processed_dataset/ML_data/MyBrCa_Prognosis_ML_data_",geneset_pattern,
                                     "-MyBrCa.csv"), row.names = 1)
      
      dataPartition_meta <- custom_dataPartition(seed = seeding, 
                                                 data = original.df, 
                                                 ratio = 0.7, 
                                                 outcome = "ML.Class")
      
      independent.test <- dataPartition_meta$data$val
      training.dataset <- dataPartition_meta$data$train
      
      path <- paste0("Data/Processed_dataset/ML_data/Splitted_dataset/Seed_",seeding)
      if (!dir.exists(path)) dir.create(path)
      write.csv(independent.test, paste0("Data/Processed_dataset/ML_data/Splitted_dataset/Seed_",seeding,
                                         "/MyBrCa_Prognosis_ML_data_",geneset_pattern,"-MyBrCa-IND.csv"))
      write.csv(training.dataset, paste0("Data/Processed_dataset/ML_data/Splitted_dataset/Seed_",seeding,
                                         "/MyBrCa_Prognosis_ML_data_",geneset_pattern,"-MyBrCa-TRAIN.csv"))
    }  
  }
  
  # Split SCANB -------------------------------------------------------------
  for(subtype in opt_subtype){
    for (geneset_pattern in dataset_options) {
      original.df <- read.csv(paste0("Data/Processed_dataset/ML_data/External_dataset/MyBrCa_Prognosis_ML_data_",
                                     geneset_pattern,"-SCANB.csv"), row.names = 1)
      
      dataPartition_meta <- custom_dataPartition(seed = seeding, 
                                                 data = original.df, 
                                                 ratio = 0.7, 
                                                 outcome = "ML.Class")
      
      independent.test <- dataPartition_meta$data$val
      training.dataset <- dataPartition_meta$data$train
      
      path <- paste0("Data/Processed_dataset/ML_data/Splitted_dataset/Seed_",seeding)
      if (!dir.exists(path)) dir.create(path)
      write.csv(independent.test, paste0("Data/Processed_dataset/ML_data/Splitted_dataset/Seed_",seeding,
                                         "/MyBrCa_Prognosis_ML_data_",geneset_pattern,"-SCANB-IND.csv"))
      write.csv(training.dataset, paste0("Data/Processed_dataset/ML_data/Splitted_dataset/Seed_",seeding,
                                         "/MyBrCa_Prognosis_ML_data_",geneset_pattern,"-SCANB-TRAIN.csv"))
    }  
  }
  
  # Split METABRIC -------------------------------------------------------------
  for(subtype in opt_subtype){
    for (geneset_pattern in dataset_options) {
      original.df <- read.csv(paste0("Data/Processed_dataset/ML_data/External_dataset/MyBrCa_Prognosis_ML_data_",
                                    geneset_pattern,"-METABRIC.csv"), row.names = 1)
      
      dataPartition_meta <- custom_dataPartition(seed = seeding, 
                                                 data = original.df, 
                                                 ratio = 0.7, 
                                                 outcome = "ML.Class")
      
      independent.test <- dataPartition_meta$data$val
      training.dataset <- dataPartition_meta$data$train
      
      path <- paste0("Data/Processed_dataset/ML_data/Splitted_dataset/Seed_",seeding)
      if (!dir.exists(path)) dir.create(path)
      write.csv(independent.test, paste0("Data/Processed_dataset/ML_data/Splitted_dataset/Seed_",seeding,
                                         "/MyBrCa_Prognosis_ML_data_",geneset_pattern,"-METABRIC-IND.csv"))
      write.csv(training.dataset, paste0("Data/Processed_dataset/ML_data/Splitted_dataset/Seed_",seeding,
                                         "/MyBrCa_Prognosis_ML_data_",geneset_pattern,"-METABRIC-TRAIN.csv"))
    }  
  }
}
