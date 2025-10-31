path_to_test_dataset <- "Subsetting_study_cohort/MyBrCa_subset/"
cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age","Regional.node.positive.1")


if (opt_cohort == "MyBrCa") {
  path_to_test_dataset <- "Data/Processed_dataset/ML_data/"
  cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age","Regional.node.positive.1")
} else if (opt_cohort == "MyBrCa5Year") {
  path_to_test_dataset <- "Data/Processed_dataset/ML_data/5year_prognosis/"
  cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age","Regional.node.positive.1")
} else if (opt_cohort == "METABRIC") {
  path_to_test_dataset <- "Data/Processed_dataset/ML_data/External_dataset/"
  cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age","Regional.node.positive.1") # REGIONAL NODE EXAMINED IS NOW CONTINUOUS COMPARED TO PREVIOUSLY SO WE CAN INCLUDE
} else if (opt_cohort == "SCANB") {
  path_to_test_dataset <- "Data/Processed_dataset/ML_data/External_dataset/"
  cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age","Regional.node.positive.1") # REGIONAL NODE EXAMINED IS NOW CONTINUOUS COMPARED TO PREVIOUSLY SO WE CAN INCLUDE 
} else if (opt_cohort == "TCGA") {
  path_to_test_dataset <-"Data/Processed_dataset/ML_data/External_dataset/" # AVAILABLE
  cont_fet_cohort_specific <- c("Size.cm","Diagnosis.Age") # REGIONAL NODE IS ONLY ONE AND ZERO
} else {
  print("the variable opt_cohort is not defined correctly")
}


if (opt_features == "Full") {
  selected_features <- c("Metadata", "Clinical","RNA")
  feature_suffix <- ""
} else if (opt_features == "Clinical") {
  selected_features <- c("Metadata", "Clinical")
  feature_suffix <- "-Clinical"
} else if (opt_features == "RNA") {
  selected_features <- c("Metadata", "RNA")
  feature_suffix <- "-RNAOnly"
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


if (!exists("opt_run")) {
  directory_str <- ""  # default when opt_run is not defined
} else if (opt_run == "BASIC") {
  directory_str <- ""
} else if (opt_run == "SANITY") {
  directory_str <- "Sanity_test/"
} else if (opt_run == "LEARNING") {
  directory_str <- ""
} else if (opt_run == "BRIER") {
  directory_str <- ""
} else if (opt_run == "5YEAR") {
  directory_str <- "5y_Prognosis/"
} else if (opt_run == "5YEAR_TRAINED") {
  directory_str <- "5y_Prognosis/Trained_on_5year/"
} else {
  print("Run mode is not properly defined")
}


# Defining dataset_options
dataset_files <- list.files("Data/Geneset", pattern = "\\.RData$", full.names = FALSE)
dataset_options <- dataset_files[grep(opt_geneset_pattern, dataset_files)]
dataset_options <- gsub("\\.RData$", "", dataset_options)
