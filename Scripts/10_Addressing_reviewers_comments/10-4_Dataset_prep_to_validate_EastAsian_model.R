## ---------------------------
##
## Script name: 0-Dataset_prep_for_ML+PREDICT
##
## Purpose of script: Prepare clinical and gene expression dataset of the MyBrCa cohort for machine learning prediction
##
## Author: Mohamad Hazwan Fikri Khairi
##
## Date Created: 2024-12-12
##
## Copyright (c) Hazwan Fikri, 2024
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes: Keep in mind that one of the things we are excluding is the patient with
##   no grade infromation and patient in stage 4
##
## ---------------------------


# Setting up and initialization -------------------------------------------
# 1. Set working directory
rm(list = ls())    # Clear all variables in the environment
gc()    # Garbage cleaning

# 2. Set preferrables
options(scipen = 6, digits = 4)    # view outputs in non-scientific notation

# 3. Load packages
library(dplyr)
library(tidyverse)
library(limma)
library(edgeR)
library(openxlsx)

# 4. Load functions into memory
subset_early_cancer <- function(df) {
  # Subset for ER positive patients in early stages
  early_cancer <- subset(df, Stage1 == 0 | Stage1 == 1 | Stage1 == 2)
  
  # Check for non-missing size and size not equal to 0
  early_cancer <- subset(early_cancer, !is.na(Size1) & Size1 != 0)
  
  # Convert size column to numeric (if not already)
  early_cancer[["Size1"]] <- as.numeric(early_cancer[["Size1"]])
  
  # Subset for tumor size <= 5
  early_cancer <- subset(early_cancer, Size1 <= 5)
  
  return(early_cancer)
}

# 5. Define configurables (hard-coded variables)
prognosis_cutoff <- 10
geneset_pattern = "^GenesWell|^Chengetal"


# Load and clean MyBrCa dataset -------------------------------------------
# 1. Because we need the latest cleaned dataset with treatment information, we take it from PREDICT validation project folder
# This data set has been cleaned by hazwan in excel
dfMyBrCa <- read.csv2("/home/hazwan/R/hazwan.fikri/prognostic_validation/MyBrCa_Cleaned_Cohort_18062024_w_treatment-excelled.csv",
                      na.strings = c(888,777,'',' ','NA'), sep = ",") #10087

# 2. CLEAN0 - Convert time in days to years
# OS - Time between last followup and first diagnoses in years
# FU - Time between last followup and first interview in years
dfMyBrCa$survival_time_years <- dfMyBrCa$survival_time_days/365.25
dfMyBrCa$FU_time_years <- dfMyBrCa$follow_up_time_days/365.25


# 3. CLEAN1 - Vital status in 1s and 0s
dfMyBrCa$VitalStatus1 <- as.numeric(gsub('Deceased', 1, gsub('Alive', 0, dfMyBrCa$VitalStatus)))


# 4. SUBSET1 - CASES (Only cases, not controls)
dfMyBrCa1 <- subset(dfMyBrCa, Status == "Case")


# 5. SUBSET2 - With known survival data
class(dfMyBrCa1$survival_time_days)
dfMyBrCa2 <- subset(dfMyBrCa1, survival_time_days > 0)


# 6. CLEAN2 - ki67 (cleaned in excel)
unique(dfMyBrCa2$Ki67)
dfMyBrCa2$Ki67 <- as.numeric(dfMyBrCa2$Ki67)

dfMyBrCa2$Ki67[!is.na(dfMyBrCa2$Ki67)] <- ifelse(dfMyBrCa2$Ki67[!is.na(dfMyBrCa2$Ki67)] > 10, 1, 0) # convert into binaries (1=pos; 0=neg)
dfMyBrCa2$Ki67[is.na(dfMyBrCa2$Ki67)] <- 9 # deal with NAs


# 7. CLEAN3 - Grade and Stage 4
table(dfMyBrCa2$Grade1, useNA = "ifany")
table(dfMyBrCa2$Stage1, useNA = "ifany")
dfMyBrCa2$Grade1[is.na(dfMyBrCa2$Grade1)] <- 9

# 7.1 SUBSET - Unknown grade and stage 4
dfMyBrCa2 <- dfMyBrCa2 %>% 
  filter(Grade1 != 9) %>%
  filter(Stage1 != 4)


# 8. CLEAN4 - Treatment data
# Chemotherapy regimen generation (its either 2 or 3 only. THE REST SHOULD BE 0)
unique(dfMyBrCa2$Chemo_adjuvant_Regime_Generation)
dfMyBrCa2$Chemo_adjuvant_Regime_Generation[is.na(dfMyBrCa2$Chemo_adjuvant_Regime_Generation)] <- 0
dfMyBrCa2$Chemo_adjuvant_Regime_Generation <- ifelse(dfMyBrCa2$Chemo_adjuvant_Regime_Generation == 2, 2, 
                                                     ifelse(dfMyBrCa2$Chemo_adjuvant_Regime_Generation == 3, 3, 0))

unique(dfMyBrCa2$Chemo_adjuvant_Regime_Generation)

# Hormone therapy (yes or no), ONLY HORM=1 AND ER=1 MATTERS
unique(dfMyBrCa2$Horm_adjuvant)
dfMyBrCa2$Horm_adjuvant[is.na(dfMyBrCa2$Horm_adjuvant)] <- 9

# Trastuzumab therapy status
unique(dfMyBrCa2$Trastuzumab_adjuvant)
dfMyBrCa2$Trastuzumab_adjuvant[is.na(dfMyBrCa2$Trastuzumab_adjuvant)] <- 9

# Radiation therapy status VALUE=1 AND VALUE=0 MATTER
unique(dfMyBrCa2$Radiation)
dfMyBrCa2$Radiation[is.na(dfMyBrCa2$Radiation)] <- 9


# 9. SUBSET3 - Exclude patients that are still alive with less than 5 years of follow-up (survival time years < 5)
# REMOVE Patients alive with less than 5 years of follow-up (n = 1109)
class(dfMyBrCa2$VitalStatus1)
#dfMyBrCa3 <- subset(dfMyBrCa2, !(survival_time_years <= 5 & VitalStatus1 == 0))
#dfMyBrCa3.1 <- subset(dfMyBrCa2, !(FU_time_years <= 5 & VitalStatus1 == 0)) # 64 more patients dropped

# 10. Save base cohort data to be used in PREDICT validation
dfMyBrCa3 <- subset(dfMyBrCa2, !is.na(PersonID))


# Subset for cancer subtype -----------------------------------------------
# 1. Triple-Negative Breast Cancer (TNBC) - ER-, PR-, HER2-
TNBC <- subset(dfMyBrCa3, HER2_status1 == 0 & 
                 PR_status1 == 0 & 
                 ER_status1 == 0)

# 2. HER2-Enriched (HER2+ only) - HER2+ but ER- and PR-
HER2Pos <- subset(dfMyBrCa3, HER2_status1 == 1 & 
                    ER_status1 == 0 & 
                    PR_status1 == 0)

# 3. HR+/HER2- (ER+ or PR+, but HER2-), ensuring ER and PR are not NA
HRPosHER2Neg <- subset(dfMyBrCa3, HER2_status1 == 0 & 
                         !is.na(ER_status1) & 
                         !is.na(PR_status1) & 
                         (ER_status1 == 1 | PR_status1 == 1))

# 4. HER2+/HR+ (HER2+ and either ER+ or PR+), ensuring ER and PR are not NA
HRPosHER2Pos <- subset(dfMyBrCa3, HER2_status1 == 1 & 
                         !is.na(ER_status1) & 
                         !is.na(PR_status1) & 
                         (ER_status1 == 1 | PR_status1 == 1))

# 5. Unclassified (Cases with missing values in ER, PR, or HER2)
classified_cases <- unique(c(rownames(TNBC), rownames(HER2Pos), rownames(HRPosHER2Neg), rownames(HRPosHER2Pos)))
Unclassified <- subset(dfMyBrCa3, !(rownames(dfMyBrCa3) %in% classified_cases))

# Check if total matches original dataset
total_count <- nrow(TNBC) + nrow(HER2Pos) + nrow(HRPosHER2Neg) + nrow(HRPosHER2Pos) + nrow(Unclassified)

print(paste("Total classified cases:", total_count))
print(paste("Original dataset size:", nrow(dfMyBrCa3)))

# Calculating raw median survival time in all of the cohorts --------------
cohort_list <- list(
  "Full_cohort" = dfMyBrCa3,
  "TNBC" = TNBC,
  "HER2Pos" = HER2Pos,
  "HRPosHER2Neg" = HRPosHER2Neg,
  "HRPosHER2Pos" = HRPosHER2Pos,
  "Unclassified" = Unclassified
)

# Extract the median survival time for each subset
median_survival <- lapply(cohort_list, function(df) {
  if ("survival_time_years" %in% colnames(df)) {
    median(df$survival_time_years, na.rm = TRUE)
  } else {
    NA  # Handle cases where the column might not exist
  }
})

median_survival_table <- data.frame(
  Cohort = names(cohort_list),
  MedianSurvivalTime = unlist(median_survival)
)



# Defining prognosis group in all of the cohort ---------------------------
prognosis_group <- lapply(cohort_list, function(df){
  
  # Subset for "Good" group: Survived for more than GOOD years or survived more than GOOD years with valid NewID
  Good_data <- subset(df, (survival_time_years >= prognosis_cutoff) & !is.na(PersonID))
  Good_data$Prognosis <- "Good"
  
  # Subset for "Bad" group: Deceased within BAD years and VitalStatus1 == 1 (1 means deceased)
  Bad_data <- subset(df, (survival_time_years < prognosis_cutoff & VitalStatus1 == 1) & !is.na(PersonID))
  Bad_data$Prognosis <- "Bad"
  
  # Combine the "Good" and "Bad" data back into one dataframe
  df_combined <- rbind(Good_data, Bad_data)
  
  # Return the updated dataframe with Prognosis column
  return(df_combined)
})


# Count "Good" and "Bad" for each cohort
prognosis_counts <- lapply(prognosis_group, function(df) {
  if ("Prognosis" %in% colnames(df)) {
    table(df$Prognosis)  # Count "Good" and "Bad"
  }
})

prognosis_counts_table <- data.frame()
for (f in names(prognosis_counts)){
  prognosis_counts_table_indv <- data.frame(Subtype = f, Good = prognosis_counts[[f]][2], Bad = prognosis_counts[[f]][1])
  prognosis_counts_table <- rbind(prognosis_counts_table, prognosis_counts_table_indv)
}



# Remove unnecessary columns and rename columns ---------------------------
prognosis_df_header <- c('RNAseq_QC', 'PersonID','AgeDiag1','VitalStatus1','survival_time_days','survival_time_years','Tumour_Project_BATCH',
                         'ER_status1','PR_status1','HER2_status1','Stage1','Grade1','Size1','Regional.node.positive.1','Ki67', "MenoStat", "smokingCurrent",
                         'Chemo_adjuvant_Regime_Generation','Horm_adjuvant','Trastuzumab_adjuvant','Radiation','Prognosis', 'FU_time_years')


prognosis_group_simpler <- lapply(prognosis_group, function(df){
  df <- df[, prognosis_df_header]
  names(df)[names(df) == "PersonID"] <- "New_ID"
  names(df)[names(df) == "Tumour_Project_BATCH"] <- "Batch"
  names(df)[names(df) == "Prognosis"] <- "Prognostic"
  names(df)[names(df) == "ER_status1"] <- "ERstatus"
  names(df)[names(df) == "PR_status1"] <- "PRstatus"
  names(df)[names(df) == "HER2_status1"] <- "HER2status"
  names(df)[names(df) == "Stage1"] <- "Stage"
  names(df)[names(df) == "Grade1"] <- "Grade"
  names(df)[names(df) == "Size1"] <- "Size"
  return(df)
})


# Preparing dataset for machine learning ----------------------------------
all_clean_count <- read.table("/shared/hazwan/moml/Data/MyBrCa_RNAseq_Data/MyBrCa_Batch1_and_2_counts_cleaned.txt",
                              header = T, row.names = 1)
all_clean_count <- as.data.frame(all_clean_count)

# 1. LOOP to subset for all cancer subtypes
for (i in seq_along(prognosis_group_simpler)){
  i = 1
  final_df <- prognosis_group_simpler[[i]]   # Set the current prognosis group as final_df
  final_df <- subset(final_df, RNAseq_QC == "PASS") # Select only those who passes QC
  
  cohort_name <- names(prognosis_group_simpler)[i]  # Use the list's names for cohort identification
  
  # Subset count data to include only subject of interest
  study_patient <- final_df$New_ID
  to_keep <- grep(paste(study_patient, collapse="|"), colnames(all_clean_count), value = T)
  subset_clean_count <- all_clean_count[, to_keep]
  dim(subset_clean_count)
  
  # Extract PersonID from the matching column names
  if (cohort_name == "Early_TNBC"){
    PersonID_cut <- sapply(to_keep, function(x) sub("_.*", "", x))  # Remove suffix after '_'
  } else {
    PersonID_cut <- sapply(to_keep, function(x) sub("(_[A-Za-z0-9]*|[A-Za-z]+)$", "", x))
  }
  
  metadata <- data.frame(
    New_ID = to_keep,  # Full column name from all_clean_count
    PersonID = PersonID_cut, # Extracted base PersonID
    Prognostic = final_df$Prognostic[match(PersonID_cut, final_df$New_ID)],
    Batch = final_df$Batch[match(PersonID_cut, final_df$New_ID)]
  )
  
  metadata <- metadata[, c("New_ID","Prognostic","Batch")]
  
  # 2. LOOP to do for all gene set
  dataset_files <- list.files("Geneset", pattern = "\\.RData$", full.names = FALSE)
  dataset_options <- dataset_files[grep(geneset_pattern, dataset_files)]
  
  for (geneset_used in dataset_options) {
    # Load file into a temporary environment
    tmp_env <- new.env()
    load(file = paste0("Geneset/", geneset_used), envir = tmp_env)
    
    # Extract the gene list (assuming only one object per file)
    gene_object_name <- ls(tmp_env)[1]
    GeneList <- tmp_env[[gene_object_name]]
    
    # Full expression data
    ExprSet <- subset_clean_count[rownames(subset_clean_count) %in% GeneList,]
    ExprSet <- data.frame(t(ExprSet))
    ExprSet <- ExprSet[order(rownames(ExprSet)),]
    
    # Full clinical data
    ClinSetFull <- final_df
    ClinSetFull <- ClinSetFull[order(ClinSetFull$New_ID),]
    
    if (all(metadata$New_ID == rownames(ExprSet))) {
      print(geneset_used)
    } else {
      print("Not all New_IDs match the row names of ExprSet")
    }
    
    # Define new ML.Class variable and keep only important columns
    ClinSetFull$ML.Class <- ifelse(ClinSetFull$Prognostic == 'Good', 'Good_Prognosis','Bad_Prognosis')
    
    # We don't want to use stage (and treatment) but lets keep it for now (we need it for table of patient characteristics)
    variables_to_keep = c('New_ID','ML.Class', 'AgeDiag1','ERstatus','PRstatus','HER2status',
                          'Stage','Grade','Size','Regional.node.positive.1', # 'survival_time_years'
                          "Ki67", "Chemo_adjuvant_Regime_Generation", "Horm_adjuvant", # TREATMENT
                          "Trastuzumab_adjuvant", "Radiation") #TREATMENT 
    
    for (x in variables_to_keep){print (x %in% colnames(ClinSetFull))}
    ClinSetFinal <- ClinSetFull[,variables_to_keep] 
    
    # Merging expression and clinical dataset
    ExprSet_tibbled <- tibble::rownames_to_column(ExprSet, var = "New_ID")
    ML_dataset <- merge(ClinSetFinal, ExprSet_tibbled, by = "New_ID")
    
    # Only keep complete cases 
    num_omitted <- nrow(ML_dataset[!(complete.cases(ML_dataset)), ]) # TWENTY patients missing some information (SIX NOW)
    EXCLUDED_dataset <- ML_dataset[(!complete.cases(ML_dataset)), ]
    
    ML_dataset <- ML_dataset[(complete.cases(ML_dataset)), ] # TWENTY patients missing some information (SIX NOW)
    
    # Rename columns
    colnames(ML_dataset)[1] <- 'Patient.ID'
    colnames(ML_dataset)[3:15] <- c('Diagnosis.Age','ERstatus','PRstatus','HER2status',
                                    'Stage','Grade','Size.cm','Regional.node.positive.1',
                                    "Ki67", "Chemo_adjuvant_Regime_Generation", "Horm_adjuvant", # TREATMENT
                                    "Trastuzumab_adjuvant", "Radiation") # TREATMENT
    
    # Create cohort-specific dir
    output_dir <- paste0("Subsetting_study_cohort/MyBrCa_subset/", cohort_name)
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)  # Create the directory, including parent directories if needed
    }
    
    # Data for all features
    geneset_used <- sub("\\.RData$", "", geneset_used)
    write.csv(ML_dataset, paste0("14_Addressing_reviewers_comments/Dataset_for_model_validation/", 
                                 '/MyBrCa_Prognosis_ML_data_', geneset_used,
                                 ".csv",sep = ""))
    
    # Name and data type of each feature
    ML_features <- data.frame(Features=colnames(ML_dataset), Data='RNA')
    ML_features[1:2,2] <- 'Metadata'
    ML_features[3:15,2] <- 'Clinical'
    write.csv(ML_features, paste0("14_Addressing_reviewers_comments/Dataset_for_model_validation/",
                                  'MyBrCa_Prognosis_ML_Features_', geneset_used,
                                  ".csv",sep = ""))
  } # gene set loop
} # df loop

