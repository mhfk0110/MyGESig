## ---------------------------
##
## Script name: 0-Dataset_prep_for_ML+PREDICT
##
## Purpose of script: Prepare clinical and gene expression dataset of the independent cohorts for machine learning prediction
##
#### Date Created: 2024-12-12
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
library("tableone")

# 4. Load functions into memory

# 5. Define configurables (hard-coded variables)
dataset <- "METABRIC" # SCANB OR METABRIC OR TCGA
prognosis_cutoff <- 10
opt_geneset_pattern <- c("PAM50","MAMMA","ODX","^LASSO_AICc-cutoff")


# Load and clean the specified validation cohort --------------------------
# 1. Load the specified datasets
if (dataset == "METABRIC"){
  source("Scripts/02-1_Subsetting_external_cohort/1.1-Loading_METABRIC_OS_data.R")
  dfMyBrCa1 <- ClinSetFull
  rm(ClinSetFull)
} else if (dataset == "SCANB"){
  source("Scripts/02-1_Subsetting_external_cohort/2.1-Loading_SCANB_OS_data.R")
  dfMyBrCa1 <- ClinSetFull
  rm(ClinSetFull)
} else if (dataset == "TCGA"){
  source("Scripts/02-1_Subsetting_external_cohort/3.1-Loading_TCGA_OS_data.R")
  dfMyBrCa1 <- ClinSetFull
  rm(ClinSetFull)
}

# 2. SUBSET1 - With known survival data
class(dfMyBrCa1$survival_time_years)
dfMyBrCa2 <- subset(dfMyBrCa1, survival_time_years > 0)
dfMyBrCa2 <- dfMyBrCa2[!is.na(dfMyBrCa2$survival_time_years), ]

# 3. SUBSET2 - Exclude patients that are still alive with less than 5 years of follow-up (survival time years < 5)
class(dfMyBrCa2$VitalStatus1)
dfMyBrCa3 <- subset(dfMyBrCa2, !(survival_time_years <= 5 & VitalStatus1 == 0))

# 4. HANDLING Ki67 STATUS AND THE NUMBER OF REGIONAL NODES positive IN METABRIC AND SCANB
# ki67 (Ki67 needs to be 1 or 0 for ER = 1 or 0, otherwise the coeff = 0)
# Regional node positive needs NOT to be NULL
if (dataset == "METABRIC"){
  dfMyBrCa3$Ki67 <- 9
  
  dfMyBrCa3 <- subset(dfMyBrCa3, !is.na(dfMyBrCa3$Regional.node.positive.1))
} else if (dataset == "SCANB"){
  dfMyBrCa3$Ki67 <- ifelse(dfMyBrCa3$Ki67 == "High", 1, 
                           ifelse(dfMyBrCa3$Ki67 == "Low", 0, 9)) # Ki67 status is determined by local cut-off in SCANB (https://doi.org/10.1038/s41598-022-08210-3)
  dfMyBrCa3$Ki67[is.na(dfMyBrCa3$Ki67)] <- 9
  
  
  dfMyBrCa3$Regional.node.positive.1 <- ifelse(dfMyBrCa3$LN.spec == "1to3", 1,
                                               ifelse(dfMyBrCa3$LN.spec == "4toX", 4, 
                                                      ifelse(dfMyBrCa3$LN.spec  %in% c("N0", "SubMicroMet"), 0, NA))) # Conservative estimation based on LN spec
  dfMyBrCa3 <- subset(dfMyBrCa3, !is.na(dfMyBrCa3$Regional.node.positive.1))
} else if (dataset == "TCGA"){
  dfMyBrCa3$Ki67 <- 9
  
  dfMyBrCa3 <- subset(dfMyBrCa3, !is.na(dfMyBrCa3$Regional.node.positive.1))
}

unique(dfMyBrCa3$Ki67)
unique(dfMyBrCa3$Regional.node.positive.1)


# Defining prognosis group in all of the cohort ---------------------------
# Subset for "Good" group: Survived for more than GOOD years or survived more than GOOD years with valid NewID
Good_data <- subset(dfMyBrCa3, (survival_time_years >= prognosis_cutoff) & !is.na(NewID))
if (nrow(Good_data) > 0) {
  Good_data$Prognosis <- "Good"
}

# Subset for "Bad" group: Deceased within BAD years and VitalStatus1 == 1 (1 means deceased)
Bad_data <- subset(dfMyBrCa3, (survival_time_years < prognosis_cutoff & VitalStatus1 == 1) & !is.na(NewID))
if (nrow(Bad_data) > 0) {
  Bad_data$Prognosis <- "Bad"
}

# Combine the "Good" and "Bad" data back into one dataframe
df_combined <- rbind(Good_data, Bad_data)


# Remove unnecessary columns and rename columns ---------------------------
prognosis_df_header <- c('NewID','AgeDiag1','ER_status1','PR_status1','HER2_status1','Stage1','Grade1','Size1',
                         'Regional.node.positive.1','VitalStatus1', 'Ki67','survival_time_years',
                         'Chemo_adjuvant_Regime_Generation','Horm_adjuvant','Trastuzumab_adjuvant','Radiation', 'Prognosis')

df_combined <- df_combined[, prognosis_df_header]
names(df_combined)[names(df_combined) == "NewID"] <- "New_ID"
names(df_combined)[names(df_combined) == "Prognosis"] <- "Prognostic"
names(df_combined)[names(df_combined) == "ER_status1"] <- "ERstatus"
names(df_combined)[names(df_combined) == "PR_status1"] <- "PRstatus"
names(df_combined)[names(df_combined) == "HER2_status1"] <- "HER2status"
names(df_combined)[names(df_combined) == "Stage1"] <- "Stage"
names(df_combined)[names(df_combined) == "Grade1"] <- "Grade"
names(df_combined)[names(df_combined) == "Size1"] <- "Size"



# Preparing dataset for machine learning ----------------------------------
if (dataset == "METABRIC"){
  source("Scripts/02-1_Subsetting_external_cohort/1.2-Subset_METABRIC_expData.R")
} else if (dataset == "SCANB"){
  source("Scripts/02-1_Subsetting_external_cohort/2.2-Subset_SCANB_expData.R")
} else if (dataset == "TCGA"){
  source("Scripts/02-1_Subsetting_external_cohort/3.2-Loading_TCGA_expData.R")
}
  
for (geneset_pattern in opt_geneset_pattern){
    
  dataset_files <- list.files("Data/Geneset", pattern = "\\.RData$", full.names = FALSE)
  dataset_options <- dataset_files[grep(geneset_pattern, dataset_files)]
  
  for (geneset_used in dataset_options) {
    # Load file into a temporary environment
    tmp_env <- new.env()
    load(file = paste0("Data/Geneset/", geneset_used), envir = tmp_env)
    
    # Extract the gene list (assuming only one object per file)
    gene_object_name <- ls(tmp_env)[1]
    GeneList <- tmp_env[[gene_object_name]]
    
    list_of_unmatched_ID <- list()
    
    # Cohort-specific scripts for converting probeIDs to geneIDs
    if (dataset == "METABRIC"){
      source("Scripts/02-1_Subsetting_external_cohort/1.3-Convert_METABRIC_probeID_to_geneID.R")
    } else if (dataset == "SCANB"){
      source("Scripts/02-1_Subsetting_external_cohort/2.3-Convert_SCANB_geneIDs.R")
    } else if (dataset == "TCGA"){
      source("Scripts/02-1_Subsetting_external_cohort/3.3-Convert_TCGA_geneIDs.R")
    }
  }
} # GENESET LOOP
