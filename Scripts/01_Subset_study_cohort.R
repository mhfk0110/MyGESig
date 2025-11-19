## ---------------------------
##
## Script name: 01_subset_study_cohort.R
##
## Purpose of script: Prepare clinical and gene expression dataset for machine learning prediction
##
## Date Created: 2024-12-12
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
set.seed(1)

# 2. Set preferrables
options(scipen = 6, digits = 4)    # view outputs in non-scientific notation

# 3. Load packages
library(dplyr)
library(tidyverse)
library(limma)
library(edgeR)
library(openxlsx)

# 4. Load functions into memory
# 5. Define configurables (hard-coded variables)
prognosis_cutoff <- 10
geneset_pattern = "^LASSO_AICc-cutof|PAM50|MAMMA|ODX"#"|^LASSO_AICc-median|PAM50|MAMMA|ODX" # "^LASSO_AICc-cutoff|^LASSO_AICc-median|PAM50|MAMMA|ODX"
#geneset_pattern <- "^GenesWell|^Chengetal"


# Load and clean MyBrCa dataset -------------------------------------------
# 1. Because we need the latest cleaned dataset with treatment information, we take it from PREDICT validation project folder
# This data set has been cleaned by hazwan in excel
dfMyBrCa <- read.csv2("../Reference_files//MyBrCa_Cleaned_Cohort_18062024_w_treatment-excelled.csv", na.strings = c(888,777,'',' ','NA'), sep = ",")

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
write.csv(dfMyBrCa3, "../Reference_files/MyBrCa_Cleaned_Cohort_18062024_w_treatment-excelled-cleaned.csv")


# Defining prognosis group in all of the cohort ---------------------------
# Subset for "Good" group: Survived for more than GOOD years or survived more than GOOD years with valid NewID
Good_data <- subset(dfMyBrCa3, (survival_time_years >= prognosis_cutoff) & !is.na(PersonID))
Good_data$Prognosis <- "Good"

# Subset for "Bad" group: Deceased within BAD years and VitalStatus1 == 1 (1 means deceased)
Bad_data <- subset(dfMyBrCa3, (survival_time_years < prognosis_cutoff & VitalStatus1 == 1) & !is.na(PersonID))
Bad_data$Prognosis <- "Bad"

# Combine the "Good" and "Bad" data back into one dataframe
df_combined <- rbind(Good_data, Bad_data)


# Remove unnecessary columns and rename columns ---------------------------
prognosis_df_header <- c('RNAseq_QC', 'PersonID','AgeDiag1','VitalStatus1','survival_time_days','survival_time_years','Tumour_Project_BATCH',
                         'ER_status1','PR_status1','HER2_status1','Stage1','Grade1','Size1','Regional.node.positive.1','Ki67', "MenoStat", "smokingCurrent",
                         'Chemo_adjuvant_Regime_Generation','Horm_adjuvant','Trastuzumab_adjuvant','Radiation','Prognosis', 'FU_time_years')

df_combined <- df_combined[, prognosis_df_header]
names(df_combined)[names(df_combined) == "PersonID"] <- "New_ID"
names(df_combined)[names(df_combined) == "Tumour_Project_BATCH"] <- "Batch"
names(df_combined)[names(df_combined) == "Prognosis"] <- "Prognostic"
names(df_combined)[names(df_combined) == "ER_status1"] <- "ERstatus"
names(df_combined)[names(df_combined) == "PR_status1"] <- "PRstatus"
names(df_combined)[names(df_combined) == "HER2_status1"] <- "HER2status"
names(df_combined)[names(df_combined) == "Stage1"] <- "Stage"
names(df_combined)[names(df_combined) == "Grade1"] <- "Grade"
names(df_combined)[names(df_combined) == "Size1"] <- "Size"


# Preparing dataset for machine learning ----------------------------------
all_clean_count <- read.table("../Reference_files/MyBrCa_Batch1_and_2_counts_cleaned.txt", header = T, row.names = 1)
all_clean_count <- as.data.frame(all_clean_count)

final_df <- df_combined   # Set the current prognosis group as final_df
final_df <- subset(final_df, RNAseq_QC == "PASS") # Select only those who passes QC

# Subset count data to include only subject of interest
study_patient <- final_df$New_ID
to_keep <- grep(paste(study_patient, collapse="|"), colnames(all_clean_count), value = T)
subset_clean_count <- all_clean_count[, to_keep]
dim(subset_clean_count)

# Extract PersonID from the matching column names
PersonID_cut <- sapply(to_keep, function(x) sub("(_[A-Za-z0-9]*|[A-Za-z]+)$", "", x))

metadata <- data.frame(
New_ID = to_keep,  # Full column name from all_clean_count
PersonID = PersonID_cut, # Extracted base PersonID
Prognostic = final_df$Prognostic[match(PersonID_cut, final_df$New_ID)],
Batch = final_df$Batch[match(PersonID_cut, final_df$New_ID)]
)

metadata <- metadata[, c("New_ID","Prognostic","Batch")]

## Voom the expression dataset
# Assigning factors
prognosis_factor <- factor(metadata$Prognostic, levels = c("Good","Bad"))
batch <- factor(metadata$Batch)

# this model matrix means there is no term intercept which is not necessary in
# this sample. Term intercept is the expected mean response when all predictor
# variables are set to zero.
design <- model.matrix(~0 + prognosis_factor + batch)

## Convert my df into DGEList object
dge <- DGEList(counts = subset_clean_count, samples = metadata, group = prognosis_factor)
dim(dge) # 307

# this will filter out genes that are not being expressed in ALL samples over
# ALL condition. Counts per million is considered rather than count (to account for
# the length or sequencing depth or library sizes)
num_gen_before <- dim(dge)
dge_keep <- filterByExpr(dge, group = prognosis_factor)
dge <- dge[dge_keep,,keep.lib.sizes=FALSE]
dim(dge)

# Recreate design matrix
design <- model.matrix(~0 + prognosis_factor + batch)

# Ensure dimensions match
stopifnot(nrow(design) == ncol(dge$counts))

# Voom transformation (Normalize and Voom) ----
# calculate normalization factor
dge <- calcNormFactors(dge)

# Perform Voom transformation to prep dataset for linear modelling
v <- voom(dge, design, plot = T)
voom_result <- v$E

# 2. LOOP to do for all gene set
dataset_files <- list.files("Data/Geneset", pattern = "\\.RData$", full.names = FALSE)
dataset_options <- dataset_files[grep(geneset_pattern, dataset_files)]

for (geneset_used in dataset_options) {
# Load file into a temporary environment
tmp_env <- new.env()
load(file = paste0("Data/Geneset/", geneset_used), envir = tmp_env)

# Extract the gene list (assuming only one object per file)
gene_object_name <- ls(tmp_env)[1]
GeneList <- tmp_env[[gene_object_name]]

# Full expression data
ExprSet <- voom_result[rownames(voom_result) %in% GeneList,]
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

# Save a csv of voomed cleaned counts for Full cohort
voomed_saved <- voom_result[ , ML_dataset$New_ID]
write.csv(voomed_saved, paste0("Data/Processed_dataset/Voomed_subset_cleaned_counts-cutoff=",prognosis_cutoff,".csv"))

# Rename columns
colnames(ML_dataset)[1] <- 'Patient.ID'
colnames(ML_dataset)[3:15] <- c('Diagnosis.Age','ERstatus','PRstatus','HER2status',
                                'Stage','Grade','Size.cm','Regional.node.positive.1',
                                "Ki67", "Chemo_adjuvant_Regime_Generation", "Horm_adjuvant", # TREATMENT
                                "Trastuzumab_adjuvant", "Radiation") # TREATMENT

# Data for all features
geneset_used <- sub("\\.RData$", "", geneset_used)
write.csv(ML_dataset, paste0("Data/Processed_dataset/ML_data/MyBrCa_Prognosis_ML_data_", 
                              geneset_used, "-MyBrCa.csv"), row.names = F)

# Name and data type of each feature
ML_features <- data.frame(Features=colnames(ML_dataset), Data='RNA')
ML_features[1:2,2] <- 'Metadata'
ML_features[3:10,2] <- 'Clinical'
ML_features[11:15,2] <- 'Treatment'
write.csv(ML_features, paste0("Data/Processed_dataset/ML_data/MyBrCa_Prognosis_ML_Features_", 
                              geneset_used, "-MyBrCa.csv"), row.names = F)
} # gene set loop



# Saving the prognosis dataset into a single Excel workbook ---------------
# Create a new workbook
wb <- createWorkbook()
addWorksheet(wb, sheetName = "Full_cohort")  # Add a new sheet with the name
writeData(wb, sheet = "Full_cohort", x = df_combined)  # Write the data to the sheet

# Save the workbook to a file
saveWorkbook(wb, file = paste0("Data/Processed_dataset/MyBrCa_Prognosis_dataset_per_subtype-cutoff=",prognosis_cutoff,".xlsx"), overwrite = TRUE)
