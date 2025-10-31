## Load SCANB dataset for ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R -------------
## This code also standardize the column names of the loadad table -------------
## SCAN-B publication : https://www.nature.com/articles/s41523-022-00465-3

# Clinical data from the SCANB cohort
#ClinSetFull <- read.csv(paste0("/shared/hazwan/moml/Data/External_Validation_Cohorts/Scan_B_2021/","SCANB_2021_Clinical_Data.csv"), header=T)
ClinSetFull <- read.xlsx("../Reference_files/External_Validation_Cohorts/Scan_B_2021/SCANB_Oslo_ABiM_2021_Clinical_Data.xlsx", 
                         sheet = "SCANB.9206")

# Survival time in years
ClinSetFull$survival_time_years <- ClinSetFull$survival_time_days/365.25

# Diagnosis Age
ClinSetFull <- ClinSetFull[!is.na(ClinSetFull$Diagnosis.Age), ]

# Size in cm
ClinSetFull$Size.cm <- ClinSetFull$Size.mm/10
ClinSetFull$Size1 <- ClinSetFull$Size.cm
ClinSetFull <- ClinSetFull[!is.na(ClinSetFull$Size1), ]

# Convert HER2, ER, PR status into binaries
ClinSetFull$ER_status1 <- ifelse(ClinSetFull$ER_Status == "Positive", 1, ifelse(ClinSetFull$ER_Status == "Negative", 0 , 9))
ClinSetFull$PR_status1 <- ifelse(ClinSetFull$PR_Status == "Positive", 1, ifelse(ClinSetFull$PR_Status == "Negative", 0 , 9))
ClinSetFull$HER2_status1 <- ifelse(ClinSetFull$HER2_Status == "Positive", 1, ifelse(ClinSetFull$HER2_Status == "Negative", 0 , 9))

# Convert OS to binary
unique(ClinSetFull$Overall.Survival.Status)

# Stage
unique(ClinSetFull$Stage)
ClinSetFull$Stage1 <- ClinSetFull$Stage
ClinSetFull <- ClinSetFull[!is.na(ClinSetFull$Stage1), ]
ClinSetFull <- ClinSetFull %>% filter(Stage1 != 4)

# Grade
unique(ClinSetFull$Grade)
ClinSetFull$Grade[is.na(ClinSetFull$Grade)] <- 9
ClinSetFull <- ClinSetFull %>% filter(Grade != 9)

# Lymph node is taken care of outside of this script

## Treatment data
# Chemotherapy regimen generation (its either 2 or 3 only. THE REST SHOULD BE 0)
unique(ClinSetFull$TreatGroup)
ClinSetFull$Chemo_adjuvant_Regime_Generation <- 0 # NO DRUG DATA

# Hormone therapy (yes or no), ONLY HORM=1 AND ER=1 MATTERS
unique(ClinSetFull$TreatGroup)
ClinSetFull$Horm_adjuvant <- ifelse(ClinSetFull$TreatGroup == "Endo", 1,
                                    ifelse(ClinSetFull$TreatGroup == "ChemoEndo", 1,
                                           ifelse(ClinSetFull$TreatGroup == "ImmuChemoEndo", 1, 0)))
ClinSetFull$Horm_adjuvant[is.na(ClinSetFull$Horm_adjuvant)] <- 9
unique(ClinSetFull$Horm_adjuvant)

# Trastuzumab therapy status
ClinSetFull$Trastuzumab_adjuvant <- 9 # NO DATA

# Radiation therapy status VALUE=1 AND VALUE=0 MATTER
ClinSetFull$Radiation <- 9 # NO DATA


# Rename couple of stuffs so I don't have to change the main script
ClinSetFull$Grade1 <- ClinSetFull$Grade
ClinSetFull$NewID <- ClinSetFull$Patient.ID
ClinSetFull$AgeDiag1 <- ClinSetFull$Diagnosis.Age 
ClinSetFull$VitalStatus1 <- ClinSetFull$Overall.Survival.Status

# Remove redundant variables
ClinSetFull$ER_Status <- NULL
ClinSetFull$PR_Status <- NULL
ClinSetFull$HER2_Status <- NULL
ClinSetFull$Grade <- NULL
ClinSetFull$Patient.ID <- NULL
ClinSetFull$Diagnosis.Age <- NULL
ClinSetFull$Node_positive <- NULL
ClinSetFull$Overall.Survival.Status <- NULL
ClinSetFull$Size.cm <- NULL
