## Load METABRIC dataset for ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R ----------
## This code also standardize the column names of the loadad table -------------

# Clinical data from the METABRIC cohort
Clin_Data <- read.csv("../Reference_files/External_Validation_Cohorts/METABRIC/brca_metabric_clinical_data-w-treatment.tsv", 
                        sep="\t", header=T) 

# Overall survival data from the METABRIC cohort
OS_Data <- read.table(paste0("../Reference_files/External_Validation_Cohorts/METABRIC/","KM_Plot__Overall_Survival__(months).txt"), 
                      sep="\t", header=T) 

# Merge Clinical data and Overall survival 
ClinSetFull <- merge(Clin_Data,OS_Data,by='Patient.ID')

# Diagnosis Age
sum(is.na(ClinSetFull$Age.at.Diagnosis))
ClinSetFull <- ClinSetFull[!is.na(ClinSetFull$Age.at.Diagnosis), ]

# Survival time in years
ClinSetFull$survival_time_years <- ClinSetFull$OS_MONTHS/12
ClinSetFull <- ClinSetFull[!is.na(ClinSetFull$survival_time_years), ]

# Tumour size in cm
ClinSetFull$Size1 <- ClinSetFull$Tumor.Size/10
ClinSetFull <- ClinSetFull[!is.na(ClinSetFull$Size1), ]

# Stage (just remove stage 4s and don't remove ones we don't know)
unique(ClinSetFull$Tumor.Stage)
table(ClinSetFull$Tumor.Stage, useNA = "ifany")
ClinSetFull$Stage1 <- ClinSetFull$Tumor.Stage
ClinSetFull$Stage1[is.na(ClinSetFull$Stage1)] <- 9
ClinSetFull <- ClinSetFull %>% 
  filter(Stage1 != 4) %>%
  filter(Stage1 != 9)

unique(ClinSetFull$Stage1)

# Grade
unique(ClinSetFull$Neoplasm.Histologic.Grade)
ClinSetFull$Neoplasm.Histologic.Grade[is.na(ClinSetFull$Neoplasm.Histologic.Grade)] <- 9
ClinSetFull <- ClinSetFull %>% filter(Neoplasm.Histologic.Grade != 9)


# Convert HER2, ER, PR status into binaries
ClinSetFull$ER_status1 <- ifelse(ClinSetFull$ER.Status == "Positive", 1, ifelse(ClinSetFull$ER.Status == "Negative", 0 , 9))
ClinSetFull$PR_status1 <- ifelse(ClinSetFull$PR.Status == "Positive", 1, ifelse(ClinSetFull$PR.Status == "Negative", 0 , 9))
ClinSetFull$HER2_status1 <- ifelse(ClinSetFull$HER2.Status == "Positive", 1, ifelse(ClinSetFull$HER2.Status == "Negative", 0 , 9))

# Convert OS to binary
ClinSetFull$VitalStatus1 <- ifelse(ClinSetFull$Overall.Survival.Status == '1:DECEASED', 1, ifelse(ClinSetFull$Overall.Survival.Status == '0:LIVING', 0, NA))

## Treatment data
# Chemotherapy regimen generation (its either 2 or 3 only. THE REST SHOULD BE 0)
unique(ClinSetFull$Chemotherapy) # chemotherapy regimen data is unavailable so we take baseline that is 0
ClinSetFull$Chemo_adjuvant_Regime_Generation <- 0
unique(ClinSetFull$Chemo_adjuvant_Regime_Generation)

# Hormone therapy (yes or no), ONLY HORM=1 AND ER=1 MATTERS
unique(ClinSetFull$Hormone.Therapy)
ClinSetFull$Horm_adjuvant <- ifelse(ClinSetFull$Hormone.Therapy == "YES", 1,
                                    ifelse(ClinSetFull$Hormone.Therapy == "NO", 0, 9))
ClinSetFull$Horm_adjuvant[is.na(ClinSetFull$Horm_adjuvant)] <- 9
unique(ClinSetFull$Horm_adjuvant)

# Trastuzumab therapy status, ONLY MATTER WHEN HER2=1. METABRIC PUBLICATION MENTION THAT NONE OF HER2+ RECIEVED TRAZ
ClinSetFull$Trastuzumab_adjuvant <- 0
unique(ClinSetFull$Trastuzumab_adjuvant)

# Radiation therapy status VALUE=1 AND VALUE=0 MATTER
unique(ClinSetFull$Radio.Therapy)
ClinSetFull$Radiation <- ifelse(ClinSetFull$Radio.Therapy == "YES", 1, 
                                ifelse(ClinSetFull$Radio.Therapy == "NO", 0, 9))
unique(ClinSetFull$Radiation)
ClinSetFull$Radiation[is.na(ClinSetFull$Radiation)] <- 9

# Rename couple of stuffs so I don't have to change the main script
ClinSetFull$Grade1 <- ClinSetFull$Neoplasm.Histologic.Grade
ClinSetFull$NewID <- ClinSetFull$Patient.ID
ClinSetFull$AgeDiag1 <- ClinSetFull$Age.at.Diagnosis 
ClinSetFull$Regional.node.positive.1 <- ClinSetFull$Lymph.nodes.examined.positive

# Remove redundant variables
ClinSetFull$Study.ID <- NULL 
ClinSetFull$OS_STATUS <- NULL 
ClinSetFull$OS_MONTHS <- NULL 
ClinSetFull$Tumor.Size <- NULL
ClinSetFull$Overall.Survival.Status <- NULL
ClinSetFull$Neoplasm.Histologic.Grade <- NULL
ClinSetFull$Patient.ID <- NULL
ClinSetFull$Age.at.Diagnosis <- NULL
ClinSetFull$Lymph.nodes.examined.positive <- NULL
ClinSetFull$Chemotherapy <- NULL
ClinSetFull$Hormone.Therapy <- NULL
ClinSetFull$Radio.Therapy <- NULL

# Remove unnecessary objects
rm(OS_Data)
rm(Clin_Data)
