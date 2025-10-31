## Load TCGA dataset for ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R ----------
## This code also standardize the column names of the loadad table -------------

# Clinical data from the METABRIC cohort
Clin_Data <- read.csv("../Reference_files/External_Validation_Cohorts/TCGAPanCancerAtlas/brca_tcga_pan_can_atlas_2018_clinical_data_REDO.tsv", 
                      sep="\t", header=T) 

Clin_Data_Receptor <- read.csv("../Reference_files/External_Validation_Cohorts/TCGAFirehoseLegacy/brca_tcga_firehose_legacy_ER_PR_HER2_statuses.tsv", 
                                  sep="\t", header=T, na.strings = "")
ClinSetFull <- merge(Clin_Data, Clin_Data_Receptor, by = "Patient.ID")

ClinSetFull$Patient.ID <- gsub("-", ".", ClinSetFull$Patient.ID)

# Survival time in years
ClinSetFull$survival_time_years <- ClinSetFull$Last.Communication.Contact.from.Initial.Pathologic.Diagnosis.Date/365.25
table(ClinSetFull$survival_time_years, useNA = "always")

# Age
# ClinSetFull <- ClinSetFull[!is.na(ClinSetFull$Diagnosis.Age), ] FILTER THIS OUT IN X.3 (BUT ACTUALLY THERES NO NA IN AGE)

# Tumor size (since it was not given, we will take median value of the range used to determine stage, sice AJCC stage code is present)
# Based on http://www.breastsurgeonsweb.com/wp-content/uploads/downloads/2020/10/AJCC-Breast-Cancer-Staging-System.pdf
#> table(ClinSetFull$American.Joint.Committee.on.Cancer.Tumor.Stage.Code)
#T1 T1A T1B T1C  T2 T2A T2B  T3 T3A  T4 T4B T4D  TX 
#40   2  16 220 632   1   1 136   1   9  27   3   3

ClinSetFull <- ClinSetFull %>%
  mutate(Size1 = case_when(
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "TX"  ~ NA_real_,   # TX: Tumor size not evaluated (NA)
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T1A" ~ 0.3,        # T1A: 0.1 – 0.5 cm, median = 0.3 cm
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T1B" ~ 0.75,       # T1B: 0.5 – 1.0 cm, median = 0.75 cm
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T1C" ~ 1.5,        # T1C: 1.0 – 2.0 cm, median = 1.5 cm
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T1"  ~ 1.0,        # T1: General 0.1 – 2.0 cm, assumed median = 1.0 cm
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T2"  ~ 3.5,        # T2: 2.0 – 5.0 cm, median = 3.5 cm
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T2A" ~ 3.5,        # T2A: Same range as T2 (2.0 – 5.0 cm), median = 3.5 cm
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T2B" ~ 3.5,        # T2B: Same range as T2 (2.0 – 5.0 cm), median = 3.5 cm
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T3"  ~ 6.0,        # T3: >5.0 cm, assumed median = 6.0 cm
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T3A" ~ 6.0,        # T3A: Same as T3 (>5.0 cm), assumed median = 6.0 cm
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T4"  ~ NA_real_,   # T4: Any size, invades chest wall/skin (NA)
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T4A" ~ NA_real_,   # T4A: Any size, invasion of chest wall (NA)
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T4B" ~ NA_real_,   # T4B: Any size, ulceration or satellite skin nodules (NA)
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T4C" ~ NA_real_,   # T4C: Combination of T4A & T4B (NA)
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "T4D" ~ NA_real_,   # T4D: Inflammatory breast cancer (NA)
    TRUE ~ NA_real_  # Assign NA to unexpected values
  ))

table(ClinSetFull$Size1, useNA = "always")
#ClinSetFull <- ClinSetFull[!is.na(ClinSetFull$Size1), ] # let 3.3 scrip clear it


# Stage
unique(ClinSetFull$American.Joint.Committee.on.Cancer.Tumor.Stage.Code)

ClinSetFull <- ClinSetFull %>%
  mutate(Stage1 = case_when(
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code == "TX"  ~ NA_integer_,  # Unknown
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code %in% c("T1A", "T1B", "T1C", "T1") ~ 1,  # Stage 1
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code %in% c("T2", "T2A", "T2B") ~ 2,  # Stage 2
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code %in% c("T3", "T3A") ~ 3,  # Stage 3
    American.Joint.Committee.on.Cancer.Tumor.Stage.Code %in% c("T4", "T4A", "T4B", "T4C", "T4D") ~ 4,  # Stage 4
    TRUE ~ NA_integer_  # Handle unexpected values
  ))

ClinSetFull$Stage1[is.na(ClinSetFull$Stage1)] <- 9
table(ClinSetFull$Stage1, useNA = "always")

# Grade
ClinSetFull$Neoplasm.Histologic.Grade[is.na(ClinSetFull$Neoplasm.Histologic.Grade)] <- 9
table(ClinSetFull$Neoplasm.Histologic.Grade, useNA = "always")

# Lymph node (number of positive lymph node)
ClinSetFull$Lymph.nodes.examined.positive <- ifelse(ClinSetFull$Primary.Lymph.Node.Presentation.Assessment == "Yes", 1,
                                                    ifelse(ClinSetFull$Primary.Lymph.Node.Presentation.Assessment == "No", 0, NA))
# ClinSetFull <- ClinSetFull[!is.na(ClinSetFull$Lymph.nodes.examined.positive), ]
table(ClinSetFull$Lymph.nodes.examined.positive, useNA = "always")

## HER2 status(we need to deal with equivocal status ie conflicting results from FISH and IHC)
ClinSetFull$HER2_Consensus <- with(ClinSetFull, ifelse(HER2_Status == "Positive" & HER2_FISH == "Positive", "Positive",
                                                   ifelse(HER2_Status == "Positive" & HER2_FISH == "Negative", "Equivocal",
                                                          ifelse(HER2_Status == "Negative" & HER2_FISH == "Positive", "Equivocal",
                                                                 ifelse(HER2_Status == "Negative" & HER2_FISH == "Negative", "Negative",
                                                                        ifelse(HER2_Status == "Indeterminate" | HER2_FISH == "Indeterminate", "Equivocal", NA))))))

# Trying to solve NA and Equivocal using molecular subtype (as proxy)
ClinSetFull$HER2_Consensus <- ifelse(is.na(ClinSetFull$HER2_Consensus) | ClinSetFull$HER2_Consensus == "Equivocal",
                                     ifelse(ClinSetFull$Subtype %in% c("BRCA_Her2", "BRCA_LumB"), "Positive",
                                            ifelse(ClinSetFull$Subtype %in% c("BRCA_LumA", "BRCA_Basal"), "Negative", ClinSetFull$HER2_Consensus)),
                                     ClinSetFull$HER2_Consensus)

ClinSetFull <- ClinSetFull %>% filter(HER2_Consensus %in% c("Negative", "Positive") | is.na(HER2_Consensus)) # select patients with and without consensus

ClinSetFull$HER2_status1 <- ifelse(ClinSetFull$HER2_Consensus == "Positive", 1, ifelse(ClinSetFull$HER2_Consensus == "Negative", 0 , 9))
table(ClinSetFull$HER2_status1, useNA = "always")


## ER status
ClinSetFull$ER_Status[ClinSetFull$ER_Status == "Indeterminate"] <- NA

# Trying to solve NA using molecular subtype (as proxy)
ClinSetFull$ER_Status <- ifelse(is.na(ClinSetFull$ER_Status),
                                ifelse(ClinSetFull$Subtype %in% c("BRCA_LumA", "BRCA_LumB"), "Positive",
                                       ifelse(ClinSetFull$Subtype %in% c("BRCA_Basal", "BRCA_Her2"), "Negative", ClinSetFull$ER_Status)),
                                ClinSetFull$ER_Status)

ClinSetFull$ER_status1 <- ifelse(ClinSetFull$ER_Status == "Positive", 1, ifelse(ClinSetFull$ER_Status == "Negative", 0 , 9))
table(ClinSetFull$ER_status1, useNA = "always")

# PR status
ClinSetFull$PR_Status[ClinSetFull$PR_Status == "Indeterminate"] <- NA

# Trying to solve NA using molecular subtype (as proxy)
ClinSetFull$PR_Status <- ifelse(is.na(ClinSetFull$PR_Status),
                                ifelse(ClinSetFull$Subtype %in% c("BRCA_LumA", "BRCA_LumB"), "Positive",
                                       ifelse(ClinSetFull$Subtype %in% c("BRCA_Basal", "BRCA_Her2"), "Negative", ClinSetFull$ER_Status)),
                                ClinSetFull$ER_Status)

ClinSetFull$PR_status1 <- ifelse(ClinSetFull$PR_Status == "Positive", 1, ifelse(ClinSetFull$PR_Status == "Negative", 0 , 9))
table(ClinSetFull$PR_status1, useNA = "always")

# Convert OS to binary
ClinSetFull$VitalStatus1 <- ifelse(ClinSetFull$Overall.Survival.Status == '1:DECEASED', 1, ifelse(ClinSetFull$Overall.Survival.Status == '0:LIVING', 0, NA))
table(ClinSetFull$VitalStatus1, useNA = "always")

## Treatment data
# Chemotherapy regimen generation (its either 2 or 3 only. THE REST SHOULD BE 0)
ClinSetFull$Chemo_adjuvant_Regime_Generation <- 0
unique(ClinSetFull$Chemotherapy) # chemotherapy regimen data is unavailable so we take baseline that is 0

# Hormone therapy (yes or no), ONLY HORM=1 AND ER=1 MATTERS
unique(ClinSetFull$Hormone.Therapy)
ClinSetFull$Horm_adjuvant <- 9 # NO DATA

# Trastuzumab therapy status, ONLY MATTER WHEN HER2=1. 
ClinSetFull$Trastuzumab_adjuvant <- 9 # NO DATA
unique(ClinSetFull$Trastuzumab_adjuvant)

# Radiation therapy status VALUE=1 AND VALUE=0 MATTER
unique(ClinSetFull$Radiation.Therapy)
ClinSetFull$Radiation <- ifelse(ClinSetFull$Radiation.Therapy == "Yes", 1, 
                                ifelse(ClinSetFull$Radiation.Therapy == "No", 0, 9))
unique(ClinSetFull$Radiation)
ClinSetFull$Radiation[is.na(ClinSetFull$Radiation)] <- 9

# Rename couple of stuffs so I don't have to change the main script
ClinSetFull <- ClinSetFull %>% dplyr::rename(Grade1 = Neoplasm.Histologic.Grade)
ClinSetFull <- ClinSetFull %>% dplyr::rename(NewID = Patient.ID)
ClinSetFull <- ClinSetFull %>% dplyr::rename(AgeDiag1 = Diagnosis.Age)
ClinSetFull <- ClinSetFull %>% dplyr::rename(Regional.node.positive.1 = Lymph.nodes.examined.positive)

# Grab only variables that I want
TCGA_variables_to_keep <- c("NewID", "AgeDiag1", "survival_time_years", "Size1", "Stage1", "Grade1",
                            "Regional.node.positive.1", "HER2_status1", "ER_status1", "PR_status1", "VitalStatus1", 
                            "Chemo_adjuvant_Regime_Generation", "Horm_adjuvant", "Trastuzumab_adjuvant", "Radiation")

# Remove unnecessary objects
rm(Clin_Data)
rm(Clin_Data_Receptor)
