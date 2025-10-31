## Subset SCANB expression data according to patient IDs from ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R ----------
## Only works if called from ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R

# Import normalized expression data
load(file="../Reference_files/External_Validation_Cohorts/Scan_B_2021/SCANB.9206.genematrix_noNeg.Rdata")
ExprSet <- SCANB.9206.genematrix_noNeg

## JUST CHECKING HOW VOOMED VS UNVOOMED DATASET LOOKS LIKE
#try <- read.csv("Subsetting_study_cohort/MyBrCa_subset/Full_cohort/Voomed_subset_cleaned_counts.csv", row.names = 1)
#hist(try[,1], breaks=50, main="Distribution of Expression Values")

# Voom transform the total dataset
library(edgeR)
ExprSetnormfactors <- calcNormFactors(ExprSet) # Account for potential compositional biases that can be gotten rid of in the next step
ExprSetvoomed <- voom(ExprSet, weights = ExprSetnormfactors) # Transform counts into logCPM normalized for sequence depth
ExprSetv <- data.frame(ExprSetvoomed[["E"]])

# Initialize an empty list to store the subsetted expression datasets
PrognosisPatientID <- df_combined   # Grab a prognosis table from the list
PrognosisPatientID <- PrognosisPatientID[order(PrognosisPatientID$New_ID),] # Sort according to their ID
  
# Subset the voomed expression data according to the specified prognosis table
ExprSetvoomed_subset <- ExprSetv[,PrognosisPatientID$New_ID]

# Grab the patient IDs w/ expression data that was subset and sort
ExprPatientID <- colnames(ExprSetvoomed_subset)
ExprPatientID <- sort(ExprPatientID)
  
# Turn it into a dataframe for inner-joining
ExprPatientID_df <- data.frame(New_ID = ExprPatientID)

# Join expression (ID) and prognosis table to generate metadata of patients that will only be used downstream
prognosis_metadata <- ExprPatientID_df %>%
  inner_join(PrognosisPatientID, by = "New_ID")
prognosis_metadata <- prognosis_metadata[order(prognosis_metadata$New_ID),]
  
# Remove unnecessary objects
rm(ExprSetnormfactors)
rm(ExprSetvoomed)
rm(ExprSetv)
rm(SCANB.9206.genematrix_noNeg)

gc() # Trigger garbage collection