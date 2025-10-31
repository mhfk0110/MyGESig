## Subset METABRIC expression data according to patient IDs from ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R ----------
## Only works if called from ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R

# Import normalized expression data
ExprSet <- read.table(paste0("../Reference_files/External_Validation_Cohorts/METABRIC/","metabric_discovery_ExpressionMatrix_geneided.txt"),
                      sep="\t", header=T)
rownames(ExprSet) <- ExprSet[,1]

## JUST CHECKING HOW VOOMED VS UNVOOMED DATASET LOOKS LIKE
#try <- read.csv("Subsetting_study_cohort/MyBrCa_subset/Full_cohort/Voomed_subset_cleaned_counts.csv", row.names = 1)
#hist(try[,1], breaks=50, main="Distribution of Expression Values (MyBrCa)")

# Save probe IDs and gene IDs
ProbeGeneIDs <- ExprSet[,c(1:2)]

# Only gene expression
ExprSet <- ExprSet[,-c(1:2)]

PrognosisPatientID <- df_combined
PrognosisPatientID$New_ID <- gsub("MB-", "MB.",PrognosisPatientID$New_ID) # Correct the name conversion due to special character
PrognosisPatientID <- PrognosisPatientID[order(PrognosisPatientID$New_ID),] # Sort according to their ID
  
# Grab the patient IDs w/ expression data that was subset and sort
ExprPatientID <- colnames(ExprSet) 
ExprPatientID <- sort(ExprPatientID)
  
# Turn it into a dataframe for inner-joining
ExprPatientID_df <- data.frame(New_ID = ExprPatientID)
  
# Join expression (ID) and prognosis table to generate metadata of patients that will only be used downstream
prognosis_metadata <- ExprPatientID_df %>%
  inner_join(PrognosisPatientID, by = "New_ID")
  
# Subset the UNVOOMED expression data according to the specified prognosis table
filtered_ExprSet <- ExprSet[, prognosis_metadata$New_ID]
dim(filtered_ExprSet)


# Remove unnecessary objects
rm(ExprSet)
rm(ProbeGeneIDs)
rm(ExprPatientID)
rm(ExprPatientID_df)
rm(PrognosisPatientID)

gc() # Trigger garbage collection
