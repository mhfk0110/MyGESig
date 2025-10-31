## Convert SCANB probeID into geneID according to variables defined in ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R
## Only works if called from ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R


# Load probe file
ensmbl_geneID <- read.csv("../Reference_files/Ensembl_geneids/Ensembl_gene_ids.csv")

# Create a data frame with GeneList and their corresponding Probe_IDs
GeneList <- data.frame(GeneID = GeneList)
matched_probes <- ensmbl_geneID[match(GeneList$GeneID, ensmbl_geneID$gene_id),]
matched_probes <- matched_probes[complete.cases(matched_probes), ]
GeneList <- matched_probes

UnFilteredExprSet <- ExprSetvoomed_subset   # Grab expression dataset of specified subtypes
  
# doing INDEX(MATCH)
rownames(UnFilteredExprSet) <- sub("\\.\\d+$", "", rownames(UnFilteredExprSet)) # Turn the accession version into accession ONLY
matching_indices <- match(rownames(UnFilteredExprSet), GeneList[, 1]) # match the rowname of the expression data (gene name) to our gene conversion table
ExprSet <- UnFilteredExprSet[!is.na(matching_indices), ] # filter the expression dataset to only ones matching to the conversion table
rownames(ExprSet) <- GeneList[matching_indices[!is.na(matching_indices)], 2] # replace old rownames (EnsemblID) by geneID from the conversion table

ExprSet <- data.frame(t(ExprSet)) # transpose the expression dataset for downstream steps
ExprSet <- ExprSet[order(rownames(ExprSet)),] # sort the rows according to patientID

gc()  # Trigger garbage collection
  
# Full clinical data
ClinSetFull <- df_combined
ClinSetFull <- ClinSetFull[order(ClinSetFull$New_ID),]

if (all(prognosis_metadata$New_ID == rownames(ExprSet))) {
  print(geneset_used)
} else {
  print("Not all New_IDs match the row names of ExprSet")
  unmatched_ids <- prognosis_metadata$New_ID[!prognosis_metadata$New_ID %in% rownames(ExprSet)]
  list_of_unmatched_ID[[cohort_name]] <- unmatched_ids
  
} # one patient in SCANB have different ID across these two dataset (S002251.l.r.m.c.lib.g.k2.a.t.1 and S002251.l.r.m.c.lib.g.k2.a.t)

# Define new ML.Class variable and keep only important columns
ClinSetFull$ML.Class <- ifelse(ClinSetFull$Prognostic == 'Good', 'Good_Prognosis','Bad_Prognosis')

variables_to_keep = c('New_ID','ML.Class', 'AgeDiag1','ERstatus','PRstatus',
                      'HER2status','Stage','Grade','Size','Regional.node.positive.1', 'Ki67',
                      'Chemo_adjuvant_Regime_Generation','Horm_adjuvant','Trastuzumab_adjuvant','Radiation')
  
for (x in variables_to_keep){print (x %in% colnames(ClinSetFull))}
ClinSetFinal <- ClinSetFull[,variables_to_keep] 

# Merging expression and clinical dataset
ExprSet_tibbled <- tibble::rownames_to_column(ExprSet, var = "New_ID")

if (dataset == "METABRIC"){
  ExprSet_tibbled$New_ID <- gsub("MB.", "MB-", ExprSet_tibbled$New_ID)
} else {
  print("This is SCANB")
}

ML_dataset <- merge(ClinSetFinal, ExprSet_tibbled, by = "New_ID")

# Only keep complete cases 
ML_dataset <- ML_dataset[complete.cases(ML_dataset), ]

# Rename columns
colnames(ML_dataset)[1] <- 'Patient.ID'
colnames(ML_dataset)[3:15] <- c('Diagnosis.Age','ERstatus','PRstatus','HER2status',
                                'Stage','Grade','Size.cm','Regional.node.positive.1',
                                "Ki67", "Chemo_adjuvant_Regime_Generation", "Horm_adjuvant", # TREATMENT
                                "Trastuzumab_adjuvant", "Radiation") # TREATMENT

  
# Data for all features
geneset_used <- sub("\\.RData$", "", geneset_used)
write.csv(ML_dataset, paste0("Data/Processed_dataset/ML_data/External_dataset/MyBrCa_Prognosis_ML_data_",
                             geneset_used, "-", dataset, ".csv"))

# Name and data type of each feature
ML_features <- data.frame(Features=colnames(ML_dataset), Data='RNA')
ML_features[1:2,2] <- 'Metadata'
ML_features[3:15,2] <- 'Clinical'
ML_features[11:15,2] <- "Treatment"

write.csv(ML_features, paste0("Data/Processed_dataset/ML_data/External_dataset/MyBrCa_Prognosis_ML_Features_",
                              geneset_used, "-", dataset, ".csv"))


# Remove redundant object
rm(ensmbl_geneID)
rm(matched_probes)
rm(matching_indices)