## Convert METABRIC probeID into geneID according to variables defined in ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R
## Only works if called from ../10.1.2-Dataset_prep_for_ML-EXTERNAL.R

# Load probe file
Probe_file <- read.csv(paste0("../Reference_files/External_Validation_Cohorts/METABRIC/METABRIC_Probe_and_Gene_IDs.csv"), 
                        header = T)

# Create a data frame with GeneList and their corresponding Probe_IDs
GeneList <- data.frame(gene_id = GeneList)
merged_geneset <- merge(GeneList, Probe_file, by = "gene_id")

UnFilteredExprSet <- filtered_ExprSet   # Extract the dataset for this cohort

# Transpose the dataset so that colname = probe_id
tExprSet <- as.data.frame(t(UnFilteredExprSet))

# Retain only columns with probe IDs present in merged_geneset
tExprSet <- tExprSet %>% dplyr::select(merged_geneset$probe_id)

# For every unique genes,
for (j in unique(merged_geneset$gene_id)){
  # Subset probe file where gene_id is equal to the gene names in GeneList
  ProbesPerGene <- subset(Probe_file, Probe_file$gene_id == j)
  # If there is more than one entries for the same gene (means more probes to a gene)
  if (nrow(ProbesPerGene) > 1){
    # Create a new column, with gene_id in  the transposed expset (colname = probe id) 
    # with the means of the rows for tExprSet for the column that correspond to the same probe id
    tExprSet[,j] <- rowMeans(tExprSet[,ProbesPerGene$probe_id])
    # Remobve the said probe-id-named column
    tExprSet[,ProbesPerGene$probe_id] <- NULL
  }
  else{
    # If there is only one gene for one probe, just create a new column with gene id as colname
    tExprSet[,j] <- tExprSet[,ProbesPerGene$probe_id]
    # remove the subsequent column (with probe id as name)
    tExprSet[,ProbesPerGene$probe_id] <- NULL
  }
}


gc()  # Trigger garbage collection


# Redefine expression and metadata table for a new loop
ExprSet <- tExprSet[order(rownames(tExprSet)),]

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


# Create cohort-specific dir
# Data for all features
geneset_used <- sub("\\.RData$", "", geneset_used)
write.csv(ML_dataset, paste0("Data/Processed_dataset/ML_data/External_dataset/MyBrCa_Prognosis_ML_data_",
                             geneset_used, "-", dataset, ".csv"))

# Name and data type of each feature
ML_features <- data.frame(Features=colnames(ML_dataset), Data='RNA')
ML_features[1:2,2] <- "Metadata"
ML_features[3:10,2] <- "Clinical"
ML_features[11:15,2] <- "Treatment"

write.csv(ML_features, paste0("Data/Processed_dataset/ML_data/External_dataset/MyBrCa_Prognosis_ML_Features_",
                              geneset_used, "-", dataset, ".csv"))


# Remove redundant objects
rm(Probe_file)
rm(ProbesPerGene)
rm(merged_geneset)
rm(tExprSet)
