## ---------------------------
##
## Script name: 9.1_PCA_and_noise_reduction
##
## Purpose of script: Perform principal component analysis and retain genes from select number of PCs
##
## Date Created: 2024-12-12
##
## ---------------------------
##
## Notes: 
##
##
## 
##
## ---------------------------


# Setting up and initialization -------------------------------------------
# 1. Set working directory
#rm(list = ls())    # Clear all variables in the environment
#gc()    # Garbage cleaning
#setwd()    # Usually just use base directory for each project

# 2. Set preferrables
options(scipen = 6, digits = 4) # view outputs in non-scientific notation

# 3. Load packages
library(glmnet)
library(dplyr)
library(tidyr)
library(Matrix)
library(ggplot2)
library(RColorBrewer)
library(reshape2)
library(openxlsx)
library(scales)

# 4. Load functions into memory
find_elbow <- function(y) {
  n <- length(y)
  if (n < 3) return(1)
  
  x <- 1:n
  line_start <- c(x[1], y[1])
  line_end <- c(x[n], y[n])
  
  distances <- sapply(1:n, function(i) {
    point <- c(x[i], y[i])
    num <- abs((line_end[2] - line_start[2]) * point[1] -
                 (line_end[1] - line_start[1]) * point[2] +
                 line_end[1]*line_start[2] - line_end[2]*line_start[1])
    denom <- sqrt((line_end[2] - line_start[2])^2 + (line_end[1] - line_start[1])^2)
    num / denom
  })
  
  which.max(distances)
}

# 5. Define configurables (hard-coded variables)
prognosis_cutoff = "cutoff10" # median8 or cutoff10 (for now, we go with 10 because it gives us a more balanced dataset)
selection_method = "cumulative" # elbow or cumulative (for now, we go with elbow because it makes more sense to not include the later PCs)
retention_strat = "fixed" # scaling or fixed (finally ended up choosing fixed)

subtype = "Full_cohort"
set.seed(123)

# 6. Set the theme for ggplot
source("../custom_ggplot_theme.R")


# Initialize variables----------------------------------------------------
cutoff_numeric <- gsub("[^0-9]", "", prognosis_cutoff)

# Perform Principal Component Analysis ------------------------------------
# 1. Read and prepare input tables (voomed counts and prognosis dataset)
voomed_ct <- read.csv(paste0("Data/Processed_dataset/Voomed_subset_cleaned_counts-cutoff=",cutoff_numeric,".csv"), row.names = 1)
voomed_mat <- as.matrix(t(voomed_ct))

metadata_file <- read.xlsx(paste0("Data/Processed_dataset/MyBrCa_Prognosis_dataset_per_subtype-cutoff=", cutoff_numeric,".xlsx"), sheet = subtype)
metadata_file <- metadata_file[match(colnames(voomed_ct),metadata_file$New_ID),]
metadata <- metadata_file[ ,c("New_ID","Batch","Prognostic")]

# 2. Create PCA object
my_pca <- prcomp(voomed_mat)



# Identifying elbow point to determine PC to include ----------------------
# 1. Calculate the fraction of variance explained by each PCs
pc_eigenvalues <- my_pca$sdev^2
pc_eigenvalues <- tibble(PC = factor(1:length(pc_eigenvalues)), 
                         variance = pc_eigenvalues) %>% 
  mutate(pct = variance/sum(variance)*100) %>%   # add a new column with the percent variance
  mutate(pct_cum = cumsum(pct))  # add another column with the cumulative variance explained

pc_eigenvalues %>% # Plot the PC eigen values and its percent cumulative sum
  ggplot(aes(x = PC)) +
  geom_col(aes(y = pct)) +
  geom_line(aes(y = pct_cum, group = 1)) + 
  geom_point(aes(y = pct_cum)) +
  labs(x = "Principal component", y = "Fraction variance explained")

elbow_pc <- as.numeric(find_elbow(pc_eigenvalues$variance))
cat("Elbow point is at PC:", elbow_pc, "\n")

# 2. Generate Scree plot to visualize the elbow point
elbow_row <- pc_eigenvalues %>% filter(PC == elbow_pc)

scree_plot <- ggplot(pc_eigenvalues, aes(x = PC, y = variance)) +
  geom_point(size = 2) +
  geom_line(group = 1) +
  geom_vline(xintercept = elbow_pc, linetype = "dashed") +
  geom_point(data = elbow_row, size = 3) +
  annotate(
    "label",
    x = elbow_row$PC,
    y = elbow_row$variance,
    label = paste0(
      "PC ", elbow_row$PC,
      "\n", signif(elbow_row$pct_cum, 4), " cumulative"
    ),
    vjust = -0.6, size = 3
  ) +
  labs(
    x = NULL,
    y = "Eigenvalue (Variance)",
    title = NULL
  )

print(scree_plot)



# Generate PCA plot -------------------------------------------------------
# 1. Plot the PCAs
pc_scores <- my_pca$x # scores is stored as x
pc_scores <- pc_scores %>% 
  as_tibble(rownames = "New_ID")  # convert to a tibble retaining the sample names as a new column
pc_scores <- merge(pc_scores, metadata, by = "New_ID")

pca_plot <- pc_scores %>%
  mutate(Prognostic = recode(Prognostic, "Bad" = "Poor")) %>%
  ggplot(aes(x = PC1, y = PC2, color = Prognostic, shape = Prognostic)) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Poor" = cbb_palette[3], 
                                "Good" = cbb_palette[5])) +
  labs(title = NULL,
       x = "Principal component 1",
       y = "Principal component 2",
       color = "Prognosis", shape = "Prognosis") +

  # Override themeset with custom options
  theme(
    legend.position = c(0.97, 0.97), # Arrange legend inside the plot (x,y)
    legend.justification = c("right", "top"),  # Align legend to the top right corner
    panel.grid.major = element_blank(),  # Override themeset
    legend.background = element_rect(color = "black", size = 0.3),  # Solid white background with a black border
    legend.key = element_rect(color = "black", size = 0.3)
  )

svg(paste0("Results/Figures/Feature_selection/SUPPLEMENTAL-PCA-preLASSO_",subtype,".svg"), width = long_plot$width*1.4, height = long_plot$height*1.1)
print(pca_plot)
dev.off()



# Retain top 30 genes in specified PC -------------------------------------
# 1. Select top loading genes
pc_loadings <- my_pca$rotation # loading is stored as rotation

pc_loadings <- pc_loadings %>% # Convert into tibbles for visualization
  as_tibble(rownames = "gene")

pc_eigenvalues # Getting the list of PC according to my level of retention

# 3. Other than the PC that we either (select all) or only the PC up to the elbow point,
# lets also try other points as well
PC_list_primary <- pc_eigenvalues$PC[1:elbow_pc]
PC_list_secondary <-as.character(pc_eigenvalues$PC[pc_eigenvalues$pct_cum<=100])
PC_list_tertiary <- as.character(pc_eigenvalues$PC[pc_eigenvalues$pct_cum<=80])
PC_list_quarternary <- as.character(pc_eigenvalues$PC[pc_eigenvalues$pct_cum<=90])
PC_list_quinary <- as.character(pc_eigenvalues$PC[!pc_eigenvalues$PC%in%PC_list_primary])


pc_sets <- list(
  Var_elbowpoint = PC_list_primary,
  Var_retained100 = PC_list_secondary,
  Var_retained80 = PC_list_tertiary,
  Var_retained90 = PC_list_quarternary,
  Not_elbow = PC_list_quinary
)

# 4. Do three rounds of retention at different variance levels
gene_count_list <- list()
top_genes_by_group <- list()

for (set_name in names(pc_sets)) {
  PC_list <- paste0("PC", pc_sets[[set_name]])
  
  # Select the loading from only the PCs that we want to retain
  selected_pc_loadings <- pc_loadings %>% 
    dplyr::select(gene, all_of(PC_list))
  
  long_format_loadings <- selected_pc_loadings %>%
    pivot_longer(matches("PC"), names_to = "PC", values_to = "loading")
  
  arranged_loadings <- long_format_loadings %>%
    group_by(PC) %>% 
    arrange(desc(abs(loading)))
  
  # Decide if we want to select a fix number of genes from all included PC or
  # increasing number of genes from the later PC
  if (retention_strat == "scaling") {
    reversed_PC_list <- rev(PC_list)
    
    # If the PC is retained using elbow method, we use a scaling strat
    # otherwise, we take the fixed approach
    if (set_name == "Var_elbowpoint"){
      gene_counts <- tibble(
        PC = reversed_PC_list,
        n_genes = round(30 * (1.20) ^ (0:(length(reversed_PC_list)-1)))
      )
    } else {
      gene_counts <- tibble(
        PC = reversed_PC_list,
        n_genes = 30
      )
    }
    
    gene_count_list[[set_name]] <- gene_counts
    
    joined_data <- arranged_loadings %>%
      left_join(gene_counts, by = "PC")
    
    top_genes_per_pc <- joined_data %>%
      group_by(PC) %>%
      group_modify(~ slice_head(.x, n = .x$n_genes[1])) %>% 
      ungroup()
    
    unique_top_genes <- top_genes_per_pc %>%
      pull(gene) %>%
      unique()
    
  } else if (retention_strat == "fixed") {
    top_genes_per_pc <- arranged_loadings %>%
      slice_head(n = 30)
    
    unique_top_genes <- top_genes_per_pc %>%
      pull(gene) %>%
      unique()
  }
  
  # Save result with a name
  top_genes_by_group[[set_name]] <- unique_top_genes
  
  cat("Group:", set_name, "- retained genes:", length(unique_top_genes), "\n")
}



# Subset expression matrix based on selected genes in prep for LAS --------
# 1. Subset voomed count according to the selected genes
lasso_results_df <- data.frame()

for (set_name in names(pc_sets)){
  set_name = "Var_retained80"
  print(set_name)
  voomed_ct_forlasso <- voomed_ct[top_genes_by_group[[set_name]], ]
  
  source("Scripts/04-1_Lasso_regression_on_subset_voomed_count.R")
  
  if (set_name == "Var_retained80"){
    # Since we are going to use lambda derived from AICc, lets save this value for future analysis (informativeness analysis)
    lambda_selected <- first_model$lambda[aicc_min_index]
    lambda_BIC <- first_model$lambda[bic_min_index]
    save(lambda_selected, file = "Saved_objects/lambdaVal_AICc.RData")
    save(lambda_BIC, file = "Saved_objects/lambdaVal_BIC.RData")
    
    coef_df_forPathway <- coef_df %>% filter(AICc != 0)
    coef_df_forPathway <- coef_df_forPathway[, c("Variable","AICc")]
    write.csv(coef_df_forPathway, "Results/Tables/Feature_selection/LASSO_coeff.csv", row.names = F)
  }
  
  # Generate a summary file and save
  lasso_results_indi <- data.frame(PC_retention_set_name = set_name,
                                 CV = I(list(genesCV)),
                                 nCV = length(genesCV),
                                 AIC = I(list(names(genesAIC))),
                                 nAIC = length(genesAIC),
                                 AICC = I(list(names(genesAICc))),
                                 nAICC = length(genesAICc),
                                 BIC = I(list(names(genesBIC))),
                                 nBIC = length(genesBIC))
  
  
  lasso_results_df <- dplyr::bind_rows(lasso_results_df, lasso_results_indi)
}

write.csv2(lasso_results_df, paste0("Results/Tables/Feature_selection/LASSO_results-prognosiscutoff=",cutoff_numeric,".csv"), row.names = F)
View(lasso_results_df)

# Re-plot PCA plot to see if there is changes -----------------------------
# 1. Perform PCA again on the reduced matrix
voomed_ct_postPCA <- voomed_ct[top_genes_by_group$Var_retained80, ] # choose primary, secondary or tertiary

reduced_mat <- t(voomed_ct_postPCA)
reduced_pca <- prcomp(reduced_mat, scale. = TRUE)

# 2. PCA plot
reduced_scores <- reduced_pca$x %>% 
  as_tibble(rownames = "New_ID")

reduced_scores <- merge(reduced_scores, metadata, by = "New_ID")

reduced_pca_plot <- reduced_scores %>%
  mutate(Prognostic = recode(Prognostic, "Bad" = "Poor")) %>%
  ggplot(aes(x = PC1, y = PC2, color = Prognostic, shape = Prognostic)) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Poor" = cbb_palette[3], "Good" = cbb_palette[5])) +
  labs(title = "PCA After Gene Selection",
       x = "Principal component 1",
       y = "Principal component 2",
       color = "Prognosis", shape = "Prognosis") +
  theme(
    legend.position = c(0.97, 0.97),
    legend.justification = c("right", "top"),
    panel.grid.major = element_blank(),
    legend.background = element_rect(color = "black", size = 0.3),
    legend.key = element_rect(color = "black", size = 0.3)
  )

# Save the plot
#svg(paste0("9_Feature_selection/Figures/PCA-postLASSO_", subtype, ".svg"), 
#    width = long_plot$width * 1.4, height = long_plot$height * 1.1)
print(reduced_pca_plot)
#dev.off()

