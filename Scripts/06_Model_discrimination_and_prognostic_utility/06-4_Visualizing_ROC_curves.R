## ---------------------------
##
## Script name: 13-Visualizing_ROC_curves.R
##
## Purpose of script: Visualizing ROCs
##
## Author: Hazwan Fikri
##
## Date Created: 2025-08-11
##
## Copyright (c) Hazwan Fikri, 2025
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes: NA
##   
##
## ---------------------------


# Setting up and initialization -------------------------------------------
# 1. Set working directory
rm(list = ls())    # Clear all variables in the environment
gc()    # Garbage cleaning
#setwd()    # Usually just use base directory for each project

# 2. Set preferrables
options(scipen = 6, digits = 4) # view outputs in non-scientific notation

# 3. Load packages
library(gridExtra)
library(grid)
library(cowplot)

# 4. Load functions into memory
source("Development/Visualization_functions.R")

# 5. Define configurables (hard-coded variables)
RData_mygesig <- get(load("11_Assessing_performance_and_prognostoc_value/Objects/MyGESig_candidates.RData"))
RData_est <- get(load("11_Assessing_performance_and_prognostoc_value/Objects/EST.RData"))
RData_east <- get(load("11_Assessing_performance_and_prognostoc_value/Objects/EASTERN.RData"))
RData_sanity <- get(load("11_Assessing_performance_and_prognostoc_value/Objects/SANITY.RData"))
RData_ind <- get(load("11_Assessing_performance_and_prognostoc_value/Objects/MyGESig_IND.RData"))
RData_algo <- get(load("11_Assessing_performance_and_prognostoc_value/Objects/ALGORITHM.RData"))

# 6. Set the theme for ggplot
source("../custom_ggplot_theme.R")




# Plot ROC for ESTABLISHED + MyBrCa signatures (MyBrCa, GE) ---------------
## Load performance summary
median_information <- RData_mygesig %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
median_informationMAMMA <- RData_est %>% 
  filter(Dataset == "MAMMA" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
median_informationODX <- RData_est %>% 
  filter(Dataset == "ODX" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
median_informationPAM50 <- RData_est %>% 
  filter(Dataset == "PAM50" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")

## Load ROC data
ROC_MyGESigGE <- read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-RNAOnly-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_information$MedianSetID & 
           Cohort == "MyBrCa" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
ROC_MAMMAGE <- read.xlsx("MOML_output/MOML/MAMMA/ROC_METRICS-minusLR-RNAOnly-MAMMA.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationMAMMA$MedianSetID &
           Cohort == "MyBrCa" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
ROC_ODXGE <- read.xlsx("MOML_output/MOML/ODX/ROC_METRICS-minusLR-RNAOnly-ODX.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationODX$MedianSetID &
           Cohort == "MyBrCa" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
ROC_PAM50GE <- read.xlsx("MOML_output/MOML/PAM50/ROC_METRICS-minusLR-RNAOnly-PAM50.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationPAM50$MedianSetID &
           Cohort == "MyBrCa" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")

## Plotting
# Initiate svg
svg("MOML_output/MOML/Figures/ROC_gene_signatures.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROC_MyGESigGE$VAL_spec, ROC_MyGESigGE$VAL_sen, type = "l", col = cbb_palette[4], 
     lwd = 2, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = "ROC Curves for Different Gene Signatures", xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
lines(1 - ROC_MAMMAGE$VAL_spec, ROC_MAMMAGE$VAL_sen, col = cbb_palette[3], lwd = 2)
lines(1 - ROC_ODXGE$VAL_spec, ROC_ODXGE$VAL_sen, col = cbb_palette[5], lwd = 2)
lines(1 - ROC_PAM50GE$VAL_spec, ROC_PAM50GE$VAL_sen, col = cbb_palette[8], lwd = 2)

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  sprintf("MyGESig (AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_information$MedianAUC, 
          median_information$TESTING_LOWER_CI, 
          median_information$TESTING_UPPER_CI),
  
  sprintf("Mammaprint (AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationMAMMA$MedianAUC, 
          median_informationMAMMA$TESTING_LOWER_CI, 
          median_informationMAMMA$TESTING_UPPER_CI),
  
  sprintf("Oncotype DX (AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationODX$MedianAUC, 
          median_informationODX$TESTING_LOWER_CI, 
          median_informationODX$TESTING_UPPER_CI),
  
  sprintf("PAM50/Prosigna (AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationPAM50$MedianAUC, 
          median_informationPAM50$TESTING_LOWER_CI, 
          median_informationPAM50$TESTING_UPPER_CI)
)

legend("bottomright", legend = legend_labels, 
       col = c(cbb_palette[4], cbb_palette[3], cbb_palette[5], cbb_palette[8]), lwd = 2, bty = "n")

# Close device
dev.off()




# Plot ROC plot (external, GE) ---------------------------------------
median_informationMETABRIC <- RData_mygesig %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "METABRIC" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "METABRIC")
median_informationSCANB <- RData_mygesig %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "SCANB" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "SCANB")
median_informationIND <- RData_ind %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "Ind_MyBrCa30")

ROC_METABRIC <- read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-RNAOnly-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationMETABRIC$MedianSetID & Cohort == "METABRIC") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "METABRIC")
ROC_SCANB <- read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-RNAOnly-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationSCANB$MedianSetID & Cohort == "SCANB") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "SCANB")
ROC_IND <- read.xlsx(paste0("MOML_output/MOML/INDEPENDENT_DATASET/MyBrCa/Dataset_Seed_",median_informationIND$Set,
                            "-ROC_METRICS-minusLR-RNAOnly.xlsx"), sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationIND$MedianSetID) %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "Ind_MyBrCa30")


# Initiate svg
svg("MOML_output/MOML/Figures/Fig4d-ROC_external_validation.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROC_METABRIC$VAL_spec, ROC_METABRIC$VAL_sen, type = "l", col = cbb_palette[4], 
     lwd = 3, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = NULL, xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
lines(1 - ROC_SCANB$VAL_spec, ROC_SCANB$VAL_sen, col = cbb_palette[7], lwd = 3)
lines(1 - ROC_IND$VAL_spec, ROC_IND$VAL_sen, col = cbb_palette[8], lwd = 3)

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  sprintf("METABRIC (AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationMETABRIC$MedianAUC,
          median_informationMETABRIC$TESTING_LOWER_CI, 
          median_informationMETABRIC$TESTING_UPPER_CI),
  sprintf("SCANB (AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationSCANB$MedianAUC,
          median_informationSCANB$TESTING_LOWER_CI, 
          median_informationSCANB$TESTING_UPPER_CI),
  sprintf("Independent MyBrCa (AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationIND$MedianAUC,
          median_informationIND$TESTING_LOWER_CI, 
          median_informationIND$TESTING_UPPER_CI)
)


legend("bottomright", legend = legend_labels, 
       col = c(cbb_palette[4], cbb_palette[7], cbb_palette[8]), lwd = 3, bty = "n")

# Close device
dev.off()



# Plot ROC for all 5 sets (MyBrCa, GE+Clin, TEST) -------------------------------
median_information <- RData_mygesig %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE+clin" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")

ROCs <- lapply(1:5, function(seed) {
  read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
    filter(Model == "ALL", Seed == seed, Cohort == "MyBrCa") %>%
    filter(Train_dataset == "MyBrCa70", Test_dataset == "MyBrCa30") %>%
    filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
})

AUCs <- lapply(1:5, function(seed) {
  df <- read.xlsx("MOML_output/MOML/MyGESig/MAIN_RESULTS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "ALL_AUC") %>% 
    filter(Cohort == "MyBrCa", Model == "ALL", Test_dataset == "MyBrCa30", Train_dataset == "MyBrCa70") %>%
    filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
  df[[paste0("TESTING_AUC.set",seed)]]
})

LowerCI <- lapply(1:5, function(seed) {
  df <- read.xlsx("MOML_output/MOML/MyGESig/MAIN_RESULTS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "ALL_CI") %>% 
    filter(Cohort == "MyBrCa", Model == "ALL", Test_dataset == "MyBrCa30", Train_dataset == "MyBrCa70", Seed == seed) %>%
    filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
  df[["TESTING_LOWER_CI"]]
})

UpperCI <- lapply(1:5, function(seed) {
  df <- read.xlsx("MOML_output/MOML/MyGESig/MAIN_RESULTS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "ALL_CI") %>% 
    filter(Cohort == "MyBrCa", Model == "ALL", Test_dataset == "MyBrCa30", Train_dataset == "MyBrCa70", Seed == seed) %>%
    filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
  df[["TESTING_UPPER_CI"]]
})

names(ROCs) <- paste0("Seed_", 1:5) # Name the list elements based on the seed number
names(AUCs) <- paste0("Seed_", 1:5) # Name the list elements based on the seed number
names(UpperCI) <- paste0("Seed_", 1:5) # Name the list elements based on the seed number
names(LowerCI) <- paste0("Seed_", 1:5) # Name the list elements based on the seed number

cbb_palette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7") # 8


# Initiate svg
svg("MOML_output/MOML/Figures/Fig4a-ROC_all_seeds-TESTING.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROCs$Seed_1$VAL_spec, ROCs$Seed_1$VAL_sen, type = "l", col = cbb_palette[2], 
     lwd = 3, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = NULL, xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
lines(1 - ROCs$Seed_2$VAL_spec, ROCs$Seed_2$VAL_sen, col = cbb_palette[3], lwd = 3)
lines(1 - ROCs$Seed_3$VAL_spec, ROCs$Seed_3$VAL_sen, col = cbb_palette[4], lwd = 3)
lines(1 - ROCs$Seed_4$VAL_spec, ROCs$Seed_4$VAL_sen, col = cbb_palette[5], lwd = 3)
lines(1 - ROCs$Seed_5$VAL_spec, ROCs$Seed_5$VAL_sen, col = cbb_palette[7], lwd = 3) # this is the median performing set

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  sprintf("Testing Set 1 (AUROC = %.2f, 95%% CI: %.2f - %.2f)", AUCs$Seed_1, LowerCI$Seed_1, UpperCI$Seed_1),
  sprintf("Testing Set 2 (AUROC = %.2f, 95%% CI: %.2f - %.2f)", AUCs$Seed_2, LowerCI$Seed_2, UpperCI$Seed_2),
  sprintf("Testing Set 3 (AUROC = %.2f, 95%% CI: %.2f - %.2f)", AUCs$Seed_3, LowerCI$Seed_3, UpperCI$Seed_3),
  sprintf("Testing Set 4 (AUROC = %.2f, 95%% CI: %.2f - %.2f)", AUCs$Seed_4, LowerCI$Seed_4, UpperCI$Seed_4),
  sprintf("Testing Set 5 (AUROC = %.2f, 95%% CI: %.2f - %.2f)", AUCs$Seed_5, LowerCI$Seed_5, UpperCI$Seed_5)
)

legend("bottomright", legend = legend_labels, 
       col = c(cbb_palette[2], cbb_palette[3], cbb_palette[4], cbb_palette[5], cbb_palette[7]), lwd = 3, bty = "n")

# Close device
dev.off()




# Plot ROC for all 5 sets (MyBrCa, GE+Clin, TRAIN) ------------------------
median_information <- RData_mygesig %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE+Clin" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")

ROCs <- lapply(1:5, function(seed) {
  read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TRAINING_ROC") %>%
    filter(Model == "ALL", Seed == seed, Cohort == "MyBrCa") %>%
    filter(Train_dataset == "MyBrCa70", Test_dataset == "MyBrCa30") %>%
    filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
})

AUCs <- lapply(1:5, function(seed) {
  df <- read.xlsx("MOML_output/MOML/MyGESig/MAIN_RESULTS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "ALL_AUC") %>% 
    filter(Cohort == "MyBrCa", Model == "ALL", Test_dataset == "MyBrCa30", Train_dataset == "MyBrCa70") %>%
    filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
  df[[paste0("TRAINING_AUC.set",seed)]]
})

LowerCI <- lapply(1:5, function(seed) {
  df <- read.xlsx("MOML_output/MOML/MyGESig/MAIN_RESULTS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "ALL_CI") %>% 
    filter(Cohort == "MyBrCa", Model == "ALL", Test_dataset == "MyBrCa30", Train_dataset == "MyBrCa70", Seed == seed) %>%
    filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
  df[["TRAINING_LOWER_CI"]]
})

UpperCI <- lapply(1:5, function(seed) {
  df <- read.xlsx("MOML_output/MOML/MyGESig/MAIN_RESULTS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "ALL_CI") %>% 
    filter(Cohort == "MyBrCa", Model == "ALL", Test_dataset == "MyBrCa30", Train_dataset == "MyBrCa70", Seed == seed) %>%
    filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
  df[["TRAINING_UPPER_CI"]]
})


names(ROCs) <- paste0("Seed_", 1:5) # Name the list elements based on the seed number
names(AUCs) <- paste0("Seed_", 1:5) # Name the list elements based on the seed number
names(UpperCI) <- paste0("Seed_", 1:5) # Name the list elements based on the seed number
names(LowerCI) <- paste0("Seed_", 1:5) # Name the list elements based on the seed number

cbb_palette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7") # 8


# Initiate svg
svg("MOML_output/MOML/Figures/Fig4a-ROC_all_seeds-TRAINING.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROCs$Seed_1$TRAIN_spec, ROCs$Seed_1$TRAIN_sen, type = "l", col = cbb_palette[2], 
     lwd = 3, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = NULL, xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
lines(1 - ROCs$Seed_2$TRAIN_spec, ROCs$Seed_2$TRAIN_sen, col = cbb_palette[3], lwd = 3)
lines(1 - ROCs$Seed_3$TRAIN_spec, ROCs$Seed_3$TRAIN_sen, col = cbb_palette[4], lwd = 3)
lines(1 - ROCs$Seed_4$TRAIN_spec, ROCs$Seed_4$TRAIN_sen, col = cbb_palette[5], lwd = 3)
lines(1 - ROCs$Seed_5$TRAIN_spec, ROCs$Seed_5$TRAIN_sen, col = cbb_palette[7], lwd = 3) # this is the median performing set

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  sprintf("Training Set 1 (AUROC = %.2f, 95%% CI: %.2f - %.2f)", AUCs$Seed_1, LowerCI$Seed_1, UpperCI$Seed_1),
  sprintf("Training Set 2 (AUROC = %.2f, 95%% CI: %.2f - %.2f)", AUCs$Seed_2, LowerCI$Seed_2, UpperCI$Seed_2),
  sprintf("Training Set 3 (AUROC = %.2f, 95%% CI: %.2f - %.2f)", AUCs$Seed_3, LowerCI$Seed_3, UpperCI$Seed_3),
  sprintf("Training Set 4 (AUROC = %.2f, 95%% CI: %.2f - %.2f)", AUCs$Seed_4, LowerCI$Seed_4, UpperCI$Seed_4),
  sprintf("Training Set 5 (AUROC = %.2f, 95%% CI: %.2f - %.2f)", AUCs$Seed_5, LowerCI$Seed_5, UpperCI$Seed_5)
)

legend("bottomright", legend = legend_labels, 
       col = c(cbb_palette[2], cbb_palette[3], cbb_palette[4], cbb_palette[5], cbb_palette[7]), lwd = 3, bty = "n")

# Close device
dev.off()





# Plot ROC for MyGESig trained in different feature combo -----------------
median_informationFULL <- RData_mygesig %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE+Clin" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
median_informationRNA <- RData_mygesig %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
median_informationClin <- RData_mygesig %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "Clin" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")

ROC_Full <- read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationFULL$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30") %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
ROC_RNA <- read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-RNAOnly-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationRNA$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30") %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
ROC_Clin <- read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-Clinical-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationClin$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30") %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")


# Initiate svg
svg("MOML_output/MOML/Figures/Fig4b-ROC_Full_RNA_Clin.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROC_Full$VAL_spec, ROC_Full$VAL_sen, type = "l", col = cbb_palette[2], 
     lwd = 3, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = NULL, xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
lines(1 - ROC_RNA$VAL_spec, ROC_RNA$VAL_sen, col = cbb_palette[3], lwd = 3)
lines(1 - ROC_Clin$VAL_spec, ROC_Clin$VAL_sen, col = cbb_palette[4], lwd = 3)

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  sprintf("MyGESig + Clinical (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationFULL$MedianAUC, median_informationFULL$TESTING_LOWER_CI, median_informationFULL$TESTING_UPPER_CI),
  sprintf("MyGESig (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationRNA$MedianAUC, median_informationRNA$TESTING_LOWER_CI, median_informationRNA$TESTING_UPPER_CI),
  sprintf("Clinical (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationClin$MedianAUC, median_informationClin$TESTING_LOWER_CI, median_informationClin$TESTING_UPPER_CI)
)

legend("bottomright", legend = legend_labels, 
       col = c(cbb_palette[2], cbb_palette[3], cbb_palette[4]), lwd = 3, bty = "n")

# Close device
dev.off()



# Plot ROC for MyGESig when using different algorith combo ----------------
median_informationALL <- RData_algo %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE+Clin" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
median_informationRF <- RData_algo %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE+Clin" &
           Cohort == "MyBrCa" & Model == "RF" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
median_informationSVM <- RData_algo %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE+Clin" &
           Cohort == "MyBrCa" & Model == "SVM" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")

ROC_ALL <- read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationALL$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
ROC_RF <- read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "RF" & Seed == median_informationRF$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")
ROC_SVM <- read.xlsx("MOML_output/MOML/MyGESig/ROC_METRICS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "SVM" & Seed == median_informationSVM$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80")

# Initiate svg
svg("MOML_output/MOML/Figures/Fig4b-ROC_ALL_RF_SVM.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROC_ALL$VAL_spec, ROC_ALL$VAL_sen, type = "l", col = cbb_palette[2], 
     lwd = 3, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = NULL, xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
lines(1 - ROC_RF$VAL_spec, ROC_RF$VAL_sen, col = cbb_palette[3], lwd = 3)
lines(1 - ROC_SVM$VAL_spec, ROC_SVM$VAL_sen, col = cbb_palette[4], lwd = 3)

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  sprintf("RF + SVM (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationALL$MedianAUC, median_informationALL$TESTING_LOWER_CI, median_informationALL$TESTING_UPPER_CI),
  sprintf("RF (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationRF$MedianAUC, median_informationRF$TESTING_LOWER_CI, median_informationRF$TESTING_UPPER_CI),
  sprintf("SVM (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationSVM$MedianAUC, median_informationSVM$TESTING_LOWER_CI, median_informationSVM$TESTING_UPPER_CI)
)

legend("bottomright", legend = legend_labels, 
       col = c(cbb_palette[2], cbb_palette[3], cbb_palette[4]), lwd = 3, bty = "n")

# Close device
dev.off()




# Plot ROC for ESTABLISHED gene signatures (MyBrCa, GE) -------------------
median_informationMAMMA <- RData_est %>% 
  filter(Dataset == "MAMMA" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
median_informationODX <- RData_est %>% 
  filter(Dataset == "ODX" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
median_informationPAM50 <- RData_est %>% 
  filter(Dataset == "PAM50" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")

ROC_MAMMA <- read.xlsx("MOML_output/MOML/MAMMA/ROC_METRICS-minusLR-RNAOnly-MAMMA.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationMAMMA$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
ROC_ODX <- read.xlsx("MOML_output/MOML/ODX/ROC_METRICS-minusLR-RNAOnly-ODX.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationODX$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
ROC_PAM50 <- read.xlsx("MOML_output/MOML/PAM50/ROC_METRICS-minusLR-RNAOnly-PAM50.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationPAM50$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")

# Initiate svg
svg("MOML_output/MOML/Figures/Fig4c-ROC_est_signatures.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROC_MAMMA$VAL_spec, ROC_MAMMA$VAL_sen, type = "l", col = cbb_palette[4], 
     lwd = 3, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = NULL, xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
lines(1 - ROC_ODX$VAL_spec, ROC_ODX$VAL_sen, col = cbb_palette[7], lwd = 3)
lines(1 - ROC_PAM50$VAL_spec, ROC_PAM50$VAL_sen, col = cbb_palette[8], lwd = 3)

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  sprintf("Mammaprint (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationMAMMA$MedianAUC, median_informationMAMMA$TESTING_LOWER_CI, median_informationMAMMA$TESTING_UPPER_CI),
  sprintf("Oncotype DX (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationODX$MedianAUC, median_informationODX$TESTING_LOWER_CI, median_informationODX$TESTING_UPPER_CI),
  sprintf("PAM50 (Prosigna) (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationPAM50$MedianAUC, median_informationPAM50$TESTING_LOWER_CI, median_informationPAM50$TESTING_UPPER_CI)
)


legend("bottomright", legend = legend_labels, 
       col = c(cbb_palette[4], cbb_palette[7], cbb_palette[8]), lwd = 3, bty = "n")

# Close device
dev.off()








# Plot ROC for EASTERN gene signatures (MyBrCa, GE) -------------------
median_informationGENESWELL <- RData_east %>% 
  filter(Dataset == "GenesWellBCT" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")
median_informationCHENG <- RData_east %>% 
  filter(Dataset == "Chengetal20216" & Feature == "GE" &
           Cohort == "MyBrCa" & Model == "ALL" & Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30")

ROC_GENESWELL <- read.xlsx("MOML_output/MOML/EASTERN/ROC_METRICS-minusLR-RNAOnly-GenesWellBCT.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationGENESWELL$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30" & Dataset == "GenesWellBCT")
ROC_CHENG <- read.xlsx("MOML_output/MOML/EASTERN/ROC_METRICS-minusLR-RNAOnly-GenesWellBCT.xlsx", sheet = "TESTING_ROC") %>%
  filter(Model == "ALL" & Seed == median_informationCHENG$MedianSetID & Cohort == "MyBrCa") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30" & Dataset == "Chengetal20216")

# Initiate svg
svg("MOML_output/MOML/Figures/SUPP-ROC_eastern_signatures.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROC_GENESWELL$VAL_spec, ROC_GENESWELL$VAL_sen, type = "l", col = cbb_palette[4], 
     lwd = 3, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = NULL, xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
lines(1 - ROC_CHENG$VAL_spec, ROC_CHENG$VAL_sen, col = cbb_palette[7], lwd = 3)

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  sprintf("GenesWell BCT (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationGENESWELL$MedianAUC, median_informationGENESWELL$TESTING_LOWER_CI, median_informationGENESWELL$TESTING_UPPER_CI),
  sprintf("Cheng et. al. (2016) (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationCHENG$MedianAUC, median_informationCHENG$TESTING_LOWER_CI, median_informationCHENG$TESTING_UPPER_CI)
)


legend("bottomright", legend = legend_labels, 
       col = c(cbb_palette[4], cbb_palette[7]), lwd = 3, bty = "n")

# Close device
dev.off()


# Plot ROC for SANITY runs (GE) -------------------------------------------
median_informationMETABRIC70 <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "METABRIC" & Model == "ALL" & Train_dataset == "METABRIC70" & Test_dataset == "METABRIC30")
median_informationSCANB30 <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "SCANB" & Model == "ALL" & Train_dataset == "SCANB70" & Test_dataset == "SCANB30")

ROC_METABRIC <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-RNAOnly-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationMETABRIC70$MedianSetID & Cohort == "METABRIC") %>%
  filter(Train_dataset == "METABRIC70" & Test_dataset == "METABRIC30")
ROC_SCANB <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-RNAOnly-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationSCANB30$MedianSetID & Cohort == "SCANB") %>%
  filter(Train_dataset == "SCANB70" & Test_dataset == "SCANB30")


# Initiate svg
svg("MOML_output/MOML/Figures/ROC_sanity.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROC_METABRIC$VAL_spec, ROC_METABRIC$VAL_sen, type = "l", col = cbb_palette[4], 
     lwd = 3, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = NULL, xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
lines(1 - ROC_SCANB$VAL_spec, ROC_SCANB$VAL_sen, col = cbb_palette[7], lwd = 3)

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  sprintf("METABRIC (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationMETABRIC70$MedianAUC, median_informationMETABRIC70$TESTING_LOWER_CI, median_informationMETABRIC70$TESTING_UPPER_CI),
  sprintf("SCANB (AUROC = %.2f, 95%% CI: %.2f - %.2f)", median_informationSCANB30$MedianAUC, median_informationSCANB30$TESTING_LOWER_CI, median_informationSCANB30$TESTING_UPPER_CI)
)


legend("bottomright", legend = legend_labels, 
       col = c(cbb_palette[4], cbb_palette[7], cbb_palette[8]), lwd = 3, bty = "n")

# Close device
dev.off()


# Plot ROC for SANTY - SCANB ----------------------------------------------
median_informationSCANB30_full <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE+Clin" &
           Cohort == "SCANB" & Model == "ALL" & Train_dataset == "SCANB70" & Test_dataset == "SCANB30")
median_informationSCANB30 <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "SCANB" & Model == "ALL" & Train_dataset == "SCANB70" & Test_dataset == "SCANB30")
median_informationSCANB30_clin <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "Clin" &
           Cohort == "SCANB" & Model == "ALL" & Train_dataset == "SCANB70" & Test_dataset == "SCANB30")

median_informationSCANB_MyBrCa_full <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE+Clin" &
           Cohort == "SCANB" & Model == "ALL" & Train_dataset == "SCANB70" & Test_dataset == "MyBrCa")
median_informationSCANB_MyBrCa <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "SCANB" & Model == "ALL" & Train_dataset == "SCANB70" & Test_dataset == "MyBrCa")
median_informationSCANB_MyBrCa_clin <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "Clin" &
           Cohort == "SCANB" & Model == "ALL" & Train_dataset == "SCANB70" & Test_dataset == "MyBrCa")


ROC_SCANB_full <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationSCANB30$MedianSetID & Cohort == "SCANB") %>%
  filter(Train_dataset == "SCANB70" & Test_dataset == "SCANB30")
ROC_SCANB <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-RNAOnly-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationSCANB30$MedianSetID & Cohort == "SCANB") %>%
  filter(Train_dataset == "SCANB70" & Test_dataset == "SCANB30")
ROC_SCANB_clin <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-Clinical-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationSCANB30$MedianSetID & Cohort == "SCANB") %>%
  filter(Train_dataset == "SCANB70" & Test_dataset == "SCANB30")

ROC_SCANB_MyBrCa_full <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationSCANB_MyBrCa$MedianSetID & Cohort == "SCANB") %>%
  filter(Train_dataset == "SCANB70" & Test_dataset == "MyBrCa")
ROC_SCANB_MyBrCa <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-RNAOnly-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationSCANB_MyBrCa$MedianSetID & Cohort == "SCANB") %>%
  filter(Train_dataset == "SCANB70" & Test_dataset == "MyBrCa")
ROC_SCANB_MyBrCa_clin <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-Clinical-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationSCANB_MyBrCa$MedianSetID & Cohort == "SCANB") %>%
  filter(Train_dataset == "SCANB70" & Test_dataset == "MyBrCa")



# Initiate svg
svg("MOML_output/MOML/Figures/ROC_sanity-SCANB.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROC_SCANB_full$VAL_spec, ROC_SCANB_full$VAL_sen, col = cbb_palette[4], type = "l",
     lwd = 3, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = NULL, xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
## Another FULLadjustcolor(alpha.f = 0.6, 
lines(1 - ROC_SCANB_MyBrCa_full$VAL_spec, ROC_SCANB_MyBrCa_full$VAL_sen, col = cbb_palette[7], lwd = 3)

## Clinical
lines(1 - ROC_SCANB_clin$VAL_spec, ROC_SCANB_clin$VAL_sen, col = adjustcolor(alpha.f = 0.6, cbb_palette[4]), lwd = 3)
lines(1 - ROC_SCANB_MyBrCa_clin$VAL_spec, ROC_SCANB_MyBrCa_clin$VAL_sen, col = adjustcolor(alpha.f = 0.6, cbb_palette[7]), lwd = 3)

## GE
lines(1 - ROC_SCANB$VAL_spec, ROC_SCANB$VAL_sen, col = adjustcolor(alpha.f = 0.4, cbb_palette[4]), lwd = 3)
lines(1 - ROC_SCANB_MyBrCa$VAL_spec, ROC_SCANB_MyBrCa$VAL_sen, col = adjustcolor(alpha.f = 0.4, cbb_palette[7]), lwd = 3)

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  # Full
  sprintf("SCAN-B (Test, Combined)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationSCANB30_full$MedianAUC,
          median_informationSCANB30_full$TESTING_LOWER_CI,
          median_informationSCANB30_full$TESTING_UPPER_CI),
  sprintf("MyBrCa (Test, Combined)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationSCANB_MyBrCa_full$MedianAUC,
          median_informationSCANB_MyBrCa_full$TESTING_LOWER_CI,
          median_informationSCANB_MyBrCa_full$TESTING_UPPER_CI),
  
  # GE
  sprintf("SCAN-B (Test, MyGESig)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationSCANB30$MedianAUC, 
          median_informationSCANB30$TESTING_LOWER_CI, 
          median_informationSCANB30$TESTING_UPPER_CI),
  sprintf("MyBrCa (Test, MyGESig)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationSCANB_MyBrCa$MedianAUC, 
          median_informationSCANB_MyBrCa$TESTING_LOWER_CI, 
          median_informationSCANB_MyBrCa$TESTING_UPPER_CI),
  
  # Clin
  sprintf("SCAN-B (Test, Clinical)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationSCANB30_clin$MedianAUC, 
          median_informationSCANB30_clin$TESTING_LOWER_CI, 
          median_informationSCANB30_clin$TESTING_UPPER_CI),
  sprintf("MyBrCa (Test, Clinical)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationSCANB_MyBrCa_clin$MedianAUC, 
          median_informationSCANB_MyBrCa_clin$TESTING_LOWER_CI, 
          median_informationSCANB_MyBrCa_clin$TESTING_UPPER_CI)

)


legend("bottomright", legend = legend_labels,
       col = c(cbb_palette[4], cbb_palette[7],   # FULL
               adjustcolor(alpha.f = 0.4, cbb_palette[4]), adjustcolor(alpha.f = 0.4, cbb_palette[7]),   # GE
                           adjustcolor(alpha.f = 0.6, cbb_palette[4]), adjustcolor(alpha.f = 0.6, cbb_palette[7])),  # Clin
       lwd = 3, bty = "n")

# Close device
dev.off()


#  Plot ROC for SANTY - METABRIC ------------------------------------------
median_informationMETABRIC30_full <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE+Clin" &
           Cohort == "METABRIC" & Model == "ALL" & Train_dataset == "METABRIC70" & Test_dataset == "METABRIC30")
median_informationMETABRIC30 <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "METABRIC" & Model == "ALL" & Train_dataset == "METABRIC70" & Test_dataset == "METABRIC30")
median_informationMETABRIC30_clin <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "Clin" &
           Cohort == "METABRIC" & Model == "ALL" & Train_dataset == "METABRIC70" & Test_dataset == "METABRIC30")

median_informationMETABRIC_MyBrCa_full <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE+Clin" &
           Cohort == "METABRIC" & Model == "ALL" & Train_dataset == "METABRIC70" & Test_dataset == "MyBrCa")
median_informationMETABRIC_MyBrCa <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "GE" &
           Cohort == "METABRIC" & Model == "ALL" & Train_dataset == "METABRIC70" & Test_dataset == "MyBrCa")
median_informationMETABRIC_MyBrCa_clin <- RData_sanity %>% 
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80" & Feature == "Clin" &
           Cohort == "METABRIC" & Model == "ALL" & Train_dataset == "METABRIC70" & Test_dataset == "MyBrCa")


ROC_METABRIC_full <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationMETABRIC30$MedianSetID & Cohort == "METABRIC") %>%
  filter(Train_dataset == "METABRIC70" & Test_dataset == "METABRIC30")
ROC_METABRIC <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-RNAOnly-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationMETABRIC30$MedianSetID & Cohort == "METABRIC") %>%
  filter(Train_dataset == "METABRIC70" & Test_dataset == "METABRIC30")
ROC_METABRIC_clin <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-Clinical-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationMETABRIC30$MedianSetID & Cohort == "METABRIC") %>%
  filter(Train_dataset == "METABRIC70" & Test_dataset == "METABRIC30")

ROC_METABRIC_MyBrCa_full <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationMETABRIC_MyBrCa$MedianSetID & Cohort == "METABRIC") %>%
  filter(Train_dataset == "METABRIC70" & Test_dataset == "MyBrCa")
ROC_METABRIC_MyBrCa <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-RNAOnly-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationMETABRIC_MyBrCa$MedianSetID & Cohort == "METABRIC") %>%
  filter(Train_dataset == "METABRIC70" & Test_dataset == "MyBrCa")
ROC_METABRIC_MyBrCa_clin <- read.xlsx("MOML_output/MOML/SANITY/ROC_METRICS-minusLR-Clinical-LASSO_AICc-cutoff10_Var_retained90.xlsx", sheet = "TESTING_ROC") %>%
  filter(Dataset == "LASSO_AICc-cutoff10_Var_retained80") %>%
  filter(Model == "ALL" & Seed == median_informationMETABRIC_MyBrCa$MedianSetID & Cohort == "METABRIC") %>%
  filter(Train_dataset == "METABRIC70" & Test_dataset == "MyBrCa")



# Initiate svg
svg("MOML_output/MOML/Figures/ROC_sanity-METABRIC.svg", width = square_plot$width*1.2, height = square_plot$height*1.2)

# Initialize an empty plot
plot(1 - ROC_METABRIC_full$VAL_spec, ROC_METABRIC_full$VAL_sen, col = cbb_palette[6], type = "l",
     lwd = 3, xlab = "False Positive Rate (1 - Specificity)", 
     ylab = "True Positive Rate (Sensitivity)", 
     main = NULL, xlim = c(0, 1), ylim = c(0, 1))

# Add other models using lines()
## Another FULLadjustcolor(alpha.f = 0.6, 
lines(1 - ROC_METABRIC_MyBrCa_full$VAL_spec, ROC_METABRIC_MyBrCa_full$VAL_sen, col = cbb_palette[2], lwd = 3)

## Clinical
lines(1 - ROC_METABRIC_clin$VAL_spec, ROC_METABRIC_clin$VAL_sen, col = adjustcolor(alpha.f = 0.6, cbb_palette[6]), lwd = 3)
lines(1 - ROC_METABRIC_MyBrCa_clin$VAL_spec, ROC_METABRIC_MyBrCa_clin$VAL_sen, col = adjustcolor(alpha.f = 0.6, cbb_palette[2]), lwd = 3)

## GE
lines(1 - ROC_METABRIC$VAL_spec, ROC_METABRIC$VAL_sen, col = adjustcolor(alpha.f = 0.4, cbb_palette[6]), lwd = 3)
lines(1 - ROC_METABRIC_MyBrCa$VAL_spec, ROC_METABRIC_MyBrCa$VAL_sen, col = adjustcolor(alpha.f = 0.4, cbb_palette[2]), lwd = 3)

# Add diagonal reference line (random classifier)
abline(a = 0, b = 1, lty = 2, col = "black")

# Add legend
legend_labels <- c(
  # Full
  sprintf("SCAN-B (Test, Combined)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationMETABRIC30_full$MedianAUC,
          median_informationMETABRIC30_full$TESTING_LOWER_CI,
          median_informationMETABRIC30_full$TESTING_UPPER_CI),
  sprintf("MyBrCa (Test, Combined)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationMETABRIC_MyBrCa_full$MedianAUC,
          median_informationMETABRIC_MyBrCa_full$TESTING_LOWER_CI,
          median_informationMETABRIC_MyBrCa_full$TESTING_UPPER_CI),
  
  # GE
  sprintf("SCAN-B (Test, MyGESig)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationMETABRIC30$MedianAUC, 
          median_informationMETABRIC30$TESTING_LOWER_CI, 
          median_informationMETABRIC30$TESTING_UPPER_CI),
  sprintf("MyBrCa (Test, MyGESig)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationMETABRIC_MyBrCa$MedianAUC, 
          median_informationMETABRIC_MyBrCa$TESTING_LOWER_CI, 
          median_informationMETABRIC_MyBrCa$TESTING_UPPER_CI),
  
  # Clin
  sprintf("SCAN-B (Test, Clinical)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationMETABRIC30_clin$MedianAUC, 
          median_informationMETABRIC30_clin$TESTING_LOWER_CI, 
          median_informationMETABRIC30_clin$TESTING_UPPER_CI),
  sprintf("MyBrCa (Test, Clinical)(AUROC = %.2f, 95%% CI: %.2f - %.2f)", 
          median_informationMETABRIC_MyBrCa_clin$MedianAUC, 
          median_informationMETABRIC_MyBrCa_clin$TESTING_LOWER_CI, 
          median_informationMETABRIC_MyBrCa_clin$TESTING_UPPER_CI)
  
)


legend("bottomright", legend = legend_labels,
       col = c(cbb_palette[6], cbb_palette[2],   # FULL
               adjustcolor(alpha.f = 0.4, cbb_palette[6]), adjustcolor(alpha.f = 0.4, cbb_palette[2]),   # GE
               adjustcolor(alpha.f = 0.6, cbb_palette[6]), adjustcolor(alpha.f = 0.6, cbb_palette[2])),  # Clin
       lwd = 3, bty = "n")

# Close device
dev.off()



