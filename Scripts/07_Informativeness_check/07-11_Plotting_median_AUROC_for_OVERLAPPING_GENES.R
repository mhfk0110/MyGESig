## ---------------------------
##
## Script name: 12.4_Plotting_median_AUROC_for_OVERLAPPING_GENES.R
##
## Purpose of script: Plot figures to summarize the performance of different gene sets for informativeness test
##
## Author: Hazwan Fikri
##
## Date Created: 2025-05-05
##
## Copyright (c) Hazwan Fikri, 2024
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes: The calculation of AIC and AICc is taken from slide 03Models_v2.pdf from
##   http://www2.stat.duke.edu/~rcs46/lectures_2015/08-reg2/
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
library(openxlsx)
library(tidyr)
library(dplyr)
library(ggplot2)

# 4. Load functions into memory
# source("functions/summarise_data.R") 

# 5. Define configurables (hard-coded variables)
lambda_for_MyGESig = 0.0318049466393572
non_zero_genes_MyGESig = 72


# 6. Set the theme for ggplot
source("../custom_ggplot_theme.R")


# Violin plot of AUC scores for different informativeness genesets --------
# Read the metadata
metadata_good <- read.csv("12_Informativeness_check/Number_of_genes_per_lambda.csv")
metadata_bad <- read.csv("12_Informativeness_check/Number_of_genes_per_lambda-BAD.csv")
metadata <- bind_rows(metadata_good, metadata_bad)


# Read MAIN RESULTS from excel
columns.to.keep <- c("Dataset", paste0("TESTING_AUC.set",1:5))

#Composite.AUCs <- read.xlsx("12_Informativeness_check/")
RNA.AUCs <- read.xlsx("12_Informativeness_check/TEST_OUTPUT/MAIN_RESULTS-minusLR-RNAOnly-INFORMATIVENESS.xlsx", sheet = "ALL_AUC") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30" & Model == "ALL") %>%
  select(all_of(columns.to.keep))

# We take clinical AUCs because at the value of lambda = 1, there are 0 genes remained, so == Clinical
Clinical.AUCs <- read.xlsx("12_Informativeness_check/TEST_OUTPUT/MAIN_RESULTS-minusLR-Clinical-INFORMATIVENESS.xlsx", sheet = "ALL_AUC") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30" & Model == "ALL" & Dataset == 1) %>% 
  select(all_of(columns.to.keep))

# MyGESig
MyGESig <- read.xlsx("MOML_output/MOML/MyGESig/MAIN_RESULTS-minusLR-RNAOnly-LASSO_AICc_FULL.xlsx", sheet = "ALL_AUC") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30" & Model == "ALL" & Cohort == "MyBrCa") %>% 
  select(all_of(columns.to.keep))
MyGESig$Dataset <- 99

# Add new row to metadata
new_entry <- data.frame(lambda = lambda_for_MyGESig, non_zero_genes = non_zero_genes_MyGESig)
metadata <- rbind(metadata, new_entry)

# Bind the tables to generate table of AUC for different values of lambda
Performance.all.lambda <- bind_rows(Clinical.AUCs, RNA.AUCs, MyGESig)

Performance.all.lambda <- bind_cols(Performance.all.lambda, metadata)
Performance.all.lambda$MedianAUC <- apply(
  Performance.all.lambda[, paste0("TESTING_AUC.set", 1:5)],
  1,  # row-wise
  median,
  na.rm = TRUE
)



# Pivot longer
Performance.long <- pivot_longer(Performance.all.lambda, cols = c(paste0("TESTING_AUC.set",1:5)), 
                                 values_to = "AUC", names_to = "Run")
Performance.long$lambda <- round(Performance.long$lambda, digits = 4)

Performance.long.median <- Performance.all.lambda %>%
  select(-all_of(paste0("TESTING_AUC.set", 1:5))) %>%
  pivot_longer(cols = "MedianAUC", values_to = "MedianAUC", names_to = "Run")




# Violin plot
lambda_breaks <- sort(unique(log(Performance.long$lambda)))
gene_labels <- sapply(lambda_breaks, function(l) {
  genes <- unique(Performance.long$non_zero_genes[log(Performance.long$lambda) == l])
  if (length(genes) == 1) return(genes)
  return(NA)  # skip if ambiguous
})

violin.plot <- ggplot(Performance.long, aes(x = log(lambda), y = AUC, fill = as.character(lambda))) +
  #geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.1, outlier.shape = NA, color = "black") +
  scale_x_continuous(
    breaks = lambda_breaks,
    sec.axis = sec_axis(~ ., name = "Number of genes", breaks = lambda_breaks, labels = gene_labels)
  ) +
  labs(title = NULL,
       x = "Log(lambda)",
       y = "AUROC") +
  theme(panel.grid.minor = element_line(color = "gray90", size = 0.3),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14, angle = 90),
        axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 11),
        axis.title.x.top = element_text(size = 14),
        axis.text.x.top = element_text(size = 11)
  )


# Line plot
line.plot.medianAUROC <- ggplot(Performance.long.median, aes(x = log(lambda), y = MedianAUC)) +
  geom_line(color = "steelblue", size = 1.2) +
  geom_point(color = "steelblue", size = 2) +
  scale_x_continuous(
    sec.axis = sec_axis(~ ., name = "Number of genes",
                        breaks = log(Performance.long.median$lambda),
                        labels = Performance.long.median$non_zero_genes)
  ) +
  labs(title = NULL,
       x = "Log(lambda)",
       y = "Median AUROC") +
  theme(
    panel.grid.minor = element_line(color = "gray90", size = 0.3),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14, angle = 90),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 11),
    axis.title.x.top = element_text(size = 14),
    axis.text.x.top = element_text(size = 11)
  )


png("12_Informativeness_check/Plot_Informativeness-median.png", 
    width = (square_plot$width)*1.5, height = square_plot$height, res = square_plot$res, units = "cm")
print(line.plot.medianAUROC)
dev.off()

png("12_Informativeness_check/Plot_Informativeness-violin.png", 
    width = (square_plot$width)*2, height = square_plot$height, res = square_plot$res, units = "cm")
print(violin.plot)
dev.off()
