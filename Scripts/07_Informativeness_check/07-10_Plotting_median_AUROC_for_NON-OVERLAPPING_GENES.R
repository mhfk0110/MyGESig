## ---------------------------
##
## Script name: 12.4_Plotting_median_AUROC_for_NON-OVERLAPPING_GENES.R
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
library(tidyverse)
library(dplyr)
library(ggplot2)
library(scales)

# 4. Load functions into memory
# source("functions/summarise_data.R") 

# 5. Define configurables (hard-coded variables)


# 6. Set the theme for ggplot
source("../custom_ggplot_theme.R")


# Violin plot of AUC scores for different informativeness genesets --------
# Read the metadata
metadata <- readRDS("12_Informativeness_check/Coefficients_and_lambda_table-LASSO_LOOP-77.rds")[ ,c("lambda","non_overlapping_count")]


# Read MAIN RESULTS from excel
columns.to.keep <- c("Dataset", paste0("TESTING_AUC.set",1:5))

#Composite.AUCs <- read.xlsx("12_Informativeness_check/")
RNA.AUCs <- read.xlsx("12_Informativeness_check/TEST_OUTPUT/MAIN_RESULTS-minusLR-RNAOnly-LASSO-LOOP.xlsx", sheet = "ALL_AUC") %>%
  filter(Train_dataset == "MyBrCa70" & Test_dataset == "MyBrCa30" & Model == "ALL") %>%
  dplyr::select(all_of(columns.to.keep))

# Bind the tables to generate table of AUC for different values of lambda
Performance.all.lambda <- bind_cols(RNA.AUCs, metadata)

Performance.all.lambda$MedianAUC <- apply(
  Performance.all.lambda[, paste0("TESTING_AUC.set", 1:5)],
  1,  # row-wise
  median,
  na.rm = TRUE
)



# Pivot longer
Performance.long <- pivot_longer(Performance.all.lambda, cols = c(paste0("TESTING_AUC.set",1:5)), 
                                 values_to = "AUC", names_to = "Run")

Performance.long.median <- Performance.all.lambda %>%
  dplyr::select(-all_of(paste0("TESTING_AUC.set", 1:5))) %>%
  pivot_longer(cols = "MedianAUC", values_to = "MedianAUC", names_to = "Run")




# Violin plot
# Add rounded log(lambda) for discrete x-axis
Performance.long <- Performance.long %>%
  mutate(
    log_lambda = round(log(lambda), 4),
    log_lambda_label = factor(log_lambda, levels = sort(unique(round(log(lambda), 4))))
  )

# Calculate scientific lambda labels and gene counts
lambda_values <- exp(as.numeric(levels(Performance.long$log_lambda_label)))
lambda_labels <- scientific(lambda_values)

# Ensure one gene count per lambda (or NA if ambiguous)
gene_labels <- sapply(levels(Performance.long$log_lambda_label), function(l) {
  l_num <- as.numeric(l)
  genes <- unique(Performance.long$non_overlapping_count[round(log(Performance.long$lambda), 4) == l_num])
  if (length(genes) == 1) return(genes)
  return(NA)
})

# Combine labels (lambda + gene count)
combined_labels <- ifelse(
  is.na(gene_labels),
  lambda_labels,
  paste0(lambda_labels, "\n(n=", gene_labels, ")")
)

# Step 4: Plot with discrete axis and stacked labels
violin.plot <- ggplot(Performance.long, aes(x = log_lambda_label, y = AUC)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, color = "black", fill = cbb_palette[4]) +
  scale_x_discrete(labels = combined_labels, name = expression(lambda)) +
  labs(y = "AUROC",
       ) +
  theme(
    panel.grid.minor = element_line(color = "gray90", size = 0.3),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14, angle = 90),
    axis.text.x = element_text(size = 14, angle = 0),
    axis.text.y = element_text(size = 14)
  )



png("12_Informativeness_check/Figures/Fig5-Plot_Informativeness-violin-NON-OVERLAPPING.png", 
    width = (square_plot$width)*3.3, height = square_plot$height*1.5, res = square_plot$res, units = "cm")
print(violin.plot)
dev.off()


svg("12_Informativeness_check/Figures/Fig5-Plot_Informativeness-violin-NON-OVERLAPPING.svg",
    width = wide_plot$width*1.4, height = wide_plot$height*1.1)
print(violin.plot)
dev.off()
