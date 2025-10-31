## ---------------------------
##
## Script name: 12.1.1_Capturing_bad_geneset_from_LASSO.R
##
## Purpose of script: Since 12.1 couldn't give us bad gene set, we need to move the sliding window upstream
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
# source("functions/summarise_data.R") 

# 5. Define configurables (hard-coded variables)
set.seed(123)

# 6. Set the theme for ggplot
source("../custom_ggplot_theme.R")


# Perform Principal Component Analysis ------------------------------------
source("12_Informativeness_check/12.0_BASE_PCA-noVisualization.R")

# Lasso penalized regression ----------------------------------------------
# 1. Check if table columns remain in the same order then transpose
all(colnames(voomed_ct_forlasso) == metadata$New_ID)
voomed_ct_forlasso <- as.data.frame(t(voomed_ct_forlasso))
all(rownames(voomed_ct_forlasso) == metadata$New_ID)

# 2. Setting up data model for lasso regression
voomed_ct_forlasso$New_ID <- rownames(voomed_ct_forlasso)
data_model <- merge(voomed_ct_forlasso, metadata, by = "New_ID", type = 'left' , match='all')
predictors <- colnames(data_model)[!colnames(data_model) %in% c("New_ID", "Prognostic", "Batch")]

y <- ifelse(data_model$Prognostic == "Good", 1, 0) # y needs to be binary
y <- as.factor(y)
x <- data.matrix(data_model[, predictors])

# 3. Lasso regression
set.seed(505)
first_model <- glmnet(x, y, nlambda = 100 , family = "binomial", alpha = 1) # 100 lambda values was tested


# Use lambda derived from first model to re-do lasso ----------------------
# 1. We zoom in to select lambda from lower end of the lambda range used in the first model
min.lambda <- min(first_model$lambda)
max.lambda <- max(first_model$lambda)
custom_lambda <- seq(min.lambda*1.1, min.lambda/10, length.out = 100)

# 2. Perform LASSO regression using random lambda (within the 100 lambda tested but diff points)
first_model_custom <- glmnet(x, y, lambda = custom_lambda, family = "binomial", alpha = 1)
coef_matrix <- as.matrix(coef(first_model_custom)) # coefficient of every genes for thr 100 iterations tried
lambda_seq <- first_model_custom$lambda

# 3. Organize results into dataframe to subsequently identify non-zero coefficient genes and their lambda
coef_df <- as.data.frame(t(coef_matrix))
coef_df$lambda <- lambda_seq  # Add lambda column
coef_df <- coef_df[ ,-1] # remove(Intercept)
coef_df <- coef_df[, c(ncol(coef_df), 1:(ncol(coef_df)-1))] # Rearrange columns to show lambda first

non_zero_df <- coef_df[rowSums(coef_df[, -1] != 0) > 0, ] # Remove rows where all coefficients (excluding lambda) are zero
non_zero_counts <- rowSums(coef_df[, -1] != 0) # Calculate number of non-zero coefficients at each lambda

# 3c. Create a new data frame with lambda and non-zero coefficient count
sparsity_df <- data.frame(
  lambda = coef_df$lambda,
  non_zero_genes = non_zero_counts
)

# Sample 20 iterations and their non-zero genes ---------------------------
# 1. Choose 20 equally spaced indices
n_lambda <- nrow(sparsity_df) # Get total number of lambda values
selected_indices <- round(seq(1, n_lambda, length.out = n_lambda/5)) # test 20 % of the lambda we get
lambda_subset_df <- sparsity_df[selected_indices, ]

# Save subset_df as metadata
write.csv(lambda_subset_df, "12_Informativeness_check/Number_of_genes_per_lambda-BAD.csv", row.names = F)

# Save coefficient_df to be used for geneset prep
write.csv(coef_df, "12_Informativeness_check/Coefficients_and_lambda_table-BAD.csv", row.names = F)

# Save max lambda value to serve as reference when we want to spur a new sets of lambda to try
save(max.lambda, file = "9_Feature_selection/lambdaVal_MAX.RData")


# Plot lambda vs coeff to get overall picture of the lambda sampled -------
# 1. Initiate variables
N.starting.genes <- nrow(voomed_ct_forlasso)-1 # there's a column for NewID in voomed_ct_forlasso 
color_gradient <- colorRampPalette(brewer.pal(11, "Spectral"))(N.starting.genes)
selected_log_lambda <- log(lambda_subset_df$lambda) # Log transformed lambda that we selected

coef_matrix <- as.matrix(coef(first_model_custom))
num_variables <- nrow(coef_matrix)  # Number of coefficients including intercept

lambda_values <- first_model_custom$lambda
num_lambda <- length(lambda_values)  # Number of Lambda values


# 2. Prepare long table for visualization
coef_table <- melt(coef_matrix) # Convert to long format for visualization
coef_table$Lambda <- rep(lambda_values, each = num_variables)
colnames(coef_table) <- c("Variable", "Index", "Coefficient", "Lambda") # Rename columns
coef_table <- coef_table[coef_table$Variable != "(Intercept)", ] # Filter out intercept


plot_coeff_lambda <- ggplot(coef_table, aes(x = log(Lambda), y = Coefficient, group = Variable, color = as.numeric(Variable))) +
  geom_line(size = 0.6, show.legend = FALSE) +
  scale_color_gradientn(colors = color_gradient) +
  labs(
    title = NULL,
    x = "log(lambda)",
    y = "Coefficient"
  ) +
  xlim(min(log(coef_table$Lambda)), max(log(coef_table$Lambda))) +
  geom_vline(xintercept = selected_log_lambda, color = cbb_palette[8], linetype = "dashed") +
  annotate("text",
           x = selected_log_lambda,
           y = 0.4,
           label = paste0("Lambda = ", round(lambda_subset_df$lambda, 4), "\nN = ", lambda_subset_df$non_zero_genes),
           color = "black",
           hjust = -0.02, angle = 45,
           size = 3.5) +
  coord_cartesian(clip = "off") +
  #theme(plot.margin = margin(t = 10, r = 30, b = 10, l = 10)) +
  scale_y_continuous(breaks = seq(-1, 1, by = 0.2), limits = c(-0.5, 0.5))

png(paste0("12_Informativeness_check/Plot_Coeff_Lambda-INFORMATIVENESS-BAD.png"), 
    width = (14*3), height = (7*3), res = wide_plot$res, units = "cm")
print(plot_coeff_lambda)
dev.off()

svg(paste0("Analysis_results/Figures/Informativeness_test/Plot_Coeff_Lambda-INFORMATIVENESS-BAD.svg"), width = 14, height = 6)
print(plot_coeff_lambda)
dev.off()


