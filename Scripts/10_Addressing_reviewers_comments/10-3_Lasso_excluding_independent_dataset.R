## ---------------------------
##
## Script name: 16-Lasso_excluding_independent_dataset.R
##
## Purpose of script: Perform lasso regression on the subset of MyBrCa
##
## Author: Hazwan Fikri
##
## Date Created: 2024-12-12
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
subtype = "Full_cohort"
cumulative_value = 100
genes_in_every_PC = 30
set.seed(123)

# 6. Set the theme for ggplot
theme_set(
  theme(
    # Grid lines
    panel.grid.major.y = element_line(color = "gray20",  # just override it for PCA plot
                                      linetype = "dashed", 
                                      linewidth = 0.2),
    panel.grid.major.x = element_blank(), 
    panel.grid.minor = element_blank(),
    
    # Text
    plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 14, hjust = 0),
    
    # Axis styling
    axis.title = element_text(face = "bold", size = 9, color = "black"),
    axis.text.x = element_text(size = 7, color = "black", angle = 90, vjust = 0.5), # just override it for PCA plot
    axis.ticks = element_line(color = "gray"),
    
    # Legend size
    legend.text = element_text(size = 7),
    panel.background = element_rect(fill = "white"),
    legend.background = element_rect(color = "black", size = 0.3),  # Solid white background with a black border
    legend.key = element_rect(color = "black", size = 0.3)
  ))


# 7. Set plot sizes and cbb palette
square_plot <- list(width = 16, height = 16, res = 300)
rectangular_plot <- list(width = 20, height = 16, res = 300)
cbb_palette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7") # 8


# Identify the best model and take the cohort from that model -------------
median_performing_model <- read.csv("MOML_output/MOML/INDEPENDENT_DATASET/Median_performing_dataset.csv")
median_performing_model <- median_performing_model %>% 
  filter(Model == "GE") %>% # actually results are 3,3,5 for mixed, ge, and clin. We take GE because this concerns GE
  pull(MedianSetID)

cohort_after_exclusion <- read.csv(paste0("Subsetting_study_cohort/Splitted_data/Full_cohort/Seed_",median_performing_model,
                                          "/MyBrCa_Prognosis_ML_data_LASSO_AICc_FULL-MyBrCa-TRAIN.csv"), header = T, stringsAsFactors = F, row.names = 1)
cohort_after_exclusion <- cohort_after_exclusion$Patient.ID

# Perform Principal Component Analysis ------------------------------------
# 1. Read and prepare input tables (voomed counts and prognosis dataset)
voomed_ct <- read.csv(paste0("Subsetting_study_cohort/MyBrCa_subset/",subtype,"/Voomed_subset_cleaned_counts.csv"), row.names = 1)
voomed_ct <- voomed_ct[, cohort_after_exclusion]
voomed_mat <- as.matrix(t(voomed_ct))

metadata_file <- read.xlsx("MyBrCa_Prognosis_dataset_per_subtype.xlsx", sheet = subtype) %>%
  filter(New_ID %in% cohort_after_exclusion)

metadata_file <- metadata_file[match(colnames(voomed_ct),metadata_file$New_ID),]
metadata <- metadata_file[ ,c("New_ID","Batch","Prognostic")]

# 2. Create PCA object
my_pca <- prcomp(voomed_mat)


# 3. Calculate the fraction of variance explained by each PCs
pc_eigenvalues <- my_pca$sdev^2
pc_eigenvalues <- tibble(PC = factor(1:length(pc_eigenvalues)), 
                         variance = pc_eigenvalues) %>% 
  mutate(pct = variance/sum(variance)*100) %>%   # add a new column with the percent variance
  mutate(pct_cum = cumsum(pct))  # add another column with the cumulative variance explained

PC1_var <- pc_eigenvalues$pct[1] # fraction contributed by the the first PC
PC2_var <- pc_eigenvalues$pct[2] # fraction contributed by the the second PC

pc_eigenvalues %>% # Plot the PC eigen values and its percent cumulative sum
  ggplot(aes(x = PC)) +
  geom_col(aes(y = pct)) +
  geom_line(aes(y = pct_cum, group = 1)) + 
  geom_point(aes(y = pct_cum)) +
  labs(x = "Principal component", y = "Fraction variance explained")

# 4. Plot the PCAs
pc_scores <- my_pca$x # Extracting PCA scores stored in x in pcomp object
pc_scores <- pc_scores %>% 
  as_tibble(rownames = "New_ID")  # convert to a tibble retaining the sample names as a new column

pc_scores <- merge(pc_scores, metadata, by = "New_ID") # join with "sample_info" table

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
  
  # Override themeset with additional options
  theme(
    legend.position = c(0.97, 0.97), # Arrange legend inside the plot (x,y)
    legend.justification = c("right", "top"),  # Align legend to the top right corner
    panel.grid.major = element_blank(),  # Override themeset
    legend.background = element_rect(color = "black", size = 0.3),  # Solid white background with a black border
    legend.key = element_rect(color = "black", size = 0.3)
  )

#png(paste0("Analysis_results/Figures/Downstream/PCA-preLASSO_",subtype,".png"), 
#    width = square_plot$width, height = square_plot$height, res = square_plot$res, units = "cm")
svg(paste0("Analysis_results/Figures/Addressing_comments/PCA-preLASSO_",subtype,"-afterExclusion.svg"))
print(pca_plot)
dev.off()

# 5. Select top loading genes
pc_loadings <- my_pca$rotation # Extracting PCA loading

pc_loadings <- pc_loadings %>% # Convert into tibbles for visualization
  as_tibble(rownames = "gene")

pc_eigenvalues # Getting the list of PC according to my level of retention

tmp_list <-as.character(pc_eigenvalues$PC[pc_eigenvalues$pct_cum<=cumulative_value])
tmp_list <- paste0("PC",tmp_list)
PC_list <- tmp_list
PC_list

# Select only the PCs we are interested in (genes in PC_list)
selected_pc_loadings <- pc_loadings %>% 
  dplyr::select(gene, all_of(PC_list))

# For every column in selected_pc_loadings, extract and plot volcano plot

# Convert to a "long" format
long_format_loadings <- selected_pc_loadings %>%
  pivot_longer(matches("PC"), names_to = "PC", values_to = "loading")

# For each PC, arrange by descending order of loading
arranged_loadings <- long_format_loadings %>%
  group_by(PC) %>% 
  arrange(desc(abs(loading)))

# Take the top genes correlated with every PC
top_genes_per_pc <- arranged_loadings %>%
  slice_head(n=genes_in_every_PC)

# Pull the gene column as a vector
top_genes_vector <- top_genes_per_pc %>%
  pull(gene)

# Ensure only unique genes are retained
unique_top_genes <- top_genes_vector %>%
  unique()

length(unique_top_genes)

# 6. Subset voomed count according to the selected genes
voomed_ct <- voomed_ct[unique_top_genes, ]



# Lasso penalized regression ----------------------------------------------
# 1. Check if table columns remain in the same order then transpose
all(colnames(voomed_ct) == metadata$New_ID)
voomed_ct <- as.data.frame(t(voomed_ct))
all(rownames(voomed_ct) == metadata$New_ID)

# 2. Setting up data model for lasso regression
voomed_ct$New_ID <- rownames(voomed_ct)
data_model <- merge(voomed_ct, metadata, by = "New_ID", type = 'left' , match='all')
predictors <- colnames(data_model)[!colnames(data_model) %in% c("New_ID", "Prognostic", "Batch")]

# 3a. Perform Lasso regression and select lambda using CV -----------------
y <- ifelse(data_model$Prognostic == "Good", 1, 0) # y needs to be binary
y <- as.numeric(y)
x <- data.matrix(data_model[, predictors])

cvmse <- cv.glmnet(x, y)
cvmse_df <- data.frame("log_lambda" = cvmse$lambda, "MSE" = cvmse$cvm, # this is not really log lambda, it is lamda (unlogged)
                       "SEUp" = cvmse$cvup, "SELo" = cvmse$cvup, 
                       "SD" = cvmse$cvsd, "Nonzero" = cvmse$nzero)

cv_based_lambda <- cvmse$lambda.min # lambda values with min mse
cv_based_lambda_1se <- cvmse$lambda.1se # strongest lambda values with min mse (withing 1 se)

coef_cv_lambda <- as.data.frame(as.matrix(coef(cvmse, s = cv_based_lambda)))
coef_cv_lambda_1se <- as.data.frame(as.matrix(coef(cvmse, s = cv_based_lambda_1se))) # lets not consider this

coef_cv_lambda$GeneID <- rownames(coef_cv_lambda)
colnames(coef_cv_lambda)[1] <- "Coefficient"

# Filter to keep only non-zero coefficients (excluding intercept)
genesCV <- coef_cv_lambda[coef_cv_lambda$Coefficient != 0 & coef_cv_lambda$Gene != "(Intercept)", ]
genesCV <- genesCV$GeneID

# Saving gene lists in csv
write.csv(genesCV, "Geneset/LASSO_CV_EXCLUDED.csv", row.names = F)

# 3b. Perform Lasso regression and select lambda using criterion ----------
set.seed(505)
y <- ifelse(data_model$Prognostic == "Good", 1, 0) # y needs to be binary
y <- as.factor(y)
x <- data.matrix(data_model[, predictors])


first_model <- glmnet(x, y, nlambda = 100 , family = "binomial", alpha = 1)

#plot(first_model, xvar = "lambda") # Plot coefficient vs lambda
#plot(first_model, xvar = "dev")# Plot coefficient vs fraction deviance explained

# Extract coefficients and lambda values
coef_matrix <- as.matrix(coef(first_model))
lambda_values <- first_model$lambda

# Convert to data frame for ggplot
coef_table <- melt(coef_matrix)

# Ensure Lambda is numeric
num_variables <- nrow(coef_matrix)  # Number of coefficients including intercept
num_lambda <- length(lambda_values)  # Number of Lambda values

# Assign Lambda values to coef_table
coef_table$Lambda <- rep(lambda_values, each = num_variables)

# Rename columns
colnames(coef_table) <- c("Variable", "Index", "Coefficient", "Lambda")

# Filter out intercept if you want to plot only variable coefficients
coef_table <- coef_table[coef_table$Variable != "(Intercept)", ]

summary(first_model$lambda)

# 4. Calculating AIC and AICc
# BIC is not used because it places a higher penalty on model complexity, leading to the selection of simpler models
# AIC tends to favor models that fit the data well, even if they are more complex
lasso.aic = deviance(first_model) + 2*first_model$df
lasso.aicc = deviance(first_model) + (2*first_model$df*(first_model$df + 1))/(first_model$nobs - first_model$df - 1)
lasso.bic = deviance(first_model) + log(first_model$nobs)*first_model$df

# Identify lowest AIC, AICc and BIC
aic_min_index <- which.min(lasso.aic)
log(first_model$lambda[aic_min_index])

aicc_min_index <- which.min(lasso.aicc)
log(first_model$lambda[aicc_min_index])

bic_min_index <- which.min(lasso.bic)
log(first_model$lambda[bic_min_index])

# Implementing the value of lambda selected by the ICs and observe the number of non-zero coeff
ic_coeffs = coef(first_model)[,c(aic_min_index,aicc_min_index,bic_min_index)]
ic_coeffs
diff(ic_coeffs@p) # seems like AICc is the way to go

# 5. Extract non-zero coefficients from glmnet model
# Extract the coefficients at these indices
coef_aic <- coef(first_model)[, aic_min_index]
coef_aicc <- coef(first_model)[, aicc_min_index]
coef_bic <- coef(first_model)[, bic_min_index]

# Combine the coefficients into a data frame for plotting
coef_df <- data.frame(
  Variable = names(coef_aic)[-1],
  AIC = as.numeric(coef_aic)[-1], # value of coefficient given the model is AIC-based
  AICc = as.numeric(coef_aicc)[-1], # value of coefficient given the model is AICc-based
  BIC = as.numeric(coef_bic)[-1] # value of coefficient given the model is BIC-based
)


coef_df <- coef_df[coef_df$AIC != 0 | coef_df$AICc != 0 | coef_df$BIC != 0, ] # Filter out zero coefficients

log_lambda <- log(first_model$lambda) # Extract suggested log(lambda) for plotting

non_zero_coeff <- first_model$df # Extract number of predictors from the first model

# 6. Extracting the final coefficient for all three AIC, AICc, BIC
genesAIC <- ic_coeffs[, 1][ic_coeffs[, 1] != 0][-1] # 1 = AIC, 2 = AICc, 3 = BIC
genesAICc <- ic_coeffs[, 2][ic_coeffs[, 2] != 0][-1] # 1 = AIC, 2 = AICc, 3 = BIC
genesBIC <- ic_coeffs[, 3][ic_coeffs[, 3] != 0][-1] # 1 = AIC, 2 = AICc, 3 = BIC


# 7. Saving gene lists in Excel
write.csv(names(genesAIC), "Geneset/LASSO_AIC_EXCLUDED.csv", row.names = F)
write.csv(names(genesAICc), "Geneset/LASSO_AICc_EXCLUDED.csv", row.names = F)
write.csv(names(genesBIC), "Geneset/LASSO_BIC_EXCLUDED.csv", row.names = F)

# 8. Generate a summary file and save
lasso_results_df <- data.frame(Subtype = subtype,
                               CV = I(list(genesCV)),
                               nCV = length(genesCV),
                               AIC = I(list(names(genesAIC))),
                               nAIC = length(genesAIC),
                               AICC = I(list(names(genesAICc))),
                               nAICC = length(genesAICc),
                               BIC = I(list(names(genesBIC))),
                               nBIC = length(genesBIC))

View(lasso_results_df)
write.csv2(lasso_results_df, "Analysis_results/LASSO_Excluded_Summary.csv", row.names = F)


# Visualize plots ---------------------------------------------------------
# 1. Perform cross-validation to calculate error
selected_log_lambda <-  log_lambda[aicc_min_index] # AICc estimate
selected_lambda <-  first_model$lambda[aicc_min_index] # AICc estimate

plot_mse <- ggplot(data = cvmse_df, aes(x = log(log_lambda), y = MSE)) +
  geom_point(size = 1, color = cbb_palette[1]) + 
  geom_errorbar(aes(x = log(log_lambda), ymin = MSE-SD, ymax = MSE+SD), color = cbb_palette[7]) +
  geom_vline(xintercept = selected_log_lambda, color = cbb_palette[8], linetype = "dashed") + 
  labs(x = "log(lambda)", y = "Mean Squared Error")

#png(paste0("Analysis_results/Figures/Downstream/Plot_MSE-AICC-",subtype,".png"), 
#    width = rectangular_plot$width, height = rectangular_plot$height, res = rectangular_plot$res, units = "cm")
svg(paste0("Analysis_results/Figures/Addressing_comments/Plot_MSE-AICC-",subtype,".svg"))
print(plot_mse)
dev.off()


# 2. Lambda x coefficient plot
color_gradient <- colorRampPalette(brewer.pal(11, "Spectral"))(num_variables)

plot_coeff_lambda <- ggplot(coef_table, aes(x = log(Lambda), y = Coefficient, group = Variable, color = as.numeric(Variable))) +
  geom_line(size = 0.6, show.legend = FALSE) +  # Add lines for coefficients without legend
  scale_color_gradientn(colors = color_gradient) +  # Use Spectral gradient to handle many variables
  labs(
    title = NULL,  # Remove title
    x = "log(lambda)",
    y = "Coefficient"
  ) +
  xlim(min(log(coef_table$Lambda)), max(log(coef_table$Lambda))) +
  geom_vline(xintercept = selected_log_lambda, color = cbb_palette[8], linetype = "dashed") +
  geom_text(aes(x = selected_log_lambda, y = - 0.5, label = paste("Lambda =", round(selected_lambda, 4))),
            color = "black", hjust = -0.4, size = 3) +  # Annotate with the lambda value
  scale_y_continuous(breaks = seq(-1, 1, by = 0.2), limits = c(-0.5, 0.5))  # Add more scaling to Coefficient axis

#png(paste0("Analysis_results/Figures/Downstream/Plot_Coeff_Lambda-",subtype,".png"), 
#    width = (rectangular_plot$width+4), height = rectangular_plot$height, res = rectangular_plot$res, units = "cm")
svg(paste0("Analysis_results/Figures/Addressing_comments/Plot_Coeff_Lambda-",subtype,".svg"), width = 12.5, height = 6)
print(plot_coeff_lambda)
dev.off()


# 3. Bar chart of beta coefficient
coeff_df_aicc <- coef_df[,c("Variable","AICc")]
coeff_df_aicc <- coeff_df_aicc[coeff_df_aicc$AICc != 0, ]
coeff_df_aicc <- coeff_df_aicc[order(coeff_df_aicc$AICc, decreasing = T), ]
coeff_df_aicc$Variable <- factor(coeff_df_aicc$Variable, levels = coeff_df_aicc$Variable)  # Maintain sorted order

write.csv(coeff_df_aicc, "Analysis_results/LASSO_coeff-EXCLUDED.csv", row.names = F)

plot_coeff_bar <- ggplot(coeff_df_aicc, aes(x= Variable, y= AICc)) +
  geom_bar(stat = "identity", fill = cbb_palette[5]) +
  labs(
    title = NULL,  # Remove title
    y = "Coefficient",
    x = "Gene ID"
  ) +
  scale_y_continuous(
    breaks = pretty_breaks(n = 10)  # Increase the number of breaks automatically
  )

#png(paste0("Analysis_results/Figures/Downstream/Plot_Coeff_Barplot-",subtype,".png"), 
#    width = (rectangular_plot$width+4), height = rectangular_plot$height, res = rectangular_plot$res, units = "cm")
svg(paste0("Analysis_results/Figures/Addressing_comments/Plot_Coeff_Barplot-",subtype,".svg"), width = 12.5, height = 6)
print(plot_coeff_bar)
dev.off()

# 4. Criterion scores against log(lambda) plot
lasso_results <- data.frame(
  log_lambda = log_lambda,
  AICc = lasso.aicc,
  BIC = lasso.bic,
  NonZeroCoeff = non_zero_coeff
)

min_values <- data.frame(
  Log_lambda = c(log_lambda[aicc_min_index], log_lambda[bic_min_index]),
  Metric = c("Lambda: AICc estimate", "Lambda: BIC estimate")
)

min_values <- min_values %>%
  mutate(lambda = exp(Log_lambda))

scale_factor <- max(lasso_results$NonZeroCoeff) / max(lasso_results$AICc, lasso_results$BIC)

plot_criterion_lambda <- ggplot(lasso_results, aes(x = log_lambda)) +
  # AIC, AICc, and BIC lines
  geom_line(aes(y = AICc, color = "AICc"), size = 1, alpha = 0.8) +  
  geom_line(aes(y = BIC, color = "BIC"), size = 1, alpha = 0.8) +  
  
  # Vertical lines for min AIC, AICc, and BIC
  geom_segment(data = min_values, aes(x = Log_lambda, xend = Log_lambda, y = -Inf, yend = Inf, color = Metric), 
               linetype = "dashed", size = 1) +
  
  # Text for the vertical lines
  geom_text(data = min_values,
            aes(x = Log_lambda, y = 1, label = paste0("Lambda = ", signif(lambda, 4)), color = Metric),
            color = "black", hjust = 1.1, size = 3.5, show.legend = FALSE) +
  
  # Secondary axis for non-zero coefficients
  scale_y_continuous(
    name = "Criterion Scores",
  ) +
  
  # Labels and custom colors for legend
  labs(
    x = "log(lambda)",
    y = "Criterion Scores"
  ) +
  scale_color_manual(
    values = c(
      "AICc" = cbb_palette[6], 
      "BIC" = cbb_palette[7], 
      "Lambda: AICc estimate" = cbb_palette[6],
      "Lambda: BIC estimate" = cbb_palette[7]
    ),
    name = NULL
  ) +
  
  # Theme enhancements
  theme(
    legend.position = c(0.97, 0.97),  # Place legend inside the plot area (top right)
    legend.justification = c("right", "top"),  # Align legend to the top right corner
    legend.background = element_rect(color = "black", size = 0.3),  # Solid white background with a black border
    legend.key = element_rect(color = "black", size = 0.3)
  )

#png(paste0("Analysis_results/Figures/Downstream/LASSO_coeff_lamAICc",
#           signif(log_lambda[aicc_min_index],3),"_BIC",signif(log_lambda[bic_min_index],3),
#           "-",subtype,".png"), 
#    width = (rectangular_plot$width+4), height = rectangular_plot$height, res = rectangular_plot$res, units = "cm")
svg(paste0("Analysis_results/Figures/Addressing_comments/LASSO_coeff_lamAICc",
           signif(log_lambda[aicc_min_index],3),"_BIC",signif(log_lambda[bic_min_index],3),
           "-",subtype,".svg"))
print(plot_criterion_lambda)
dev.off()