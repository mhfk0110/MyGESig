## ---------------------------
##
## Script name: 9.2_Lasso_regression_on_subset_voomed_count
##
## Purpose of script: Perform lasso regression on the full cohort of MyBrCa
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
## Notes: 
## 1. The calculation of AIC and AICc is taken from slide 03Models_v2.pdf from
##  http://www2.stat.duke.edu/~rcs46/lectures_2015/08-reg2/
## 2. Eigenvalues and other PCA-related metrics is derived from 
##  https://tavareshugo.github.io/data-carpentry-rnaseq/03_rnaseq_pca.html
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
library(Matrix)
library(openxlsx)
library(scales)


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


# 3a. Perform Lasso regression and select lambda using CV -----------------
cvmse <- cv.glmnet(x, y, family = "binomial")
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

# 3b. Perform Lasso regression and select lambda using criterion ----------
set.seed(505)
first_model <- glmnet(x, y, nlambda = 100 , family = "binomial", alpha = 1)

#plot(first_model, xvar = "lambda") # Plot coefficient vs lambda
#plot(first_model, xvar = "dev")# Plot coefficient vs fraction deviance explained

# Extract coefficients and lambda values
coef_matrix <- as.matrix(coef(first_model))
lambda_values <- first_model$lambda

# Convert to data frame for ggplot
coef_table <- reshape2::melt(coef_matrix)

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



# Saving gene list into R object ------------------------------------------
geneset_AICc <- names(genesAICc)
geneset_AIC <- names(genesAIC)
#geneset_BIC <- names(genesBIC) BIC is too little

save(geneset_AICc, file = paste0("Data/Geneset/LASSO_AICc-",prognosis_cutoff,"_",set_name,".RData"))
#save(geneset_AICc, file = paste0("Data/Geneset/LASSO_AIC-",prognosis_cutoff,"_",set_name,".RData"))
#save(genesCV, file = paste0("Data/Geneset/LASSO_CV-",prognosis_cutoff,"_",set_name,".RData"))

