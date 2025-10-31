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
#    width = wide_plot$width, height = wide_plot$height, res = wide_plot$res, units = "cm")
svg(paste0("Results/Figures/Feature_selection/Plot_MSE-AICC-",subtype,".svg"))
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
  geom_text(aes(x = selected_log_lambda, y = - 0.5, label = paste("Lambda =", round(selected_lambda, 3))),
            color = "black", hjust = -0.4, size = 5) +  # Annotate with the lambda value
  scale_y_continuous(breaks = seq(-1, 1, by = 0.2), limits = c(-0.5, 0.5)) # Add more scaling to Coefficient axis

png(paste0("Results/Figures/Feature_selection/SUPPLEMENTAL-Plot_Coeff_Lambda-",subtype,".png"), 
    width = wide_plot$width, height = wide_plot$height*0.8, res = wide_plot$res, units = "in")
print(plot_coeff_lambda)
dev.off()

svg(paste0("Results/Figures/Feature_selection/SUPPLEMENTAL-Plot_Coeff_Lambda-",subtype,".svg"), width = wide_plot$width, height = wide_plot$height*0.8)
print(plot_coeff_lambda)
dev.off()


# 3. Bar chart of beta coefficient
coeff_df_aicc <- coef_df[,c("Variable","AICc")]
coeff_df_aicc <- coeff_df_aicc[coeff_df_aicc$AICc != 0, ]
coeff_df_aicc <- coeff_df_aicc[order(coeff_df_aicc$AICc, decreasing = T), ]
coeff_df_aicc$Variable <- factor(coeff_df_aicc$Variable, levels = coeff_df_aicc$Variable)  # Maintain sorted order

write.csv(coeff_df_aicc, "Results/Tables/Feature_selection/LASSO_coeff.csv", row.names = F)

plot_coeff_bar <- ggplot(coeff_df_aicc, aes(x= Variable, y= AICc)) +
  geom_bar(stat = "identity", fill = cbb_palette[5]) +
  labs(
    title = NULL,  # Remove title
    y = "Coefficient",
    x = "Gene ID"
  ) +
  scale_y_continuous(
    breaks = pretty_breaks(n = 10)  # Increase the number of breaks automatically
  ) +
  theme(
    axis.text.x = element_text(size = 12, face = "bold", hjust = 1),   # x-axis tick labels size
  )

#png(paste0("Analysis_results/Figures/Downstream/Plot_Coeff_Barplot-",subtype,".png"), 
#    width = (wide_plot$width+4), height = wide_plot$height, res = wide_plot$res, units = "cm")
svg(paste0("Results/Figures/Feature_selection/Fig3b-Plot_Coeff_Barplot-",subtype,".svg"), width = wide_plot$width*1.5, height = wide_plot$height)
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
  geom_line(aes(y = AICc, color = "AICc"), size = 2, alpha = 0.8) +  
  geom_line(aes(y = BIC, color = "BIC"), size = 2, alpha = 0.8) +  
  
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
    y = "Criterion Score"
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
#    width = (wide_plot$width+4), height = wide_plot$height, res = wide_plot$res, units = "cm")
svg(paste0("Results/Figures/Feature_selection/Fig3a-LASSO_coeff_lamAICc",
           signif(log_lambda[aicc_min_index],3),"_BIC",signif(log_lambda[bic_min_index],3),
           "-",subtype,".svg"), width = wide_plot$width*1.5, height = wide_plot$height)
print(plot_criterion_lambda)
dev.off()
