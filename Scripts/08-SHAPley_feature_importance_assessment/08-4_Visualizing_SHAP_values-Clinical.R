library(tidyverse)
library(ggforce)  # for `geom_sina`
library(patchwork)
library(openxlsx)

rm(list=ls())

source("../custom_ggplot_theme.R")

opt_cohort = "MyBrCa"
opt_dataset = "LASSO_AICc-cutoff10_Var_retained80"
opt_features = "Clin"

if (opt_features == "GE+CLin") {
  feature_suffix <- "-Full"
} else if (opt_features == "GE") {
  feature_suffix <- "-RNAOnly"
} else if (opt_features == "Clin"){
  feature_suffix <- "-Clinical"
}

if (opt_dataset == "LASSO_AICc-cutoff10_Var_retained80"){
  geneset_suffix = "-MyGESig"
}

# Load SHAP values and VARIABLE values ------------------------------------
SHAP_list <- readRDS(paste0("13-SHAPley_feature_importance_assessment/Objects/",
                            opt_cohort,"/SHAPvalues-minusLR",
                            feature_suffix,
                            geneset_suffix,".rds"))

X_val <- readRDS(paste0("13-SHAPley_feature_importance_assessment/Objects/",
                        opt_cohort,
                        "/X_list-minusLR",
                        feature_suffix,
                        geneset_suffix,".rds"))


# Identify set that correspond to median performance ----------------------
median_information <- read.xlsx("MOML_output/MOML/AUC_PVAL_compiled.xlsx",
                                sheet = "LASSO_AICc")
median_information <- median_information %>%
  filter(Dataset == opt_dataset & Cohort == opt_cohort & Feature == opt_features &
           Test_dataset == "MyBrCa30" & Train_dataset == "MyBrCa70") %>%
  pull(MedianSetID)


# Visualize SHAP plot for clinical variable for every algorithm -----------
# Create long-format table for variable values
feature_values <- X_val[[median_information]] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("observation") %>%
  tidyr::pivot_longer(
    cols = -observation,
    names_to = "feature",
    values_to = "feature_value"
  )

plot_list <- list()

for (algo in names(SHAP_list[[median_information]])){
  # Create long-format table for SHAP values and join them with the feature values
  shap_df <- SHAP_list[[median_information]][[algo]] %>%
    as.data.frame() %>%
    tibble::rownames_to_column("observation") %>%
    tidyr::pivot_longer(cols = -observation,
                 names_to = "feature",
                 values_to = "phi")
  shap_df$observation <- feature_values$observation
  shap_df <- left_join(shap_df, feature_values, by = c("observation", "feature"))
  
  # Create a new column to standardize value scale
  shap_df <- shap_df %>%
    group_by(feature) %>%
    mutate(scaled_feature_value = case_when(
      feature %in% c("Grade", "Stage") ~ feature_value * 0.25,
      feature %in% c("PRstatus", "HER2status", "ERstatus") ~ feature_value,
      feature %in% c("Size.cm", "Regional.node.positive.1", "Diagnosis.Age") ~ {
        (feature_value - min(feature_value, na.rm = TRUE)) /
          (max(feature_value, na.rm = TRUE) - min(feature_value, na.rm = TRUE))
      }
    )) %>%
    ungroup()
  
  shap_feature_means <- shap_df %>%
    dplyr::group_by(feature) %>%
    dplyr::summarize(mean_phi = abs(mean(phi)))
  x_bound <- max(abs(shap_df$phi))
  
  # GGPLOT step
  shap_plot <- ggplot(data = shap_df) +
    geom_sina(scale = "width", size = 0.2, aes(x = feature, y = phi, color = scaled_feature_value)) + # sina plot
    coord_flip() +
    geom_text(data = shap_feature_means,
              aes(x = feature, y = -Inf, label = format(mean_phi, scientific = TRUE)), 
              size = 3, fontface = "bold", hjust = -0.2, vjust = 0.5) +
    scale_color_gradient2(high="red4", low="midnightblue", mid = "palegoldenrod", midpoint = 0.5, breaks=c(0,1), labels=c("Low","High")) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), legend.position="bottom") + 
    geom_hline(yintercept = 0) +
    scale_y_continuous(limits = c(-x_bound, x_bound)) +
    scale_x_discrete(limits = rev(levels(shap_df$phi))) +
    labs(title = algo) +
    labs(y = NULL, x = NULL, color = NULL) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5))
  
  plot_list[[algo]] <- shap_plot
}

patchwork_plot <- wrap_plots(plot_list, ncol = 1)

png(paste0("13-SHAPley_feature_importance_assessment/Figures/Beeswarm_plot_ALL-",opt_cohort,feature_suffix,geneset_suffix,".png"), 
    width = long_plot$width*2, height = long_plot$height*1.5, res = long_plot$res, units = "in")
#svg(paste0("13-SHAPley_feature_importance_assessment/Figures/Beeswarm_plot_ALL-",opt_cohort,feature_suffix,geneset_suffix,".svg"), width = long_plot$width*1.2, height = long_plot$height*2)
print(patchwork_plot)
dev.off()

png(paste0("13-SHAPley_feature_importance_assessment/Figures/Beeswarm_plot_ENSEMBLE-",opt_cohort,feature_suffix,geneset_suffix,".png"), 
    width = wide_plot$width*0.9, height = wide_plot$height*0.7, res = wide_plot$res, units = "in")
#svg(paste0("13-SHAPley_feature_importance_assessment/Figures/Beeswarm_plot_ALL-",opt_cohort,feature_suffix,geneset_suffix,".svg"), width = long_plot$width*1.2, height = long_plot$height*2)
print(plot_list$Ensemble)
dev.off()


feaImp_list <- readRDS(paste0("13-SHAPley_feature_importance_assessment/Objects/",
                              opt_cohort,
                              "/FeaImp-minusLR",
                              feature_suffix,
                              geneset_suffix,".rds"))
plot(feaImp_list[[median_information]]$Ensemble)
