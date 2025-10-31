## ---------------------------
##
## Script name: 14-Justifying_selecting_30.R
##
## Purpose of script: To generate plot that can explain why I chose 30
##
## Author: Hazwan Fikri
##
## Date Created: 2025-04-23
##
## Copyright (c) Hazwan Fikri, 2024
## Email: hazwan.fikri@cancerresearch.my
##
## ---------------------------
##
## Notes: WE NEED TO RUN 9_Feature_selection/9.1_PCA_and_noise_reduction.R first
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
library(dplyr)
library(tidyr)

# 4. Load functions or ggplot themes into memory
source("../custom_ggplot_theme.R")
# source("functions/summarise_data.R") 

# 5. Define configurables (hard-coded variables)
rank_positions <- c(1, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100)


# Run PCA (and subsequently, lasso) ---------------------------------------
source("9_Feature_selection/9.1_PCA_and_noise_reduction.R")

# re-define selected loading to chose the one retaining 80% variance (the one we ended up with)
# I am lazy so I would just re-define them as such:
PC_list <- paste0("PC", pc_sets[["Var_retained80"]])
  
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
top_genes_per_pc <- arranged_loadings %>%
  slice_head(n = 30)

unique_top_genes <- top_genes_per_pc %>%
  pull(gene) %>%
  unique()
  
# Save result with a name
top_genes_by_group[["Var_retained80"]] <- unique_top_genes
cat("Group:", set_name, "- retained genes:", length(unique_top_genes), "\n")


# Generate plot to use elbow method justification -------------------------
volcano_df <- data.frame()

# Define the ranks you want to extract
# Loop through each column in selected_pc_loadings (excluding the first)
for (i in seq_along(selected_pc_loadings)[-1]) {
  
  loadings_per_pc <- unlist(selected_pc_loadings[, i])
  abs_loading <- abs(loadings_per_pc)
  sorted_indices <- abs_loading[order(abs_loading, decreasing = TRUE)]
  
  # Extract the values at specified ranks
  rank_values <- sorted_indices[rank_positions]
  
  # Create a named list for data_frame input
  volcano_df_per_pc <- as.data.frame(t(rank_values))
  names(volcano_df_per_pc) <- paste0(c("1st", "10th", "20th", "30th", "40th",
                                       "50th", "60th", "70th", "80th",
                                       "90th", "100th"), "")
  volcano_df_per_pc$PC_indices <- paste0("PC", i)
  
  volcano_df <- bind_rows(volcano_df, volcano_df_per_pc)
}

# Reshape to long format
volcano_long <- volcano_df %>%
  pivot_longer(
    cols = -PC_indices,
    names_to = "Rank",
    values_to = "Feature_Index"
  )

# Define the factor levels in the desired order
position_levels <- paste0(c("1st", "10th", "20th", "30th", "40th",
                            "50th", "60th", "70th", "80th",
                            "90th", "100th"), "")

# Make Rank an ordered factor
volcano_long$Rank <- factor(volcano_long$Rank, levels = position_levels)


# Plot violin plot
my_violin <- ggplot(volcano_long, aes(x = Rank, y = Feature_Index, fill = Rank)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.1, outlier.shape = NA, color = "black") +
  scale_y_continuous(
    breaks = waiver(),             # Keep default major breaks
    minor_breaks = seq(0, max(volcano_long$Feature_Index), by = 5)  # Adjust the step as needed
  ) +
  labs(title = NULL,
       x = NULL,
       y = NULL) +
  theme(panel.grid.minor = element_line(color = "gray90", size = 0.3),
        axis.title.x = element_text(size = 14),  # Increase font size of x-axis title
        axis.title.y = element_text(size = 14),  # Increase font size of y-axis title
        axis.text.x = element_text(size = 11, angle = 0),  # Increase font size of x-axis labels
        axis.text.y = element_text(size = 11),   # Increase font size of y-axis labels
        legend.position = c(0.85, 0.6)
        )



svg(paste0("Analysis_results/Figures/Downstream/SUPPLEMENTAL-Violin_PC_loadings-",30,".svg"), 
    width = wide_plot$width, height = wide_plot$height*0.8)
print(my_violin)
dev.off()
