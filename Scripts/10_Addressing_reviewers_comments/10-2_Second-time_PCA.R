voomed_ct2 <- read.csv(paste0("Subsetting_study_cohort/MyBrCa_subset/",subtype,"/Voomed_subset_cleaned_counts.csv"), row.names = 1)
voomed_ct2 <- voomed_ct2[unique_top_genes, ]

voomed_mat2 <- as.matrix(t(voomed_ct2))
my_pca2 <- prcomp(voomed_mat2)

metadata_file2 <- metadata_file[match(colnames(voomed_ct2),metadata_file$New_ID),]
metadata2 <- metadata_file2[ ,c("New_ID","Batch","Prognostic")]

pc_scores2 <- my_pca2$x # Extracting PCA scores stored in x in pcomp object
pc_scores2 <- pc_scores2 %>% 
  as_tibble(rownames = "New_ID")  # convert to a tibble retaining the sample names as a new column

pc_scores2 <- merge(pc_scores2, metadata2, by = "New_ID") # join with "sample_info" table

pca_plot2 <- pc_scores2 %>%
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

print(pca_plot2)
