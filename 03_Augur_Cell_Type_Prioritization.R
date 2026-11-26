# ==============================================================================
# Script Name: 02_Augur_Cell_Type_Prioritization.R
# Description: This script uses Augur to identify which cell types are most 
#              responsive to aging across different age group comparisons 
#              (Old vs Young, Middle vs Young, Old vs Middle). It also generates
#              a rank bump chart and a lollipop plot for the AUC scores.
# ==============================================================================

# Load required libraries
library(Seurat)
library(Augur)
library(dplyr)
library(ggplot2)

# Create output directories
dir.create("Results", showWarnings = FALSE)
dir.create("Results/Figures", showWarnings = FALSE)


scRNA_TNBC@meta.data <- scRNA_TNBC@meta.data %>%
  dplyr::mutate(
    celltype = ifelse(
      Type == "Malignant Epi",  
      "Malignant Epi",         
      celltype                     
    )
  )
# Define a custom color palette for the cell types (Replace if needed)
# Assuming there are around 9 cell types based on 'z9colors' in the original code
z9colors <- c('#d4de9c','#86c7b4','#3674a2','#a992c0', "#F39B7FCC",'#8c564b', "#8491B4CC","#d62728")
# ==============================================================================
# STEP 1: Define Wrapper Function for Augur
# ==============================================================================
# Note: Augur requires an input Seurat object and the names of the groups to compare.
run_augur_pair <- function(obj, group1, group2, label_name) {
  message(paste("Running Augur comparison:", group1, "vs", group2))
  
  # Subset the Seurat object for the specific age groups
  sub_obj <- subset(obj, subset = age_group %in% c(group1, group2))
  
  # Run Augur 
  # Note: n_threads is set to 30. Adjust this based on available CPU cores.
  augur <- calculate_auc(
    input = sub_obj,
    cell_type_col = "celltype",  
    label_col = "age_group",      
    n_threads = 30                
  )
  
  # Format results
  res <- augur$AUC
  res$Comparison <- label_name
  return(res)
}

# ==============================================================================
# STEP 2: Execute Augur on Different Age Comparisons
# ==============================================================================
# Age groups available: "Young", "Middle", "Old"

# Comparison A: Old vs Young (OM/YM)
res_OM_YM <- run_augur_pair(scRNA_TNBC, "Young", "Old", "Old/Young")

# Comparison B: Middle vs Young (MM/YM)
res_MM_YM <- run_augur_pair(scRNA_TNBC, "Young", "Middle", "Middle/Young")

# Comparison C: Old vs Middle (OM/MM)
res_OM_MM <- run_augur_pair(scRNA_TNBC, "Middle", "Old", "Old/Middle")

# ==============================================================================
# STEP 3: Data Transformation and Rank Calculation
# ==============================================================================
# Combine results from all three comparisons
plot_data <- bind_rows(res_OM_YM, res_MM_YM, res_OM_MM)

# Calculate sensitivity rank within each comparison (Highest AUC = Rank 1)
plot_data <- plot_data %>%
  group_by(Comparison) %>%
  mutate(Rank = rank(-auc)) %>% 
  ungroup()

# Ensure chronological ordering of the comparisons on the X-axis
plot_data$Comparison <- factor(plot_data$Comparison, 
                               levels = c("Old/Young", "Middle/Young", "Old/Middle"))

# Prepare label data for the right side of the plot
label_data <- plot_data %>% 
  filter(Comparison == "Old/Middle") %>%
  arrange(Rank) 

# Assign colors exactly mapping to cell types
my_colors <- z9colors[1:length(unique(plot_data$cell_type))]
names(my_colors) <- unique(plot_data$cell_type)

# ==============================================================================
# STEP 4: Plot 1 - Sensitivity Rank Bump Chart
# ==============================================================================
p_rank <- ggplot(plot_data, aes(x = Comparison, y = Rank, group = cell_type, color = cell_type)) +
  geom_line(linewidth = 2, alpha = 0.8) +
  geom_point(size = 5) +
  scale_y_reverse(breaks = 1:max(plot_data$Rank)) +
  
  # Add cell type labels to the right side
  geom_text(
    data = label_data,
    aes(x = 3.1, y = Rank, label = cell_type), 
    hjust = 0,    
    size = 5,     
    fontface = "bold",
    inherit.aes = FALSE, 
    color = my_colors[label_data$cell_type] 
  ) +
  
  theme_minimal() +
  labs(y = "Sensitivity Rank (Augur Score)", x = NULL, title = "") +
  theme(
    panel.grid.major.x = element_line(color = "black", linewidth = 0.5),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 12, face = "bold", color = "black"),
    axis.text.y = element_blank(),
    axis.title.y = element_text(size = 12, face = "bold", color = "black", vjust = -0.5),
    legend.position = "none",
    plot.margin = unit(c(1, 6, 1, 1), "cm") # Ensure wide right margin for labels
  ) +
  scale_color_manual(values = my_colors) +
  coord_cartesian(clip = "off") # Prevent labels from being cut off

# Save the plot
pdf("Results/Figures/Augur_Rank_Trajectory.pdf", width = 7, height = 6)
print(p_rank)
dev.off()


# ==============================================================================
# STEP 5: Plot 2 - Mean AUC Lollipop Plot
# ==============================================================================
# Calculate the mean AUC for each cell type across all three comparisons
mean_auc_table <- plot_data %>%
  group_by(cell_type) %>%
  summarize(mean_auc = mean(auc, na.rm = TRUE)) %>%
  arrange(desc(mean_auc)) 

# Order factors for plotting
plot_df <- mean_auc_table %>%
  arrange(mean_auc) %>%
  mutate(cell_type = factor(cell_type, levels = cell_type))

p_lollipop <- ggplot(plot_df, aes(x = cell_type, y = mean_auc)) +
  # Draw the stick (using linewidth instead of deprecated size)
  geom_segment(aes(x = cell_type, xend = cell_type, y = 0.5, yend = mean_auc), 
               color = "black", linewidth = 0.8) +
  # Draw the point
  geom_point(aes(color = cell_type), size = 5) +
  scale_color_manual(values = my_colors) + 
  
  # Add numeric annotations
  geom_text(aes(label = sprintf("%.3f", mean_auc)), 
            hjust = -0.4, size = 3.5, fontface = "bold") +
  
  # Set limits and remove extra space at the baseline
  scale_y_continuous(limits = c(0.5, 0.9), expand = expansion(mult = c(0, 0.1))) +
  coord_flip() +
  
  theme_minimal() +
  theme(
    axis.text.y = element_text(hjust = 1, size = 10, face = "bold", 
                               margin = margin(r = 5)),
    axis.title.y = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "none",
    axis.line.y = element_line(color = "grey", linetype = "dashed")
  ) +
  labs(title = "Cell Type Priority Score", y = "Mean AUC")

# Save the plot
pdf("Results/Figures/Augur_Mean_AUC_Lollipop.pdf", width = 8, height = 6)
print(p_lollipop)
dev.off()