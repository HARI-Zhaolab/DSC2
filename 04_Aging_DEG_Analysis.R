# ==============================================================================
# Script Name: 04_Aging_DEG_Analysis.R
# Description: This script identifies differentially expressed genes (DEGs) across
#              different age groups (Old vs Young, Middle vs Young, Old vs Middle) 
#              within each cell type. It also generates a divergent bar chart 
#              summarizing the number of up- and down-regulated DEGs.
# ==============================================================================

# Load required libraries
library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)
library(writexl)
library(tibble)

# Create output directories
dir.create("Results/DEGs", recursive = TRUE, showWarnings = FALSE)
dir.create("Results/Figures", recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# STEP 1: Define DEG Calculation Function
# ==============================================================================
# Ensure the primary identity is set to cell type
Idents(scRNA_TNBC) <- "celltype" 
celltypes <- unique(scRNA_TNBC$celltype)

find_continuous_degs <- function(obj, celltype_name) {
  message(paste("Analyzing DEGs for cell type:", celltype_name))
  
  # Subset to current cell type
  sub_obj <- subset(obj, idents = celltype_name)
  
  # Switch Identity to age_group for comparison
  Idents(sub_obj) <- "age_group"
  
  # Run FindMarkers with error handling (tryCatch). 
  # Note: A loose threshold (0.25) is used here to capture a broad list. 
  # Stricter thresholds will be applied downstream during visualization.
  deg_OY <- tryCatch(FindMarkers(sub_obj, ident.1 = "Old", ident.2 = "Young", logfc.threshold = 0.25), error = function(e) NULL)
  deg_MY <- tryCatch(FindMarkers(sub_obj, ident.1 = "Middle", ident.2 = "Young", logfc.threshold = 0.25), error = function(e) NULL)
  deg_OM <- tryCatch(FindMarkers(sub_obj, ident.1 = "Old", ident.2 = "Middle", logfc.threshold = 0.25), error = function(e) NULL)
  
  return(list(OY = deg_OY, MY = deg_MY, OM = deg_OM))
}

# ==============================================================================
# STEP 2: Execute DEG Analysis for All Cell Types
# ==============================================================================
all_degs_list <- lapply(celltypes, function(x) find_continuous_degs(scRNA_TNBC, x))
names(all_degs_list) <- celltypes

# Optional: Save a specific result to an Excel file (Example: Malignant Epi OY)
if (!is.null(all_degs_list[["Malignant Epi"]][["OY"]])) {
  df <- all_degs_list[["Malignant Epi"]][["OY"]]
  df_with_rownames <- rownames_to_column(df, var = "Gene Symbol")
  write_xlsx(df_with_rownames, path = "Results/DEGs/Table_S2_Malignant_Epi_Old_vs_Young_DEGs.xlsx")
  message("Example DEG table saved successfully.")
}

# ==============================================================================
# STEP 3: Summarize DEG Counts
# ==============================================================================
summary_list <- list()

for (ct in names(all_degs_list)) {
  for (comp in names(all_degs_list[[ct]])) {
    res <- all_degs_list[[ct]][[comp]]
    
    if (!is.null(res) && nrow(res) > 0) {
      # Apply strict thresholds for the summary plot: adj.P < 0.05 and |log2FC| > 0.85
      up_count <- sum(res$p_val_adj < 0.05 & res$avg_log2FC > 0.85)
      down_count <- sum(res$p_val_adj < 0.05 & res$avg_log2FC < -0.85)
      
      summary_list[[paste(ct, comp, sep = "_")]] <- data.frame(
        celltype = ct,
        comparison = comp,
        Up = up_count,
        Down = down_count
      )
    }
  }
}

# Combine all summaries into a single dataframe
plot_df <- do.call(rbind, summary_list)

# Convert to long format for ggplot2
# Note: Down-regulated counts are converted to negative values for the divergent bar plot
plot_df_long <- plot_df %>%
  pivot_longer(cols = c(Up, Down), names_to = "Direction", values_to = "Count") %>%
  mutate(Count = ifelse(Direction == "Down", -Count, Count))

# Standardize comparison labels
plot_df_long$comparison <- factor(plot_df_long$comparison, 
                                  levels = c("OY", "MY", "OM"),
                                  labels = c("O/Y", "M/Y", "O/M"))

# Order cell types based on the total number of DEGs in the O/Y comparison
ct_order <- plot_df %>% 
  filter(comparison == "OY") %>% 
  mutate(total = Up + Down) %>% 
  arrange(desc(total)) %>% 
  pull(celltype)

plot_df_long$celltype <- factor(plot_df_long$celltype, levels = ct_order)

# ==============================================================================
# STEP 4: Plot Divergent Bar Chart
# ==============================================================================
p_deg_counts <- ggplot(plot_df_long, aes(x = celltype, y = Count, fill = Direction)) +
  geom_col() + 
  facet_wrap(~comparison, scales = "free_x") + 
  scale_fill_manual(values = c("Up" = "#d4de9c", "Down" = "#3674a2"),
                    labels = c("Up" = "Up-regulated DEGs", "Down" = "Down-regulated DEGs")) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  scale_y_continuous(labels = function(x) abs(x)) + # Display absolute values on Y-axis
  theme_bw() +
  labs(y = "Number of DEGs", x = "", fill = "") +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, 
                               size = 12, face = "bold", color = "black"), 
    axis.text.y = element_text(size = 12, face = "bold", color = "black"),
    axis.title.y = element_text(size = 14, face = "bold"),
    strip.text = element_text(size = 14, face = "bold"),
    strip.background = element_rect(fill = "white", color = "black"),
    legend.text = element_text(size = 12, face = "bold"),
    legend.position = "top",
    panel.grid = element_blank()
  )

# Save the plot
pdf("Results/Figures/DEG_Counts_Summary_by_Age.pdf", width = 10, height = 6)
print(p_deg_counts)
dev.off()