# ==============================================================================
# Script Name: 05_Continuous_Age_DEGs_Heatmap.R
# Description: This script identifies continuously up- or down-regulated genes 
#              across age groups (Young -> Middle -> Old) within each cell type 
#              and visualizes them using a pseudo-temporal expression heatmap.
# ==============================================================================

# Load required libraries
library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid)

# Create output directories
dir.create("Results/Figures", recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# STEP 1: Identify Continuous Age-related DEGs (ca-DEGs)
# ==============================================================================
ca_degs_info <- list()

for (ct in names(all_degs_list)) {
  # Extract differential expression results for Middle vs Young and Old vs Middle
  res_MY <- all_degs_list[[ct]]$MY
  res_OM <- all_degs_list[[ct]]$OM
  
  # Filter for continuously upregulated genes (adjusted p < 0.05 & log2FC > 0.85 in both comparisons)
  up_genes <- intersect(
    rownames(res_MY[res_MY$p_val_adj < 0.05 & res_MY$avg_log2FC > 0.85, ]),
    rownames(res_OM[res_OM$p_val_adj < 0.05 & res_OM$avg_log2FC > 0.85, ])
  )
  
  # Filter for continuously downregulated genes (adjusted p < 0.05 & log2FC < -0.85 in both comparisons)
  down_genes <- intersect(
    rownames(res_MY[res_MY$p_val_adj < 0.05 & res_MY$avg_log2FC < -0.85, ]),
    rownames(res_OM[res_OM$p_val_adj < 0.05 & res_OM$avg_log2FC < -0.85, ])
  )
  
  ca_degs_info[[ct]] <- list(up = up_genes, down = down_genes)
}

# ==============================================================================
# STEP 2: Calculate Average Expression per CellType-Age Group
# ==============================================================================
# Create combined identity label (preserving original spaces)
scRNA_TNBC$celltype_age <- paste(scRNA_TNBC$celltype, scRNA_TNBC$age_group, sep = "_")

# Calculate average expression (returns a matrix with names like Basal.cell.Young)
avg_exp <- AverageExpression(scRNA_TNBC, group.by = "celltype_age", assays = "RNA", layer = "data")$RNA

# Fix column names to match the original labels with spaces
original_groups <- unique(scRNA_TNBC$celltype_age)
avg_names <- colnames(avg_exp)

for (og in original_groups) {
  clean_og <- gsub("[[:punct:] ]", "", tolower(og))
  match_idx <- which(gsub("[[:punct:] ]", "", tolower(avg_names)) == clean_og)
  if (length(match_idx) > 0) {
    avg_names[match_idx] <- og
  }
}
colnames(avg_exp) <- avg_names

# ==============================================================================
# STEP 3: Define Helper Functions for Data Prep and Heatmap Drawing
# ==============================================================================

# Function to prepare and Z-score scale expression matrices for Heatmap
prepare_enhanced_data <- function(degs_info, avg_matrix, direction = "up") {
  mat_list <- list()
  anno_list <- list()
  
  for (ct in names(degs_info)) {
    genes <- degs_info[[ct]][[direction]]
    
    if (length(genes) > 0) {
      valid_genes <- intersect(genes, rownames(avg_matrix))
      
      if (length(valid_genes) > 0) {
        # Extract columns strictly in Young, Middle, Old order
        cols_to_extract <- paste(ct, c("Young", "Middle", "Old"), sep = "_")
        existing_cols <- intersect(cols_to_extract, colnames(avg_matrix))
        
        if (length(existing_cols) == 3) {
          sub_mat <- avg_matrix[valid_genes, existing_cols, drop = FALSE]
          colnames(sub_mat) <- c("Young", "Middle", "Old")
          
          # Add cell type suffix to gene names to ensure uniqueness across cell types
          rownames(sub_mat) <- paste(valid_genes, ct, sep = "|")
          
          mat_list[[ct]] <- sub_mat
          
          anno_list[[ct]] <- data.frame(
            CellType = rep(ct, length(valid_genes)),
            row.names = rownames(sub_mat),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  
  final_mat <- do.call(rbind, mat_list)
  final_anno <- do.call(rbind, anno_list)
  
  # Z-score normalization per row (gene)
  if (!is.null(final_mat) && nrow(final_mat) > 0) {
    final_mat_scaled <- t(scale(t(final_mat)))
    final_mat_scaled[is.na(final_mat_scaled)] <- 0 
  } else {
    final_mat_scaled <- matrix(nrow = 0, ncol = 3)
  }
  
  final_anno$CellType <- factor(final_anno$CellType, levels = names(degs_info))
  return(list(mat = final_mat_scaled, row_anno = final_anno))
}

# Color palettes configuration
breaks_seq <- seq(-1.5, 1.5, length.out = 11)
colors_seq <- rev(brewer.pal(11, "RdBu"))  # Blue-White-Red gradient
col_fun <- colorRamp2(breaks_seq, colors_seq)

age_colors <- c("Young" = "#6BAED6", "Middle" = "#FD8D3C", "Old" = "#3674a2")

celltype_levels <- names(ca_degs_info)  
n_ct <- length(celltype_levels)
qual_cols <- brewer.pal(min(12, n_ct), "Set3")
if (n_ct > 12) qual_cols <- c(qual_cols, rainbow(n_ct - 12))
celltype_colors <- setNames(qual_cols, celltype_levels)

# Top Column Annotation (Age Groups)
col_anno <- HeatmapAnnotation(
  Age = c("Young", "Middle", "Old"),
  col = list(Age = age_colors),
  show_legend = TRUE,
  annotation_name_gp = gpar(fontsize = 12, fontface = "bold"),
  simple_anno_size = unit(0.5, "cm"),
  annotation_legend_param = list(
    Age = list(title = "Age group", title_gp = gpar(fontsize = 10))
  )
)

# Left Row Annotation Function (Cell Types)
make_row_anno <- function(row_anno_df) {
  rowAnnotation(
    CellType = row_anno_df$CellType,
    col = list(CellType = celltype_colors),
    show_legend = TRUE,
    annotation_name_gp = gpar(fontsize = 11, fontface = "bold"),
    simple_anno_size = unit(0.5, "cm"),
    width = unit(1, "cm"),
    annotation_legend_param = list(
      CellType = list(title = "Cell type", title_gp = gpar(fontsize = 10))
    )
  )
}

# Main Heatmap Drawing Function
draw_single_heatmap <- function(data_list, title_name) {
  mat <- data_list$mat
  
  Heatmap(
    matrix = mat,
    name = title_name,
    col = col_fun,
    column_title = title_name,
    column_title_gp = gpar(fontsize = 16, fontface = "bold", 
                           col = ifelse(title_name == "ca-Up", "#B2182B", "#2166AC")),
    cluster_columns = FALSE,
    show_column_names = TRUE,
    column_names_centered = TRUE,
    column_names_gp = gpar(fontsize = 13, fontface = "bold"),
    cluster_rows = TRUE,
    show_row_dend = FALSE,   
    row_split = data_list$row_anno$CellType,
    row_title_rot = 0,
    row_title_gp = gpar(fontsize = 10, fontface = "italic"),
    left_annotation = make_row_anno(data_list$row_anno),
    top_annotation = col_anno,
    show_row_names = FALSE,       
    border = TRUE,
    border_gp = gpar(col = "black", lwd = 0.8),
    heatmap_legend_param = list(
      title = "Z-score",
      direction = "vertical",      
      title_gp = gpar(fontsize = 11, fontface = "bold"),
      legend_height = unit(4, "cm"),
      legend_width = unit(0.6, "cm"),
      grid_width = unit(0.6, "cm"),
      color_bar = "continuous"     
    )
  )
}

# ==============================================================================
# STEP 4: Generate Data and Build Heatmaps
# ==============================================================================
up_data <- prepare_enhanced_data(degs_info = ca_degs_info, avg_matrix = avg_exp, direction = "up")
down_data <- prepare_enhanced_data(degs_info = ca_degs_info, avg_matrix = avg_exp, direction = "down")

ht_up <- draw_single_heatmap(up_data, "ca-Up")
ht_down <- draw_single_heatmap(down_data, "ca-Down")

# ==============================================================================
# STEP 5: Export Side-by-Side Heatmaps to PDF
# ==============================================================================
pdf("Results/Figures/Continuous_Age_DEGs_Heatmap.pdf", width = 10, height = 8)
grid.newpage()
pushViewport(viewport(layout = grid.layout(nr = 1, nc = 2, widths = unit(c(1, 1), "null"))))

pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
draw(ht_up, newpage = FALSE)
popViewport()

pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
draw(ht_down, newpage = FALSE)
popViewport()

grid.text("Continuous Age-related DEGs (ca-DEGs)", 
          y = unit(0.97, "npc"), 
          gp = gpar(fontsize = 20, fontface = "bold"))
dev.off()
