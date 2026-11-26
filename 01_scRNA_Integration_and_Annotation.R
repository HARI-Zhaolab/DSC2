setwd("D:/workspace/初步图260513/代码/")
# ==============================================================================
# Script Name: 01_scRNA_Integration_and_Annotation.R
# Description: This script performs data normalization, dimensionality reduction, 
#              batch effect correction (Harmony), clustering, and cell type 
#              annotation for the TNBC single-cell RNA-seq dataset.
# ==============================================================================

# Load required libraries
library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)
library(clustree)

# Create output directories if they don't exist
dir.create("Results", showWarnings = FALSE)
dir.create("Results/Figures", showWarnings = FALSE)

# Define custom color palette
zzm60colors <- c('#4b6aa8','#3ca0cf','#c376a7','#ad98c3','#cea5c7',
                 '#53738c','#a5a9b0','#a78982','#696a6c','#92699e',
                 '#d69971','#df5734','#6c408e','#ac6894','#d4c2db',
                 '#537eb7','#83ab8e','#ece399','#405993','#cc7f73',
                 '#b95055','#d5bb72','#bc9a7f','#e0cfda','#d8a0c0',
                 '#e6b884','#b05545','#d69a55','#64a776','#cbdaa9',
                 '#efd2c9','#da6f6d','#ebb1a4','#a44e89','#a9c2cb',
                 '#b85292','#6d6fa0','#8d689d','#c8c7e1','#d25774',
                 '#c49abc','#927c9a','#3674a2','#9f8d89','#72567a',
                 '#63a3b8','#c4daec','#61bada','#b7deea','#e29eaf',
                 '#4490c4','#e6e2a3','#de8b36','#c4612f','#9a70a8',
                 '#76a2be','#408444','#c6adb0','#9d3b62','#2d3462')

# ==============================================================================
# STEP 1: Preprocessing and Dimensionality Reduction
# ==============================================================================
# Note: Assuming 'scRNA_TNBC' is a pre-loaded Seurat object containing raw counts

scRNA_TNBC <- scRNA_TNBC %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)

# ==============================================================================
# STEP 2: Batch Effect Correction (Harmony)
# ==============================================================================
# Integrate datasets across different samples ('orig.ident')
scRNA_TNBC <- RunHarmony(scRNA_TNBC, group.by.vars = "orig.ident")

# ==============================================================================
# STEP 3: Clustering and UMAP visualization
# ==============================================================================
scRNA_TNBC <- FindNeighbors(scRNA_TNBC, reduction = "harmony", dims = 1:15) 
scRNA_TNBC <- FindClusters(scRNA_TNBC, resolution = seq(0.1, 0.9, by = 0.1))

scRNA_TNBC <- RunUMAP(scRNA_TNBC, reduction = "harmony", dims = 1:15)

# Determine the optimal clustering resolution using clustree
# pdf("Results/Figures/Clustree_Resolution.pdf", width = 8, height = 10)
# clustree(scRNA_TNBC, prefix = "RNA_snn_res.")
# dev.off()

# Based on clustree evaluation, resolution 0.5 was selected for downstream analysis
Idents(scRNA_TNBC) <- "RNA_snn_res.0.5"

# Save clustering UMAP plot
pdf(file = "Results/Figures/UMAP_Clusters_res0.5.pdf", width = 8, height = 6)
DimPlot(scRNA_TNBC, reduction = "umap", group.by = "RNA_snn_res.0.5", 
        cols = zzm60colors, label = TRUE) + 
  ggtitle("Clusters (Resolution 0.5)")
dev.off()

# ==============================================================================
# STEP 4: Cell Type Annotation based on Canonical Markers
# ==============================================================================
# Plot classical lineage markers
pdf(file = "Results/Figures/DotPlot_Canonical_Markers.pdf", width = 10, height = 5)
DotPlot(scRNA_TNBC, features = c(
  'CD24', 'KRT19', 'KRT18',      # Epithelial
  'MS4A1', 'CD79A', 'MZB1',      # B-cell
  'CD3D', 'CD3E', 'CD2',         # T-cell
  'CD68', 'LYZ', 'TYROBP',       # Myeloid
  'CLDN5', 'FLT1', 'RAMP2',      # Endothelial
  'COL1A1', 'DCN', 'C1R',        # Fibroblast
  'TPM2', 'TAGLN', 'RGS5'        # Pericyte
)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()

# Assign cell types to clusters
n_clusters <- length(unique(scRNA_TNBC@meta.data$RNA_snn_res.0.5))
celltype_df <- data.frame(ClusterID = 0:(n_clusters - 1), 
                          celltype = 'Unknown')

celltype_df[celltype_df$ClusterID %in% c(1, 5, 6, 8, 12), 'celltype'] <- 'Epithelial'
celltype_df[celltype_df$ClusterID %in% c(4), 'celltype'] <- 'Fibroblasts'
celltype_df[celltype_df$ClusterID %in% c(7), 'celltype'] <- 'Endothelial' 
celltype_df[celltype_df$ClusterID %in% c(3, 14, 16), 'celltype'] <- 'Myeloid' 
celltype_df[celltype_df$ClusterID %in% c(0, 2, 17, 18, 19, 20, 21), 'celltype'] <- 'T_cell'
celltype_df[celltype_df$ClusterID %in% c(9, 10), 'celltype'] <- 'B_cell'
celltype_df[celltype_df$ClusterID %in% c(11, 13, 15), 'celltype'] <- 'Pericyte'

# Map the cell types back to the Seurat object metadata
scRNA_TNBC@meta.data$celltype <- "Unknown"
for (i in 1:nrow(celltype_df)) {
  scRNA_TNBC@meta.data[which(scRNA_TNBC@meta.data$RNA_snn_res.0.5 == celltype_df$ClusterID[i]), 'celltype'] <- celltype_df$celltype[i]
}

# Set cell type as the active identity
Idents(scRNA_TNBC) <- scRNA_TNBC$celltype

# ==============================================================================
# STEP 5: Final Visualization
# ==============================================================================
# Save UMAP plot colored by annotated cell types
pdf(file = "Results/Figures/UMAP_CellTypes.pdf", width = 8, height = 6)
DimPlot(scRNA_TNBC, reduction = 'umap', group.by = 'celltype', 
        cols = zzm60colors, label = TRUE) + 
  ggtitle("Cell Type Annotation")
dev.off()



# Save processed Seurat object (Uncomment to run)
# saveRDS(scRNA_TNBC, file = "Results/scRNA_TNBC_Annotated.rds")