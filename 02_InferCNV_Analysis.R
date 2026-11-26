# ==============================================================================
# Script Name: 03_InferCNV_Analysis.R
# Description: This script performs Copy Number Variation (CNV) analysis using 
#              InferCNV to identify malignant epithelial cells. Fibroblasts and 
#              B cells are used as normal diploid reference cells.
# ==============================================================================

# Load required libraries
library(Seurat)
library(infercnv)
library(dplyr)

# Create necessary directories for organized outputs
dir.create("Data/InferCNV_Inputs", recursive = TRUE, showWarnings = FALSE)
dir.create("Results/InferCNV", recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# STEP 1: Prepare Input Matrices and Annotation Files
# ==============================================================================
# Subset Seurat object to include only target and reference cells
sce <- subset(scRNA_TNBC, celltype %in% c("Fibroblasts", "B_cell", "Epithelial"))

# Extract raw counts matrix
# Note: InferCNV requires raw counts, not normalized data
counts_matrix <- GetAssayData(sce, layer = 'counts', assay = 'RNA')

# Create and save cell annotation file
# Format: Cell_Barcode \t Cell_Type
cell_annotations <- data.frame(v1 = colnames(counts_matrix), v2 = sce@meta.data$celltype)
anno_file_path <- "Data/InferCNV_Inputs/cell_annotations.txt"
write.table(cell_annotations, file = anno_file_path, sep = '\t', 
            col.names = FALSE, row.names = FALSE, quote = FALSE)

# ==============================================================================
# STEP 2: Prepare Gene Coordinate File
# ==============================================================================
# IMPORTANT: Users must download the hg38 gene coordinate file and place it in the Data folder.
# Reference files can be found at: https://github.com/broadinstitute/infercnv/wiki
raw_pos_file <- "Data/human.gene.positions" # Ensure this file exists in your Data folder!

if(file.exists(raw_pos_file)){
  gene_pos <- read.table(raw_pos_file)
  # Remove duplicate gene names
  gene_pos_unique <- distinct(gene_pos, V7, .keep_all = TRUE)
  rownames(gene_pos_unique) <- gene_pos_unique$V7
  # Select standard columns: Gene_Name, Chromosome, Start, End
  gene_pos_final <- dplyr::select(gene_pos_unique, V7, V2, V3, V4)
  
  gene_pos_path <- 'Data/InferCNV_Inputs/geneLocate.txt'
  write.table(gene_pos_final, gene_pos_path, row.names = FALSE, col.names = FALSE, sep = '\t')
} else {
  stop("Gene coordinate file not found. Please provide 'human.gene.positions' in the Data/ folder.")
}

# ==============================================================================
# STEP 3: Create InferCNV Object
# ==============================================================================
infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix = counts_matrix,
  annotations_file = anno_file_path,
  delim = "\t",
  gene_order_file = gene_pos_path,
  # Define normal cells to be used as reference for CNV baseline
  ref_group_names = c("Fibroblasts", "B_cell") 
)

# ==============================================================================
# STEP 4: Run InferCNV Analysis
# ==============================================================================
# Note: Adjust 'num_threads' according to your machine's specifications. 
# A value of 4-8 is safe for most personal computers; use 48+ only on HPC servers.
n_cores <- 8 

infercnv_obj <- infercnv::run(
  infercnv_obj,
  cutoff = 0.1,                      # Threshold for 10x Genomics data (Use 1 for Smart-seq)
  out_dir = "Results/InferCNV",      # Organized output directory
  cluster_by_groups = TRUE,          # Cluster cells within defined cell types
  hclust_method = "ward.D2",
  analysis_mode = "subclusters",     # Ideal for identifying intra-tumor heterogeneity
  denoise = TRUE,                    # Apply noise filtering
  HMM = FALSE,                       # Skip Hidden Markov Model to save time
  plot_steps = FALSE,                # Skip intermediate plots to save time
  leiden_resolution = "auto",
  num_threads = n_cores              
)

# ==============================================================================
# STEP 5: Custom Visualization
# ==============================================================================
# Reload the final object (Useful if running visualization in a separate session)
infercnv_final <- readRDS("Results/InferCNV/run.final.infercnv_obj") 

# Plot the final CNV heatmap in PDF format with optimized parameters
plot_cnv(
  infercnv_final,
  out_dir = "Results/InferCNV", 
  output_filename = "infercnv_plot_final",
  x.range = "auto",
  x.center = 1,
  title = "InferCNV Profile (Malignant vs Normal)",
  color_safe_pal = FALSE,
  output_format = "pdf"
)