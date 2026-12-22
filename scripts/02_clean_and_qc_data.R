# ==============================================================================
# Title:       02_clean_and_qc_data.R
# Description: Quality control for genes with sufficient expression and
#              replace Ensembl gene IDs with readable symbols, annotate T-cell types
# Author:      Yunna Kim
# Date:        2026-12-16
# R Version:   4.5.2
# ==============================================================================

library(dplyr)
library(Seurat)
library(here)
# Following Seurat documentation from NIH: https://bioinformatics.ccr.cancer.gov/docs/getting-started-with-scrna-seq/IntroToR_Seurat/
seurat_obj <- readRDS(here("data", "seurat_raw.rds")) #seurat object from script 01

# --------- QUALITY CONTROL (QC) ---------

num_genes_remaining <- length(rownames(seurat_obj))
print(paste("Starting number of genes:", num_genes_remaining))

# Remove genes that are not expressed in any cell
seurat_obj <- subset(seurat_obj, features = rownames(seurat_obj)[Matrix::rowSums(GetAssayData(seurat_obj, layer = "counts")) > 0])
# check genes remaining
num_genes_remaining <- length(rownames(seurat_obj))
print(paste("Number of genes remaining after QC1:", num_genes_remaining))

# Filter out genes with very low expression (optional)
min_cells <- 3  # Set minimum number of cells a gene must be detected in
seurat_obj <- subset(seurat_obj, features = rownames(seurat_obj)[Matrix::rowSums(GetAssayData(seurat_obj, layer = "counts") > 0) >= min_cells])
# check genes remaining
num_genes_remaining <- length(rownames(seurat_obj))
print(paste("Number of genes remaining after QC2:", num_genes_remaining))



# ------ Replace Ensembl IDs with gene symbols for readability ----------
library(biomaRt)

# Connect to the Ensembl BioMart database 
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
# Extract Ensembl IDs from PCA results
ensembl_ids <- rownames(seurat_obj)

# Query BioMart to retrieve Gene Symbols
gene_conversion <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = ensembl_ids,
  mart = ensembl
)
# Ensure no missing values and remove duplicates
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "" & !duplicated(gene_conversion$ensembl_gene_id), ]
rownames(gene_conversion) <- gene_conversion$ensembl_gene_id

# Ensure only matching Ensembl IDs are used
common_ensembl_ids <- intersect(rownames(seurat_obj), gene_conversion$ensembl_gene_id)

# Subset gene_conversion to only contain matching IDs
gene_conversion_filtered <- gene_conversion[gene_conversion$ensembl_gene_id %in% common_ensembl_ids, ]

# Set Ensembl IDs as rownames for easier merging
rownames(gene_conversion_filtered) <- gene_conversion_filtered$ensembl_gene_id

# Extract current row names (Ensembl IDs) in Seurat object
ensembl_ids <- rownames(seurat_obj)

# Replace Ensembl IDs with Gene Symbols where available
new_gene_names <- gene_conversion_filtered[ensembl_ids, "hgnc_symbol"]

# Keep original Ensembl ID where no symbol is found
new_gene_names[is.na(new_gene_names)] <- ensembl_ids[is.na(new_gene_names)]

# Extract raw counts and update rownames
counts_matrix <- GetAssayData(seurat_obj, layer = "counts")
rownames(counts_matrix) <- new_gene_names  # Apply the new names here

# Create a new Seurat object with updated gene names
seurat_obj <- CreateSeuratObject(counts = counts_matrix, meta.data = seurat_obj@meta.data)

rownames(seurat_obj) # check that the row names are set to gene IDs

# --------- Annotated T-cell subtypes ---------
library(SingleR)
library(celldex)
library(SingleCellExperiment)


# Use Monaco Immune Data to label T-cells by subtype
monaco_ref <- MonacoImmuneData()

# Restrict reference labels to Th1, Th2, and Treg cells
selected_labels <- c("Th1 cells", "Th2 cells","Th17 cells", "T regulatory cells")

# Filter the reference dataset to include only the selected labels
monaco_ref_filtered <- monaco_ref[, monaco_ref$label.fine %in% selected_labels]

# Convert Seurat object to a SingleCellExperiment format
SCE_all <- as.SingleCellExperiment(seurat_named)

# Annotate CD4+ T cells with Monaco Immune Data reference (using label.fine for detailed annotation)
SCAnn <- SingleR(test = SCE_all, ref = monaco_ref_filtered, labels = monaco_ref_filtered$label.fine)

# Store the predicted labels in the Seurat object metadata
seurat_obj$tcell_type <- SCAnn$labels

# Save cleaned and annotated data as file
saveRDS(seurat_obj, file = here("data", "seurat_annotated.rds"))
