# ==============================================================================
# Title:       04_cluster_analysis.R
# Description: Unintegrated PCA clustering versus Integrated Harmony clustering
#              to control for batch effect; UMAP visualizations
# Author:      Yunna Kim
# Date:        2026-12-16
# R Version:   4.5.2
# ==============================================================================

# --------- Perform Clustering Analysis ---------
library(dplyr)
library(Seurat)

seurat_all <- readRDS("data/seurat_annotated.rds") #seurat object from script 02
# Following Seurat documentation from NIH: https://bioinformatics.ccr.cancer.gov/docs/getting-started-with-scrna-seq/IntroToR_Seurat/
seurat_all <- seurat_all %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50)
# Get top PCA loadings (genes contributing most to PCA)
top_pca_genes <- Loadings(seurat_all, reduction = "pca")[, 1:3]  # First 2 PCs (UMAP uses these)
head(top_pca_genes, 10)

# --------- Visualize differences in expression by UMAP --------
n_dims <- 1:20
# Unintegrated clustering
seurat_pca <- seurat_all %>%
  RunUMAP(dims = n_dims) %>%
  FindNeighbors(dims = n_dims) %>%
  FindClusters(resolution = 0.8)

# Harmony-integrated clustering
library(harmony)
seurat_harmony <- seurat_all %>%
  RunHarmony(
    group.by.vars = c("donor_id"), #use harmony to regress out relationships regress out donor-specific batch effects
    reduction.use = "pca",
    reduction.save = "harmony",
    dims.use = n_dims
  ) %>%
  FindNeighbors(reduction = "harmony", dims = n_dims) %>%
  FindClusters(resolution = 0.8) %>%
  RunUMAP(reduction = "harmony", dims = n_dims)


#----------- Visualize in UMAP ------------------
library(ggplot2)
library(patchwork)

# group by seurat cluster
p_cluster_pca <- DimPlot(seurat_pca, reduction = "umap", group.by = "seurat_clusters", label = FALSE, alpha = 0.65) + NoLegend()
p_cluster_har <- DimPlot(seurat_harmony, reduction = "umap", group.by = "seurat_clusters", label = FALSE, alpha = 0.65) + NoLegend()
p_cluster <- (p_cluster_pca | p_cluster_har) + plot_layout(guides = "collect")

#group by disease status 
p_disease_pca <- DimPlot(seurat_pca, reduction = "umap", group.by = "disease", label = FALSE, alpha = 0.65)
p_disease_har <- DimPlot(seurat_harmony, reduction = "umap", group.by = "disease", label = FALSE, alpha = 0.65) 
p_disease <- (p_disease_pca | p_disease_har) + plot_layout(guides = "collect")

#group by T-cell type
p_tcell_pca <- DimPlot(seurat_pca, reduction = "umap", group.by = "tcell_type", label = FALSE, alpha = 0.65)
p_tcell_har <- DimPlot(seurat_harmony, reduction = "umap", group.by = "tcell_type", label = FALSE, alpha = 0.65) 
p_tcell <- (p_tcell_pca | p_tcell_har) + plot_layout(guides = "collect")

p_cluster
p_disease
p_tcell

library(here)

#Save plots using here()
ggsave(here("output", "plots", "umap_clusters.png"), plot = p_cluster, width = 13, height = 5, dpi = 300)
ggsave(here("output", "plots", "umap_disease.png"),  plot = p_disease, width = 13, height = 5, dpi = 300)
ggsave(here("output", "plots", "umap_tcell.png"),    plot = p_tcell,   width = 13, height = 5, dpi = 300)


