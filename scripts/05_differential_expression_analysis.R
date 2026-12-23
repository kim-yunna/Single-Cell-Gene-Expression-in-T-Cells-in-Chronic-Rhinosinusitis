# ==============================================================================
# Title:       05_differential_expression_analysis.R
# Description: Identify differentially expressed genes in normal vs rhinitis groups
#              Compare expression of T-cell markers and Cytokines
# Author:      Yunna Kim
# Date:        2026-12-16
# R Version:   4.5.2
# ==============================================================================

seurat_all <- readRDS(here("data", "seurat_annotated.rds"))  #seurat object from script 02

library(Seurat)
library(here)

Idents(seurat_all) <- "disease"

# Identify diferentially expressed genes between normal vs rhinitis
de_unadj <- FindMarkers(seurat_all, ident.1 = "normal", ident.2 = "chronic rhinitis")
# Review top deferentially expressed genes
head(de_unadj, n=30)
# save the results
saveRDS(de_unadj, file = here("output", "de_genes_unadjusted.rds"))

sig_genes_unadj <- rownames(de_unadj)[de_unadj$p_val_adj <= 0.05]
print(sig_genes_unadj)

#include latent variables to correct for batch effects by common donors
de_adj <- FindMarkers(
  seurat_all,
  ident.1 = "normal",
  ident.2 = "chronic rhinitis",
  test.use = "MAST",
  latent.vars = c("donor_id")
)
head(de_adj, n=30)
# save the results
saveRDS(de_adj, file = here("output", "de_genes_adjusted.rds"))

sig_genes_adj <- rownames(de_adj)[de_adj$p_val_adj <= 0.05]
print(sig_genes_adj)


# Visualize significant DE genes
vplot_sig_genes <- VlnPlot(seurat_all, features = sig_genes_adj, group.by = "disease")
vplot_sig_genes

#Save plots using here()
ggsave(here("output", "plots", "sig_genes_violin_plot.png"), plot = vplot_sig_genes, width = 13, height = 5, dpi = 300)


#------ Compare expression of T-cell markers/cytokines -------------

library(ggplot2)
library(patchwork)

#Categorize T-cell markers <https://www.biocompare.com/Editorial-Articles/569888-A-Guide-to-T-Cell-Markers/>
th1_markers <- c("IFNG", "IL2", "STAT4", "TNF") #IL6, IL12 not found
th2_markers <- c("IL10RA", "IL10RB", "STAT6", "GATA3") #IL4 not detected
th17_markers <- c("IL17A","IL26", "CCR6", "KLRB1", "IL22") #IL25, CD196 not detected
treg_markers <- c("TGFB1", "CTLA4", "IL2RA", "FOXP3")

# Dot plots
dot_th1 <- DotPlot(seurat_all, features = th1_markers, group.by = "disease") + ggtitle("Th1 Markers")
dot_th2 <- DotPlot(seurat_all, features = th2_markers, group.by = "disease") + ggtitle("Th2 Markers")
dot_th17 <- DotPlot(seurat_all, features = th17_markers, group.by = "disease") + ggtitle("Th17 Markers")
dot_treg <- DotPlot(seurat_all, features = treg_markers, group.by = "disease") + ggtitle("Treg Markers")

# rescale percent expressed to a common scale
size_limits <- c(0, 50)
size_breaks <- seq(0, 50, by = 10)

unify_size <- function(p) {
  p + scale_size(
    name = "Percent Expressed",
    limits = size_limits,
    breaks = size_breaks,
    range = c(0.1, 10)   # adjust min/max dot radius to taste
  )
}

p_th1  <- unify_size(dot_th1)
p_th2  <- unify_size(dot_th2)
p_th17 <- unify_size(dot_th17)
p_treg <- unify_size(dot_treg)

combined_dots <- (p_th1 | p_th2) / (p_th17 | p_treg) +
  plot_layout(guides = "collect")

combined_dots

# Save to one image
#Save plots using here()
ggsave(here("output", "plots", "tcell_markers_dotplots.png"), plot = combined_dots, width = 15, height = 10, dpi = 1000)

# ----------- Vizualize expression of T-cell markers by Subtype ----------------

# Violin plot for Th1 Markers
seurat_th1 <- subset(seurat_all, subset = tcell_type == "Th1 cells")
vplot_th1 <- VlnPlot(seurat_th1, features = th1_markers, group.by = "disease", ncol = 2)
vplot_th1

#Save plots using here()
ggsave(here("output", "plots", "th1_violin_plot.png"), plot = vplot_th1, width = 20, height = 10, dpi = 300)


# Violin plot for Th2 Markers
seurat_th2 <- subset(seurat_all, subset = tcell_type == "Th2 cells")
vplot_th2 <- VlnPlot(seurat_th2, features = th2_markers, group.by = "disease", ncol = 2)
vplot_th2

#Save plots using here()
ggsave(here("output", "plots", "th2_violin_plot.png"), plot = vplot_th2, width = 20, height = 10, dpi = 300)


# Violin plot for Th17 Markers
seurat_th17 <- subset(seurat_all, subset = tcell_type == "Th17 cells")
vplot_th17 <- VlnPlot(seurat_th17, features = th17_markers, group.by = "disease", ncol = 2)
vplot_th17

#Save plots using here()
ggsave(here("output", "plots", "th17_violin_plot.png"), plot = vplot_th17, width = 20, height = 10, dpi = 300)

# Violin plot for Treg Markers
seurat_treg <- subset(seurat_all, subset = tcell_type == "T regulatory cells")
vplot_treg <- VlnPlot(seurat_treg, features = treg_markers, group.by = "disease", ncol = 2)
vplot_treg

#Save plots using here()
ggsave(here("output", "plots", "treg_violin_plot.png"), plot = vplot_treg, width = 20, height = 10, dpi = 300)

