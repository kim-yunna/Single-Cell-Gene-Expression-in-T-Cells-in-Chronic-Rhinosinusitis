# ===================================================================================
# Title:       03_preliminary_analysis.R
# Description: Group balance - count observation in disease groups, count observations
#              per donor, compare proportion of t-cell subtypes in disease groups
# Author:      Yunna Kim
# Date:        2026-12-16
# R Version:   4.5.2
# =================================================================================


library(dplyr)
library(Seurat)
#load cleaned and annotated data 
seurat_all <- readRDS(here("data", "seurat_annotated.rds")) #seurat object from script 02

# ---------- Observations per disease group (class imbalance) -----------
disease_counts <- table(
  factor(seurat_all$disease, levels = c("normal", "chronic rhinitis"))
)
disease_counts #count observations in each comparison group

# ---------- Observations per donor ID (donor skew) -----------
donor_by_disease <- table(
  Donor   = seurat_obj$donor_id,
  Disease = factor(seurat_obj$disease, levels = c("normal", "chronic rhinitis"))
)

# Keep only donors with at least 1 cell across the target disease groups
active_donors    <- rowSums(donor_by_disease) > 0
donor_by_disease <- donor_by_disease[active_donors, , drop = FALSE]

# Add row totals and column totals (578 normal, 126 chronic rhinitis, 704 total)
donor_summary <- cbind(donor_by_disease, Total = rowSums(donor_by_disease))
donor_summary <- rbind(donor_summary, Total = colSums(donor_summary))
donor_summary

# --------- Compare proportion of T-cell subtypes ---------

# Subset Seurat into 'chronic rhinitis', 'normal' groups
Idents(seurat_all) <- "disease"
seurat_normal <- subset(seurat_all, idents = "normal")
seurat_rhinitis <- subset(seurat_all, idents = "chronic rhinitis")

df_rhinitis_tcells <- as.data.frame(table(seurat_rhinitis$tcell_type))
colnames(df_rhinitis_tcells) <- c("Cell_Type", "Cell_Count") # Rename the columns for clarity
df_rhinitis_tcells$Proportion <- df_rhinitis_tcells$Cell_Count /sum(df_rhinitis_tcells$Cell_Count) # Calculate the proportion of each cell type
print(df_rhinitis_tcells)

df_normal_tcells <- as.data.frame(table(seurat_normal$tcell_type)) 
colnames(df_normal_tcells) <- c("Cell_Type", "Cell_Count") # Rename the columns for clarity
df_normal_tcells$Proportion <- df_normal_tcells$Cell_Count / sum(df_normal_tcells$Cell_Count) # Calculate the proportion of each cell type
print(df_normal_tcells)



