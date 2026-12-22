# ==============================================================================
# Title:       01_query_rnaseq_data.R
# Description: Use Census API to view metadata and query single cell RNA-seq data 
#              for CD4+ T cells from nasal tissue. Export as a Seurat Object.
# Author:      Yunna Kim
# Date:        2026-12-16
# R Version:   4.5.2
# ==============================================================================

# Use Census API to Query desired data as a Seurat Object

library(cellxgene.census)
library(dplyr)
library(Seurat)

# Open the Census
census <- open_soma(census_version = "2025-01-30")

# --------- Dataset ---------
# Determine the appropriate dataset ID
datasets_df <- census$get("census_info")$get("datasets")$read()$concat() %>% as.data.frame()

# --------- Metadata ---------

# Set filter on metadata to obtain relevant observations
meta_filter <- "tissue == 'nose' & disease %in% c('normal','chronic rhinitis') & cell_type == 'CD4-positive, alpha-beta T cell'"

# Access the cell metadata (obs) for Homo sapiens
cell_metadata <- census$get("census_data")$get("homo_sapiens")$get("obs")

# Read the filtered cell metadata
cell_metadata <- cell_metadata$read(
  value_filter = meta_filter,
  column_names = c("dataset_id", "cell_type", "tissue", "disease", "donor_id"))

# Concatenates results to an Arrow Table
cell_metadata <-  cell_metadata$concat()
# Convert to R tibble (dataframe)
cell_metadata <-  as.data.frame(cell_metadata)
# View cell_metadata

# --------- RNA-seq data ---------

#Query the RNA-seq data from census

# Retrieve normalized RNA expression data as a Seurat object and filter for desired observations
seurat_obj <- cellxgene.census::get_seurat(
  census=census, organism = "homo_sapiens", 
  obs_value_filter = meta_filter,  # Filtering based on cell metadata
  var_value_filter = NULL,  # Filtering based on selected genes, we will take all genes that were measured for the cells chosen
  X_layers = c(counts = "normalized"),  # Retrieve normalized counts for each variable
  obs_column_names = c("cell_type", "tissue_general", "tissue", "disease", "donor_id"))  # Include relevant metadata

census$close()

# Print the Seurat object summary
print(seurat_obj)

#save queried data to file for future use
library(here)

# Save the Seurat object
saveRDS(seurat_obj, file = here("data", "seurat_raw.rds"))
