# ==============================================================================
# Title:       01_query_rnaseq_data.R
# Description: Use Census API to view metadata and query single cell RNA-seq data 
#              for CD4+ T cells from nasal tissue. Export as a Seurat Object.
# Author:      Yunna Kim
# Date:        2026-12-16
# R Version:   4.5.1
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
# Inspect the dataframe to find the desired dataset ID
#dataset_title: An integrated cell atlas of the human lung in health and disease (full)
#dataframe_id: 9f222629-9e39-47d0-b83f-e08d610c7479

# --------- Metadata ---------

# Access the cell metadata (obs) for Homo sapiens
cell_metadata <- census$get("census_data")$get("homo_sapiens")$get("obs")

# Read the filtered cell metadata
cell_metadata <- cell_metadata$read(
  value_filter = "dataset_id == '9f222629-9e39-47d0-b83f-e08d610c7479' & tissue == 'nose' & disease %in% c('normal','chronic rhinitis') & cell_type == 'T cell'",
  column_names = c("dataset_id", "cell_type", "tissue", "disease", "donor_id"))

# Concatenates results to an Arrow Table
cell_metadata <-  cell_metadata$concat()
# Convert to R tibble (dataframe)
cell_metadata <-  as.data.frame(cell_metadata)

# --------- RNA-seq data ---------

#Query the RNA-seq data from census

# Define cell metadata filter
obs_value_filter <- "dataset_id == '9f222629-9e39-47d0-b83f-e08d610c7479' & tissue == 'nose' & disease %in% c('normal','chronic rhinitis') & cell_type == 'T cell'"

# Retrieve normalized RNA expression data as a Seurat object and filter for desired observations
seurat_obj <- cellxgene.census::get_seurat(
  census=census, organism = "homo_sapiens", 
  obs_value_filter = obs_value_filter,  # Filtering based on cell metadata
  var_value_filter = NULL,  # Filtering based on selected genes, we will take all genes that were measured for the cells chosen
  X_layers = c(counts = "normalized"),  # Retrieve normalized counts for each variable
  obs_column_names = c("cell_type", "tissue_general", "tissue", "disease", "donor_id"))  # Include relevant metadata

# Print the Seurat object summary
print(seurat_obj)

census$close()