# Conversion from Seurat objects to h5ad (AnnData) Python objects via zellkonverter

# Load packages
library(Seurat)
library(ggplot2)
library(sctransform)
library(glmGamPoi)
library(dplyr)
library(zellkonverter) # necessary for the conversion
library(SingleCellExperiment) # intermediate state
library(scater)

# Import Seurat object
seurat_obj <- readRDS("seurat_object.rds")


# From rds to h5ad (Scanpy) via zellkonverter

# Convert to SingleCellExperiment (SCE) object, from Bioconductor
seurat_obj <- JoinLayers(
  seurat_obj,
  assay = "RNA"
)

sce <- as.SingleCellExperiment(seurat_obj) # seurat object to sce object via SingleCellExperiment package

head(colData(sce)) # access metadata
plotReducedDim(sce, "UMAP", colour_by = "metadata_col_n") # as Seurat's DimPlot

# Store in h5ad format for Scanpy
writeH5AD(sce, "h5ad_object.h5ad")

# Load the h5ad back to sce
sce <- readH5AD("h5ad_object.h5ad")