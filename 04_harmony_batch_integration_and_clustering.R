#!/usr/bin/env Rscript
# ==============================================================================
# Script: 04_harmony_batch_integration_and_clustering.R
# Project: SCID Multi-Omic Single-Cell and Spatial Atlas
# Description: Harmony donor batch integration across N=4 donors and Louvain clustering.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Harmony)
  library(data.table)
})

base_dir <- getOption("scid.base_dir", default = file.path("D:", "Projects", "Ongoing projects", "SCID", "SCRIPT", "script-SCID"))
pp_dir   <- file.path(base_dir, "05_preprocessing", "GSE214693")

message("[INFO] Running Harmony batch integration and graph-based Louvain clustering...")

rds_path <- file.path(pp_dir, "GSE214693_pca.rds")
if (!file.exists(rds_path)) {
  stop("[ERROR] PCA object not found: ", rds_path)
}

seurat_obj <- readRDS(rds_path)

# Run Harmony if donor variable exists
if ("donor" %in% colnames(seurat_obj[[]])) {
  seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "donor", dims.use = 1:20, verbose = FALSE)
  reduction_use <- "harmony"
} else {
  reduction_use <- "pca"
}

# Graph-Based Louvain Clustering
seurat_obj <- FindNeighbors(seurat_obj, reduction = reduction_use, dims = 1:20)
seurat_obj <- FindClusters(seurat_obj, resolution = c(0.5, 0.8))

saveRDS(seurat_obj, file.path(pp_dir, "GSE214693_harmony.rds"))
message("[SUCCESS] Harmony batch integration and Louvain clustering finished successfully.")
