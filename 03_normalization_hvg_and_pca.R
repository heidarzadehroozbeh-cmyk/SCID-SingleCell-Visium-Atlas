#!/usr/bin/env Rscript
# ==============================================================================
# Script: 03_normalization_hvg_and_pca.R
# Project: SCID Multi-Omic Single-Cell and Spatial Atlas
# Description: LogNormalization, VST Highly Variable Gene (HVG) selection, and PCA.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

base_dir <- getOption("scid.base_dir", default = file.path("D:", "Projects", "Ongoing projects", "SCID", "SCRIPT", "script-SCID"))
pp_dir   <- file.path(base_dir, "05_preprocessing", "GSE214693")

message("[INFO] Executing LogNormalization, VST feature selection, and PCA...")

rds_path <- file.path(pp_dir, "GSE214693_filtered_qc.rds")
if (!file.exists(rds_path)) {
  stop("[ERROR] QC filtered object not found: ", rds_path)
}

seurat_obj <- readRDS(rds_path)

# 1. LogNormalization
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

# 2. VST Feature Selection (top 2,000 HVGs)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)

# 3. Scaling & Principal Component Analysis
all_genes <- rownames(seurat_obj)
seurat_obj <- ScaleData(seurat_obj, features = all_genes)
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj), npcs = 30, verbose = FALSE)

saveRDS(seurat_obj, file.path(pp_dir, "GSE214693_pca.rds"))
message("[SUCCESS] Normalization, HVG selection, and PCA completed.")
