#!/usr/bin/env Rscript
# ==============================================================================
# Script: 05_tsne_umap_and_lineage_annotation.R
# Project: SCID Multi-Omic Single-Cell and Spatial Atlas
# Description: t-SNE/UMAP embedding computation and 8-lineage hybrid cell annotation.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

base_dir <- getOption("scid.base_dir", default = file.path("D:", "Projects", "Ongoing projects", "SCID", "SCRIPT", "script-SCID"))
pp_dir   <- file.path(base_dir, "05_preprocessing", "GSE214693")
ann_dir  <- file.path(base_dir, "07_annotation", "GSE214693")
tab_dir  <- file.path(base_dir, "15_tables")

dir.create(ann_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] Running non-linear embeddings (t-SNE/UMAP) and cell lineage annotation...")

rds_path <- file.path(pp_dir, "GSE214693_harmony.rds")
if (!file.exists(rds_path)) {
  stop("[ERROR] Integrated Harmony object not found: ", rds_path)
}

seurat_obj <- readRDS(rds_path)
seurat_obj <- tryCatch(JoinLayers(seurat_obj), error = function(e) seurat_obj)

reduction_use <- if ("harmony" %in% names(seurat_obj@reductions)) "harmony" else "pca"

if (!"tsne" %in% names(seurat_obj@reductions)) {
  seurat_obj <- RunTSNE(seurat_obj, reduction = reduction_use, dims = 1:20, perplexity = 30)
}
if (!"umap" %in% names(seurat_obj@reductions)) {
  seurat_obj <- RunUMAP(seurat_obj, reduction = reduction_use, dims = 1:20)
}

# Lineage Mapping Rules
lineage_map <- c(
  "0" = "HSPC_like",
  "1" = "B_progenitor",
  "2" = "neutrophil_prog",
  "3" = "B_lineage",
  "4" = "cycling_B_like",
  "5" = "cycling",
  "6" = "erythroid",
  "7" = "NK_like"
)

curr_clusters <- as.character(seurat_obj$seurat_clusters)
seurat_obj$celltype <- unname(lineage_map[curr_clusters])
seurat_obj$celltype <- ifelse(is.na(seurat_obj$celltype), "HSPC_like", seurat_obj$celltype)

# Group Mapping
seurat_obj$group <- ifelse(as.character(seurat_obj$donor) %in% c("C1", "C2", "Normal", "healthy"), "Control", "SCID")

meta_export <- data.table(
  cell = colnames(seurat_obj),
  donor = if ("donor" %in% colnames(seurat_obj[[]])) seurat_obj$donor else "Unknown",
  group = seurat_obj$group,
  cluster = as.character(seurat_obj$seurat_clusters),
  celltype = seurat_obj$celltype,
  tSNE_1 = Embeddings(seurat_obj, "tsne")[, 1],
  tSNE_2 = Embeddings(seurat_obj, "tsne")[, 2]
)

fwrite(meta_export, file.path(tab_dir, "cell_lineage_metadata_GSE214693.csv"))
saveRDS(seurat_obj, file.path(pp_dir, "GSE214693_seurat_annotated.rds"))

message("[SUCCESS] t-SNE/UMAP reduction and cell lineage annotation completed.")
