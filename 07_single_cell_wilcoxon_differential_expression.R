#!/usr/bin/env Rscript
# ==============================================================================
# Script: 07_single_cell_wilcoxon_differential_expression.R
# Project: SCID Multi-Omic Single-Cell and Spatial Atlas
# Description: Single-cell Wilcoxon rank-sum differential expression testing.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

base_dir <- getOption("scid.base_dir", default = file.path("D:", "Projects", "Ongoing projects", "SCID", "SCRIPT", "script-SCID"))
pp_dir   <- file.path(base_dir, "05_preprocessing", "GSE214693")
de_dir   <- file.path(base_dir, "08_differential_expression", "GSE214693")

dir.create(de_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] Running single-cell Wilcoxon differential expression tests...")

rds_path <- file.path(pp_dir, "GSE214693_seurat_annotated.rds")
if (!file.exists(rds_path)) {
  stop("[ERROR] Annotated Seurat object not found: ", rds_path)
}

seurat_obj <- readRDS(rds_path)
seurat_obj <- tryCatch(JoinLayers(seurat_obj), error = function(e) seurat_obj)

# 1. Overall SCID vs Control DEGs
Idents(seurat_obj) <- "group"
deg_all <- FindMarkers(seurat_obj, ident.1 = "SCID", ident.2 = "Control", test.use = "wilcox", min.pct = 0.1, logfc.threshold = 0.25)

deg_all_dt <- as.data.table(deg_all, keep.rownames = "gene")
deg_all_dt[, p_val_adj := p.adjust(p_val, method = "BH")]
deg_all_dt[, star := fifelse(p_val_adj < 0.001, "***", fifelse(p_val_adj < 0.01, "**", fifelse(p_val_adj < 0.05, "*", "ns")))]
fwrite(deg_all_dt, file.path(de_dir, "DEGs_SCID_vs_Control_all.csv"))

# 2. Intra-Lineage DEGs per Cell Type
celltypes <- unique(seurat_obj$celltype)
deg_list  <- list()

for (ct in celltypes) {
  sub_obj <- subset(seurat_obj, subset = celltype == ct)
  if (length(unique(sub_obj$group)) < 2) next
  
  Idents(sub_obj) <- "group"
  tryCatch({
    deg_ct <- FindMarkers(sub_obj, ident.1 = "SCID", ident.2 = "Control", test.use = "wilcox", min.pct = 0.1, logfc.threshold = 0.15)
    dt <- as.data.table(deg_ct, keep.rownames = "gene")
    dt[, celltype := ct]
    dt[, p_val_adj := p.adjust(p_val, method = "BH")]
    dt[, star := fifelse(p_val_adj < 0.001, "***", fifelse(p_val_adj < 0.01, "**", fifelse(p_val_adj < 0.05, "*", "ns")))]
    deg_list[[ct]] <- dt
  }, error = function(e) NULL)
}

deg_by_ct <- rbindlist(deg_list, fill = TRUE)
fwrite(deg_by_ct, file.path(de_dir, "DEGs_SCID_vs_Control_by_celltype.csv"))

message("[SUCCESS] Single-cell Wilcoxon differential expression completed successfully.")
