#!/usr/bin/env Rscript
# ==============================================================================
# Script: 08_pseudobulk_deseq2_aggregation_and_testing.R
# Project: SCID Multi-Omic Single-Cell and Spatial Atlas
# Description: Implements donor-level Pseudobulk aggregation and DESeq2 differential
#              testing to strictly control pseudoreplication (N=4 donors).
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(DESeq2)
  library(Matrix)
  library(data.table)
})

base_dir <- getOption("scid.base_dir", default = file.path("D:", "Projects", "Ongoing projects", "SCID", "SCRIPT", "script-SCID"))
pp_dir   <- file.path(base_dir, "05_preprocessing", "GSE214693")
de_dir   <- file.path(base_dir, "08_differential_expression", "GSE214693")
tab_dir  <- file.path(base_dir, "15_tables")

dir.create(de_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] Starting Pseudobulk DESeq2 donor-level differential expression...")

rds_path <- file.path(pp_dir, "GSE214693_seurat_annotated.rds")
if (!file.exists(rds_path)) {
  stop("[ERROR] Annotated Seurat object not found: ", rds_path)
}

seurat_obj <- readRDS(rds_path)
seurat_obj <- tryCatch(JoinLayers(seurat_obj), error = function(e) seurat_obj)

raw_counts <- GetAssayData(seurat_obj, slot = "counts")
donors     <- unique(seurat_obj$donor)

pb_counts_list <- list()
col_meta_list  <- list()

for (d in donors) {
  cells_d <- colnames(seurat_obj)[seurat_obj$donor == d]
  if (length(cells_d) == 0) next
  
  sub_counts <- raw_counts[, cells_d, drop = FALSE]
  summed_counts <- rowSums(sub_counts)
  pb_counts_list[[d]] <- summed_counts
  
  grp <- unique(seurat_obj$group[seurat_obj$donor == d])[1]
  col_meta_list[[d]] <- data.frame(donor = d, group = grp, row.names = d)
}

pb_matrix <- do.call(cbind, pb_counts_list)
col_data  <- do.call(rbind, col_meta_list)
col_data$group <- factor(col_data$group, levels = c("Control", "SCID"))

keep_genes <- rowSums(pb_matrix >= 5) >= 2
pb_matrix_filt <- pb_matrix[keep_genes, ]

dds <- DESeqDataSetFromMatrix(countData = round(pb_matrix_filt), colData = col_data, design = ~ group)
dds <- DESeq(dds)
res <- results(dds, contrast = c("group", "SCID", "Control"))

res_dt <- as.data.table(as.data.frame(res), keep.rownames = "gene")
setorder(res_dt, pvalue)
fwrite(res_dt, file.path(de_dir, "pseudobulk_DESeq2_results.csv"))

target_genes <- c("BACH2", "SPINK2", "PAX5", "CD79A", "CD79B", "DNTT", "ELANE", "MPO", "RAG1", "RAG2")
target_res   <- res_dt[gene %in% target_genes]
fwrite(target_res, file.path(tab_dir, "pseudobulk_target_genes_summary.csv"))

message("[SUCCESS] Pseudobulk DESeq2 analysis completed successfully.")
