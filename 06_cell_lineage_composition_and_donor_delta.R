#!/usr/bin/env Rscript
# ==============================================================================
# Script: 06_cell_lineage_composition_and_donor_delta.R
# Project: SCID Multi-Omic Single-Cell and Spatial Atlas
# Description: Donor-level cell composition fractions and lineage deltas.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

base_dir <- getOption("scid.base_dir", default = file.path("D:", "Projects", "Ongoing projects", "SCID", "SCRIPT", "script-SCID"))
pp_dir   <- file.path(base_dir, "05_preprocessing", "GSE214693")
tab_dir  <- file.path(base_dir, "15_tables")

dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] Computing donor cell lineage proportions and composition deltas...")

rds_path <- file.path(pp_dir, "GSE214693_seurat_annotated.rds")
if (!file.exists(rds_path)) {
  stop("[ERROR] Annotated Seurat object not found: ", rds_path)
}

seurat_obj <- readRDS(rds_path)
meta <- as.data.table(seurat_obj[[]], keep.rownames = "cell")

# Calculate lineage counts per donor
counts_dt <- meta[, .N, by = .(donor, group, celltype)]
counts_dt[, donor_total := sum(N), by = donor]
counts_dt[, fraction := N / donor_total]

frac_wide <- dcast(counts_dt, celltype ~ donor, value.var = "fraction", fill = 0)
fwrite(frac_wide, file.path(tab_dir, "donor_lineage_fractions_GSE214693.csv"))

# Calculate Condition Group Means & Deltas
grp_means <- counts_dt[, .(mean_frac = mean(fraction)), by = .(celltype, group)]
grp_wide  <- dcast(grp_means, celltype ~ group, value.var = "mean_frac", fill = 0)
grp_wide[, delta_SCID_minus_Control := SCID - Control]

fwrite(grp_wide, file.path(tab_dir, "composition_delta_GSE214693.csv"))
message("[SUCCESS] Donor cell lineage fractions and composition deltas exported successfully.")
