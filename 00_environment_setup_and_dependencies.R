#!/usr/bin/env Rscript
# ==============================================================================
# Script: 00_environment_setup_and_dependencies.R
# Project: SCID Multi-Omic Single-Cell and Spatial Atlas
# Description: Automated dependency installer and environment initialization.
# ==============================================================================

message("[INFO] Starting environment setup and dependency verification...")

# 1. CRAN PACKAGES
cran_pkgs <- c("tidyverse", "data.table", "Seurat", "Harmony", "ggplot2", "patchwork", "pheatmap", "RColorBrewer", "dplyr")
new_cran <- cran_pkgs[!(cran_pkgs %in% installed.packages()[, "Package"])]
if (length(new_cran) > 0) {
  message("[INFO] Installing CRAN packages: ", paste(new_cran, collapse = ", "))
  install.packages(new_cran, repos = "https://cloud.r-project.org")
}

# 2. BIOCONDUCTOR PACKAGES
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

bioc_pkgs <- c("DESeq2", "ComplexHeatmap", "SingleCellExperiment", "SpatialExperiment", "GEOquery")
new_bioc <- bioc_pkgs[!(bioc_pkgs %in% installed.packages()[, "Package"])]
if (length(new_bioc) > 0) {
  message("[INFO] Installing Bioconductor packages: ", paste(new_bioc, collapse = ", "))
  BiocManager::install(new_bioc, update = FALSE)
}

# 3. CELLCHAT INSTALLATION
if (!requireNamespace("CellChat", quietly = TRUE)) {
  message("[INFO] Installing CellChat from GitHub...")
  if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
  devtools::install_github("sqjin/CellChat")
}

# 4. PATH CONFIGURATION OPTION
options(scid.base_dir = file.path("D:", "Projects", "Ongoing projects", "SCID", "SCRIPT", "script-SCID"))
message("[SUCCESS] All environment dependencies verified successfully.")
