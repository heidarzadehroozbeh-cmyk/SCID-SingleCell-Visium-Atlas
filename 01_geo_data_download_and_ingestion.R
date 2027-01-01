#!/usr/bin/env Rscript
# ==============================================================================
# Script: 01_geo_data_download_and_ingestion.R
# Project: SCID Multi-Omic Single-Cell and Spatial Atlas
# Description: Downloads raw scRNA-seq (GSE214693) and Visium ST (GSE207206) GEO data.
# ==============================================================================

suppressPackageStartupMessages({
  library(GEOquery)
  library(data.table)
})

base_dir <- getOption("scid.base_dir", default = file.path("D:", "Projects", "Ongoing projects", "SCID", "SCRIPT", "script-SCID"))
raw_dir  <- file.path(base_dir, "02_raw_data")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] Downloading GSE214693 scRNA-seq raw data from NCBI GEO...")
geo_scrna <- file.path(raw_dir, "GSE214693")
dir.create(geo_scrna, showWarnings = FALSE)

tryCatch({
  getGEOSuppFiles("GSE214693", baseDir = geo_scrna)
  message("[SUCCESS] GSE214693 scRNA-seq supplementary files retrieved.")
}, error = function(e) {
  message("[WARN] GEO download skipped or requires offline matrix ingestion: ", e$message)
})

message("[INFO] Downloading GSE207206 Visium Spatial Transcriptomics data from NCBI GEO...")
geo_visium <- file.path(raw_dir, "GSE207206")
dir.create(geo_visium, showWarnings = FALSE)

tryCatch({
  getGEOSuppFiles("GSE207206", baseDir = geo_visium)
  message("[SUCCESS] GSE207206 Spatial Transcriptomics supplementary files retrieved.")
}, error = function(e) {
  message("[WARN] GEO download skipped or requires offline matrix ingestion: ", e$message)
})
