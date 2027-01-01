# 🔬 Deciphering Human B-Lymphopoiesis Arrest and HSPC Expansion in SCID: An Integrative Single-Cell & Spatial Transcriptomic Atlas

<p align="center">
  <a href="https://opensource.org/licenses/MIT"><img src="https://img.shields.io/badge/License-MIT-yellow.svg" alt="License: MIT"></a>
  <a href="https://doi.org/10.5281/zenodo.XXXXXXX"><img src="[suspicious link removed]" alt="DOI"></a>
  <a href="https://www.r-project.org/"><img src="[suspicious link removed]" alt="R version"></a>
  <a href="https://satijalab.org/seurat/"><img src="[suspicious link removed]" alt="Seurat v5"></a>
  <a href="https://github.com/immunogenomics/harmony"><img src="[suspicious link removed]" alt="Harmony"></a>
  <a href="https://bioconductor.org/packages/DESeq2"><img src="[suspicious link removed]" alt="DESeq2"></a>
  <a href="https://github.com/sqjin/CellChat"><img src="[suspicious link removed]" alt="CellChat v2"></a>
  <a href="https://bioconductor.org/packages/SpatialExperiment"><img src="[suspicious link removed]" alt="SpatialDWLS"></a>
  <a href="https://www.tidyverse.org/"><img src="[suspicious link removed]" alt="tidyverse"></a>
  <a href="https://r-datatable.com"><img src="[suspicious link removed]" alt="data.table"></a>
  <a href="https://bioconductor.org/packages/ComplexHeatmap"><img src="[suspicious link removed]" alt="ComplexHeatmap"></a>
  <a href="https://bioconductor.org/packages/GEOquery"><img src="[suspicious link removed]" alt="GEOquery"></a>
</p>

---

## 📌 Executive Overview

This repository provides the complete, end-to-end computational pipeline and analytical workflows for our research investigating **Severe Combined Immunodeficiency (SCID)**. 

By integrating **single-cell RNA sequencing (scRNA-seq)** and **10x Genomics Visium Spatial Transcriptomics (ST)**, this study delivers a high-resolution cellular and spatial atlas of human bone marrow hematopoiesis, uncovering developmental blockades, lineage shift dynamics, and microenvironmental niche signaling collapse.

<p align="center">
  <img src="docs/graphical_abstract_scid_progenitor_arrest_v2.png" alt="SCID Integrative Single-Cell & Spatial Transcriptomic Graphical Abstract" width="90%">
</p>

---

## 🔑 Key Biological Discoveries

* **Profound Lymphoid Arrest:** Blockade at the early B-cell progenitor stage accompanied by significant intrinsic silencing of master lymphoid transcription factors (*BACH2*, *PAX5*, *CD79A*), driving B-lineage depletion from **43.2% down to 1.4%** ($-41.8\%$ drop).
* **Stem/Progenitor Surge:** A massive **$+45.9\%$ expansion of HSPC-like populations** (from $8.3\%$ to $54.2\%$) underpinned by a **3.4-fold surge in *SPINK2*** expression ($FDR = 7.5 \times 10^{-315}$; pseudobulk $P = 0.004$).
* **Myeloid Lineage Shift:** Concurrent expansion of neutrophil progenitors from $5.1\%$ to $22.8\%$ ($+17.7\%$).
* **Niche Signaling Collapse:** A **6.4-fold collapse in overall microenvironmental signaling strength** (CellChat interaction strength dropping from $5.808$ to $0.935$), characterized by the complete loss of stromal **MIF–[CD74+CD44]** and **CD99** signaling axes.
* **Spatial Autocorrelation:** Strong spatial transcriptomic clustering in human progenitor niches validated via **Moran's I** index (*RAG1*: $I = 0.72$; *DNTT*: $I = 0.60$).

---

## 🧬 Public Datasets & Accessions

All datasets analyzed in this codebase are derived from open-access scientific repositories:

| Resource / Dataset | Source Repository | Accession / Identifier | Description & Cohort Size |
| :--- | :--- | :--- | :--- |
| **scRNA-seq** | NCBI GEO | **[GSE214693](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214693)** | Human Control ($N=2$) vs. SCID ($N=2$) Hematopoietic Progenitors |
| **Spatial Transcriptomics** | NCBI GEO | **[GSE207206](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207206)** | 10x Genomics Visium Spatial Niche Mapping |
| **Tissue Specificity** | GTEx Portal | **[GTEx v8](https://gtexportal.org/)** | Lineage validation across $N=2,679$ samples ($ROC-AUC > 0.96$) |
| **Pan-Cancer Stratification** | TCGA Portal | **[TCGA-BRCA](https://portal.gdc.cancer.gov/)** | Exploratory survival analysis ($n=1,080$; $HR = 1.64, P = 0.039$) |
| **Protein Validation** | Human Protein Atlas | **[HPA v25](https://www.proteinatlas.org/)** | Immunohistochemistry (IHC) validation of core lineage markers |

---

## 📂 Repository Pipeline Architecture

The complete R computational pipeline is organized sequentially into 11 reproducible, modular scripts:

```bash
SCID-SingleCell-Visium-Atlas/
├── scripts/
│   ├── 00_environment_setup_and_dependencies.R       # Auto-installs CRAN/Bioconductor/CellChat packages
│   ├── 01_geo_data_download_and_ingestion.R          # Automated GEO dataset downloader (GSE214693 & GSE207206)
│   ├── 02_scrnaseq_qc_and_filtering.R                # Single-cell QC & percent.mt (< 15%) filtering
│   ├── 03_normalization_hvg_and_pca.R                # LogNormalization, 2,000 VST HVGs & PCA reduction
│   ├── 04_harmony_batch_integration_and_clustering.R  # Harmony donor integration & Louvain clustering
│   ├── 05_tsne_umap_and_lineage_annotation.R         # t-SNE/UMAP dimensionality reduction & cell typing
│   ├── 06_cell_lineage_composition_and_donor_delta.R # Cell lineage fractions & donor-level shift matrices
│   ├── 07_single_cell_wilcoxon_differential_expression.R # Single-cell DEG testing across 8 lineages
│   ├── 08_pseudobulk_deseq2_aggregation_and_testing.R # DESeq2 pseudobulk aggregation (N=4 donor control)
│   ├── 09_cellchat_intercellular_signaling_analysis.R # CellChat v2 network collapse & sensitivity subsampling
│   └── 10_spatial_visium_morans_i_autocorrelation.R    # SpatialDWLS deconvolution & Moran's I autocorrelation
├── docs/
│   └── graphical_abstract_scid_progenitor_arrest_v2.png
├── LICENSE
└── README.md
⚡ Quick Start & Execution1. RequirementsR Environment: Version >= 4.3.0Operating System: Cross-platform (Windows, macOS, Linux)2. Execution ProtocolClone the repository and run the setup workflow to initialize dependencies and data ingestion:# Set base project directory
options(scid.base_dir = getwd())

# Step 0: Install dependencies
source("scripts/00_environment_setup_and_dependencies.R")

# Step 1: Automated GEO data retrieval
source("scripts/01_geo_data_download_and_ingestion.R")

# Execute steps 02 through 10 sequentially
🛠️ Complete Package StackPackageRole in PipelineSource RepositorySeurat v5Single-cell preprocessing, HVG selection, t-SNE & UMAP reductionCRANHarmonyMulti-donor batch effect correctionGitHubDESeq2Pseudobulk donor-level differential expression analysisBioconductorCellChat v2Intercellular signaling network & ligand-receptor modelingGitHubSpatialDWLSVisium Spatial Transcriptomics cell type deconvolutionBioconductorComplexHeatmapHigh-resolution expression heatmap renderingBioconductordata.tableHigh-performance data manipulation & aggregationCRANtidyverseData wrangling, tidy manipulation & ggplot2 graphicsCRANGEOqueryAutomated programmatic fetching of NCBI GEO dataBioconductor📊 Methodological Rigor HighlightsHarmony Donor Batch Integration: Corrected batch variance across individual donors ($C1, C2, P1, P2$) on top 20 PCs while preserving lineage identities.Pseudobulk Modeling (DESeq2): Implemented donor-level count aggregation to strictly prevent single-cell pseudoreplication bias ($N=4$).CellChat Sensitivity Analysis: Evaluated communication networks under $n=500$ equal cell subsampling across 50 iterations to rule out composition frequency artifacts.Spatial Autocorrelation: Quantified spatial transcriptomic clustering using Moran's I index (RAG1: $I = 0.72$; DNTT: $I = 0.60$).📜 CitationIf you use this codebase, R pipelines, or findings in your research, please cite our study and the Zenodo archive:@article{Heidarzadeh2026SCID,
  title={Deciphering Human B-Lymphopoiesis Arrest and HSPC Expansion in SCID: An Integrative Single-Cell \& Spatial Transcriptomic Atlas},
  author={Heidarzadeh-Pilehrood, Roozbeh et al.},
  journal={Medical Sciences},
  year={2026},
  note={Under Review}
}
📬 License & ContactLead Author / Maintainer: Roozbeh Heidarzadeh-PilehroodLicense: Distributed under the MIT License.
