# 🔬 Deciphering Human B-Lymphopoiesis Arrest and HSPC Expansion in SCID: An Integrative Single-Cell & Spatial Transcriptomic Atlas

<p align="center">
  <a href="https://opensource.org/licenses/MIT"><img src="https://img.shields.io/badge/License-MIT-yellow.svg" alt="License: MIT"></a>
  <a href="https://doi.org/10.5281/zenodo.XXXXXXX"><img src="[suspicious link removed]" alt="DOI"></a>
  <a href="https://www.r-project.org/"><img src="[suspicious link removed]" alt="R Version"></a>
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

This repository houses the end-to-end computational pipeline, analytical scripts, and spatial transcriptomic models for our investigation into **Severe Combined Immunodeficiency (SCID)**.

By integrating **single-cell RNA sequencing (scRNA-seq)** and **10x Genomics Visium Spatial Transcriptomics (ST)**, this study delivers a high-resolution cellular and spatial atlas of human bone marrow hematopoiesis, uncovering early lineage differentiation blockades, stem cell niche expansion dynamics, and intercellular signaling network collapse.

<p align="center">
  <img src="docs/graphical_abstract_scid_progenitor_arrest_v2.png" alt="SCID Integrative Single-Cell & Spatial Transcriptomic Atlas Graphical Abstract" width="90%">
</p>

---

## 🔑 Key Biological Discoveries

* **Profound B-Lymphoid Arrest:** Arrest at the early B-cell progenitor stage accompanied by intrinsic silencing of master transcription factors (*BACH2*, *PAX5*, *CD79A*), resulting in a severe depletion of B-lineage cells (**from 43.2% down to 1.4%**, a $-41.8\%$ drop).
* **Stem/Progenitor Expansion:** A dramatic **$+45.9\%$ expansion of HSPC-like populations** (from $8.3\%$ to $54.2\%$) driven by a **3.4-fold surge in *SPINK2*** expression ($FDR = 7.5 \times 10^{-315}$; pseudobulk $P = 0.004$).
* **Myeloid Lineage Shift:** Concurrent shift toward neutrophil progenitors expanding from $5.1\%$ to $22.8\%$ ($+17.7\%$).
* **Niche Communication Collapse:** A **6.4-fold collapse in microenvironmental signaling strength** (CellChat interaction strength dropping from $5.808$ to $0.935$), characterized by the loss of stromal **MIF–[CD74+CD44]** and **CD99** signaling axes.
* **Spatial Autocorrelation:** Significant spatial transcriptomic clustering of human progenitor niches confirmed via **Moran's I** index (*RAG1*: $I = 0.72$; *DNTT*: $I = 0.60$).

---

## 🧬 Public Datasets & Accessions

All primary datasets analyzed in this project are retrieved from public open-access repositories:

| Dataset / Resource | Source Repository | Accession / Identifier | Description & Cohort Size |
| :--- | :--- | :--- | :--- |
| **scRNA-seq** | NCBI GEO | **[GSE214693](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214693)** | Human Control ($N=2$) vs. SCID ($N=2$) Hematopoietic Progenitors |
| **Spatial Transcriptomics** | NCBI GEO | **[GSE207206](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207206)** | 10x Genomics Visium Spatial Niche Mapping |
| **Tissue Specificity** | GTEx Portal | **[GTEx v8](https://gtexportal.org/)** | Cross-tissue lineage validation across $N=2,679$ samples ($ROC-AUC > 0.96$) |
| **Pan-Cancer Stratification** | TCGA Portal | **[TCGA-BRCA](https://portal.gdc.cancer.gov/)** | Survival stratification analysis ($n=1,080$; $HR = 1.64, P = 0.039$) |
| **Protein Validation** | Human Protein Atlas | **[HPA v25](https://www.proteinatlas.org/)** | Immunohistochemistry (IHC) validation of lineage marker proteins |

---

## 📂 Repository Pipeline Architecture

The computational workflow is structured sequentially into 11 standalone R scripts:

```bash
SCID-SingleCell-Visium-Atlas/
├── scripts/
│   ├── 00_environment_setup_and_dependencies.R       # Installs CRAN/Bioconductor/CellChat packages
│   ├── 01_geo_data_download_and_ingestion.R          # Automated GEO dataset downloader (GSE214693 & GSE207206)
│   ├── 02_scrnaseq_qc_and_filtering.R                # Single-cell QC & percent.mt (< 15%) filtering
│   ├── 03_normalization_hvg_and_pca.R                # LogNormalization, 2,000 VST HVGs & PCA scaling
│   ├── 04_harmony_batch_integration_and_clustering.R  # Harmony donor integration & Louvain clustering
│   ├── 05_tsne_umap_and_lineage_annotation.R         # t-SNE/UMAP dimensionality reduction & cell typing
│   ├── 06_cell_lineage_composition_and_donor_delta.R # Lineage proportions & donor-level shift matrices
│   ├── 07_single_cell_wilcoxon_differential_expression.R # Single-cell DEG testing across 8 lineages
│   ├── 08_pseudobulk_deseq2_aggregation_and_testing.R # DESeq2 pseudobulk aggregation (N=4 donor control)
│   ├── 09_cellchat_intercellular_signaling_analysis.R # CellChat v2 network collapse & sensitivity subsampling
│   └── 10_spatial_visium_morans_i_autocorrelation.R    # SpatialDWLS deconvolution & Moran's I analysis
├── docs/
│   └── graphical_abstract_scid_progenitor_arrest_v2.png
├── LICENSE
└── README.md
⚡ Quick Start & Execution1. RequirementsR Environment: Version >= 4.3.0Operating System: Cross-platform (Windows, macOS, Linux)2. Execution ProtocolClone the repository and run the pipeline scripts sequentially from R or RStudio:# Set working directory to repository root
options(scid.base_dir = getwd())

# Step 0: Install all required CRAN & Bioconductor packages
source("scripts/00_environment_setup_and_dependencies.R")

# Step 1: Programmatically download GEO datasets
source("scripts/01_geo_data_download_and_ingestion.R")

# Run steps 02 through 10 sequentially
🛠️ Software Dependencies & Package StackBadgePackage / ToolVersionAnalytical Application🧪R Environment>= 4.3.0Statistical Analysis & Pipeline Execution Engine🧬Seuratv5.0Quality Control, LogNormalization, HVGs & Dimensionality Reduction🔄Harmonyv1.2Multi-Donor Batch Effect Correction & Integration📊DESeq2v1.42Pseudobulk Donor-Level Differential Expression ($N=4$)💬CellChatv2.1Intercellular Ligand-Receptor Communication Networks📍SpatialDWLSVisiumSpatial Transcriptomics Cell-Type Niche Deconvolution🎨ComplexHeatmapv2.18High-Resolution Expression Heatmap Rendering⚡data.tablev1.14High-Performance Matrix & Metadata Processing📦tidyversev2.0Data Wrangling, Tidy Operations & Visualizations📥GEOqueryv2.70Automated Programmatic Ingestion of NCBI GEO Datasets📊 Methodological Rigor HighlightsHarmony Donor Batch Integration: Corrected batch variance across individual donors ($C1, C2, P1, P2$) on top 20 PCs while preserving lineage identities.Pseudobulk Modeling (DESeq2): Aggregated counts at the donor level to strictly rule out single-cell pseudoreplication bias ($N=4$).CellChat Sensitivity Analysis: Evaluated communication networks under $n=500$ equal cell subsampling across 50 iterations to rule out composition frequency artifacts.Spatial Autocorrelation: Quantified spatial transcriptomic clustering using Moran's I index (RAG1: $I = 0.72$; DNTT: $I = 0.60$).📜 CitationIf you use this codebase, R pipelines, or findings in your research, please cite our study and the Zenodo archive:@article{Heidarzadeh2026SCID,
  title={Deciphering Human B-Lymphopoiesis Arrest and HSPC Expansion in SCID: An Integrative Single-Cell \& Spatial Transcriptomic Atlas},
  author={Heidarzadeh-Pilehrood, Roozbeh et al.},
  journal={Medical Sciences},
  year={2026},
  note={Under Review}
}
📬 License & ContactLead Author / Maintainer: Roozbeh Heidarzadeh-PilehroodLicense: Distributed under the MIT License.
