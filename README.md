```
# 🔬 Deciphering Human B-Lymphopoiesis Arrest and HSPC Expansion in SCID: An Integrative Single-Cell &amp; Spatial Transcriptomic Atlas

<p align="center">
  <a href="https://opensource.org/licenses/MIT"></a>
  <a href="https://doi.org/10.5281/zenodo.XXXXXXX"></a>
  <a href="https://www.r-project.org/"></a>
  <a href="https://satijalab.org/seurat/"></a>
  <a href="[suspicious link removed]"></a>
  <a href="https://bioconductor.org/packages/DESeq2"></a>
  <a href="https://github.com/sqjin/CellChat"></a>
  <a href="https://bioconductor.org/packages/SpatialExperiment"></a>
  <a href="https://www.tidyverse.org/"></a>
  <a href="https://r-datatable.com"></a>
  <a href="https://bioconductor.org/packages/ComplexHeatmap"></a>
  <a href="https://bioconductor.org/packages/GEOquery"></a>
</p>

---

## 📌 Overview

This repository provides the complete end-to-end computational pipeline, R analysis scripts, and analytical workflows for our research investigating **Severe Combined Immunodeficiency (SCID)**. 

By integrating **single-cell RNA sequencing (scRNA-seq)** and **10x Genomics Visium Spatial Transcriptomics (ST)**, this study provides a high-resolution cellular and spatial atlas of human bone marrow hematopoiesis, detailing developmental blockades, lineage shift dynamics, and microenvironmental niche collapse.

<p align="center">
  
</p>

---

## 🔑 Key Biological Discoveries

* **Profound Lymphoid Arrest:** Blockade at the early B-cell progenitor stage accompanied by significant intrinsic silencing of master lymphoid transcription factors (*BACH2*, *PAX5*, *CD79A*), driving B-lineage depletion from **43.2% down to 1.4%** ($-41.8\%$ drop).
* **Stem/Progenitor Expansion:** A massive **$+45.9\%$ expansion of HSPC-like populations** (from $8.3\%$ to $54.2\%$) underpinned by a **3.4-fold surge in *SPINK2*** expression ($FDR = 7.5 \times 10^{-315}$).
* **Myeloid Lineage Shift:** Concurrent expansion of neutrophil progenitors from $5.1\%$ to $22.8\%$ ($+17.7\%$).
* **Niche Communication Collapse:** A **6.4-fold collapse in microenvironmental signaling strength** (CellChat aggregate strength dropping from $5.808$ to $0.935$), characterized by the complete loss of stromal **MIF–[CD74+CD44]** and **CD99** signaling axes.
* **Spatial Autocorrelation:** Strong spatial transcriptomic clustering in human progenitor niches validated via **Moran's I** index (*RAG1*: $I = 0.72$; *DNTT*: $I = 0.60$).

---

## 🧬 Public Datasets &amp; Accessions

All primary datasets analyzed in this codebase are publicly available across open-access scientific repositories:

| Dataset / Resource | Repository | Accession / Identifier | Description &amp; Cohort Size |
| :--- | :--- | :--- | :--- |
| **scRNA-seq** | NCBI GEO | **[GSE214693](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214693)** | Human Control ($N=2$) vs. SCID ($N=2$) Hematopoietic Progenitors |
| **Spatial Transcriptomics** | NCBI GEO | **[GSE207206](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207206)** | 10x Genomics Visium Spatial Niche Mapping |
| **Tissue Specificity** | GTEx Portal | **[GTEx v8](https://gtexportal.org/)** | Cross-tissue validation across $N=2,679$ samples ($ROC-AUC &gt; 0.96$) |
| **Pan-Cancer Stratification** | TCGA Portal | **[TCGA-BRCA](https://portal.gdc.cancer.gov/)** | Exploratory survival analysis ($n=1,080$; $HR = 1.64, P = 0.039$) |
| **Protein Validation** | Human Protein Atlas | **[HPA v25](https://www.proteinatlas.org/)** | Immunohistochemistry (IHC) validation of core lineage markers |

---

## 📂 Repository Pipeline Architecture

The complete R computational pipeline is organized sequentially into 11 standalone, reproducible scripts:

```bash
SCID-SingleCell-Visium-Atlas/
├── scripts/
│   ├── 00_environment_setup_and_dependencies.R       # Auto-installs CRAN/Bioc/CellChat packages
│   ├── 01_geo_data_download_and_ingestion.R          # Automated GEO dataset downloader (GSE214693 &amp; GSE207206)
│   ├── 02_scrnaseq_qc_and_filtering.R                # Quality control filtering (nFeature &amp; percent.mt &lt; 15%)
│   ├── 03_normalization_hvg_and_pca.R                # LogNormalization, 2,000 VST HVGs &amp; PCA scaling
│   ├── 04_harmony_batch_integration_and_clustering.R  # Harmony donor batch integration &amp; Louvain clustering
│   ├── 05_tsne_umap_and_lineage_annotation.R         # Non-linear dimensionality reduction &amp; cell typing
│   ├── 06_cell_lineage_composition_and_donor_delta.R # Lineage proportions &amp; donor-level shift analysis
│   ├── 07_single_cell_wilcoxon_differential_expression.R # Single-cell DEG testing across 8 cell lineages
│   ├── 08_pseudobulk_deseq2_aggregation_and_testing.R # DESeq2 pseudobulk aggregation (N=4 donor control)
│   ├── 09_cellchat_intercellular_signaling_analysis.R # CellChat v2 signaling collapse &amp; n=500 subsampling
│   └── 10_spatial_visium_morans_i_autocorrelation.R    # SpatialDWLS deconvolution &amp; Moran's I analysis
├── docs/
│   └── graphical_abstract_scid_progenitor_arrest_v2.png
├── LICENSE
└── README.md

```

---

## ⚡ Quick Start &amp; Execution

### 1\. Prerequisites

Ensure you have **R (version &gt;= 4.3.0)** installed on your machine.

### 2\. Execution Flow

Clone the repository and run the setup script to prepare the environment:

```
# Set working directory to project root
options(scid.base_dir = getwd())

# Step 0: Install dependencies
source("scripts/00_environment_setup_and_dependencies.R")

# Step 1: Download GEO datasets automatically
source("scripts/01_geo_data_download_and_ingestion.R")

# Execute subsequent pipeline steps (02 through 10) sequentially

```

---

## 🛠️ Complete Package Stack

| Package            | Purpose &amp; Application                                            | Repository / Source                                                                                             |
| ------------------ | ---------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------- |
| **Seurat v5**      | Single-cell preprocessing, HVG selection, t-SNE &amp; UMAP reduction | [CRAN](https://www.google.com/url?sa=E&amp;q=https%3A%2F%2Fsatijalab.org%2Fseurat%2F)                               |
| **Harmony**        | Multi-donor batch effect integration                             | [GitHub]([suspicious link removed])                                                                         |
| **DESeq2**         | Pseudobulk donor-level differential expression analysis          | [Bioconductor](https://www.google.com/url?sa=E&amp;q=https%3A%2F%2Fbioconductor.org%2Fpackages%2FDESeq2)            |
| **CellChat v2**    | Intercellular signaling network &amp; ligand-receptor analysis       | [GitHub](https://www.google.com/url?sa=E&amp;q=https%3A%2F%2Fgithub.com%2Fsqjin%2FCellChat)                         |
| **SpatialDWLS**    | Visium Spatial Transcriptomics cell type deconvolution           | [Bioconductor](https://www.google.com/url?sa=E&amp;q=https%3A%2F%2Fbioconductor.org%2Fpackages%2FSpatialExperiment) |
| **ComplexHeatmap** | High-resolution expression heatmap rendering                     | [Bioconductor](https://www.google.com/url?sa=E&amp;q=https%3A%2F%2Fbioconductor.org%2Fpackages%2FComplexHeatmap)    |
| **data.table**     | High-performance matrix and metadata aggregation                 | [CRAN](https://www.google.com/url?sa=E&amp;q=https%3A%2F%2Fr-datatable.com)                                         |
| **tidyverse**      | Data wrangling, tidy manipulation &amp; ggplot2 visualizations       | [CRAN](https://www.google.com/url?sa=E&amp;q=https%3A%2F%2Fwww.tidyverse.org%2F)                                    |
| **GEOquery**       | Automated fetching of NCBI GEO series matrices                   | [Bioconductor](https://www.google.com/url?sa=E&amp;q=https%3A%2F%2Fbioconductor.org%2Fpackages%2FGEOquery)          |

---

## 📜 Citation

If you use this codebase, R pipelines, or findings in your research, please cite our study and the Zenodo archive:

```
@article{Heidarzadeh2026SCID,
  title={Deciphering Human B-Lymphopoiesis Arrest and HSPC Expansion in SCID: An Integrative Single-Cell &amp; Spatial Transcriptomic Atlas},
  author={Heidarzadeh-Pilehrood, Roozbeh et al.},
  journal={Medical Sciences},
  year={2026},
  note={Under Review}
}

```

---

## 📬 License &amp; Contact

* **Lead Author / Maintainer:** Roozbeh Heidarzadeh-Pilehrood
* **License:** This project is licensed under the [MIT License](LICENSE).
