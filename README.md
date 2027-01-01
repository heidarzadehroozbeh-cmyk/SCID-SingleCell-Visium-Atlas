# 🔬 Deciphering Human B-Lymphopoiesis Arrest and HSPC Expansion in SCID

### 🧬 An Integrative Single-Cell and Spatial Transcriptomic Atlas

<p align="center">
  <img src="docs/graphical_abstract_scid_progenitor_arrest_v2.png" alt="SCID Single-Cell and Spatial Transcriptomic Atlas" width="900"/>
</p>

<p align="center">
  <a href="https://github.com/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas/stargazers"><img src="https://img.shields.io/github/stars/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas?style=flat-square&color=E3B341" alt="GitHub Stars"></a>
  <a href="https://github.com/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas/network/members"><img src="https://img.shields.io/github/forks/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas?style=flat-square&color=blue" alt="GitHub Forks"></a>
  <a href="https://github.com/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas/issues"><img src="https://img.shields.io/github/issues/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas?style=flat-square&color=orange" alt="GitHub Issues"></a>
  <a href="https://opensource.org/licenses/MIT"><img src="https://img.shields.io/badge/License-MIT-green.svg?style=flat-square" alt="MIT License"></a>
  <img src="[suspicious link removed]" alt="DOI">
  <img src="https://img.shields.io/badge/R-%3E%3D4.3.0-276DC3?style=flat-square" alt="R Version">
  <img src="https://img.shields.io/badge/Seurat-v5-4B8BBE?style=flat-square" alt="Seurat v5">
  <img src="[suspicious link removed]" alt="Harmony">
  <img src="[suspicious link removed]" alt="DESeq2">
  <img src="https://img.shields.io/badge/CellChat-v2-8A2BE2?style=flat-square" alt="CellChat v2">
  <img src="[suspicious link removed]" alt="SpatialDWLS">
  <img src="https://img.shields.io/badge/Analysis-Single--Cell%20%26%20Spatial-008B8B?style=flat-square" alt="Analysis">
  <img src="https://img.shields.io/badge/Manuscript-Under%20Review-orange?style=flat-square" alt="Manuscript Status">
</p>

# 🔬 Deciphering Human B-Lymphopoiesis Arrest and HSPC Expansion in SCID

### 🧬 An Integrative Single-Cell and Spatial Transcriptomic Atlas

<p align="center">
  <img src="docs/graphical_abstract_scid_progenitor_arrest_v2.png" alt="SCID Single-Cell and Spatial Transcriptomic Atlas" width="900"/>
</p>

<p align="center">
  <a href="https://github.com/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas/stargazers"><img src="https://img.shields.io/github/stars/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas?style=flat-square&color=E3B341" alt="GitHub Stars"></a>
  <a href="https://github.com/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas/network/members"><img src="https://img.shields.io/github/forks/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas?style=flat-square&color=blue" alt="GitHub Forks"></a>
  <a href="https://github.com/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas/issues"><img src="https://img.shields.io/github/issues/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas?style=flat-square&color=orange" alt="GitHub Issues"></a>
  <a href="https://opensource.org/licenses/MIT"><img src="https://img.shields.io/badge/License-MIT-green.svg?style=flat-square" alt="MIT License"></a>
  <a href="https://doi.org/10.5281/zenodo.10000000"><img src="[suspicious link removed]" alt="DOI"></a>
  <img src="https://img.shields.io/badge/R-%3E%3D4.3.0-276DC3?style=flat-square" alt="R Version">
  <img src="https://img.shields.io/badge/Seurat-v5-4B8BBE?style=flat-square" alt="Seurat v5">
  <img src="[suspicious link removed]" alt="Harmony">
  <img src="[suspicious link removed]" alt="DESeq2">
  <img src="https://img.shields.io/badge/CellChat-v2-8A2BE2?style=flat-square" alt="CellChat v2">
  <img src="[suspicious link removed]" alt="SpatialDWLS">
  <img src="https://img.shields.io/badge/Analysis-Single--Cell%20%26%20Spatial-008B8B?style=flat-square" alt="Analysis">
  <img src="https://img.shields.io/badge/Manuscript-Under%20Review-orange?style=flat-square" alt="Manuscript Status">
</p>

---

---

## 1. Project Overview

This repository provides a reproducible computational framework for investigating hematopoietic lineage abnormalities in **Severe Combined Immunodeficiency (SCID)** through the integration of single-cell RNA sequencing (scRNA-seq) and 10x Genomics Visium spatial transcriptomics.

The project combines publicly available transcriptomic datasets with computational approaches to characterize early B-lymphoid differentiation defects, hematopoietic stem and progenitor cell (HSPC) expansion, lineage redistribution, and alterations in the bone marrow cellular microenvironment.

The analytical framework integrates:

- Single-cell transcriptomic profiling and quality control.
- Multi-donor integration and batch correction.
- Hematopoietic lineage identification and annotation.
- Differential gene expression and pseudobulk modeling.
- Cell-cell communication network analysis.
- Spatial transcriptomic deconvolution.
- Spatial autocorrelation and progenitor niche characterization.
- External tissue-specificity and protein-level validation.

The overarching objective is to establish an integrated molecular framework for understanding how impaired lymphoid differentiation and altered progenitor-cell states are reflected across cellular and spatial transcriptomic compartments.

## 2. Key Biological Findings

The integrated analysis identifies several prominent molecular and cellular alterations associated with the SCID cohort.

### 2.1. Profound B-Lymphoid Differentiation Arrest

The analysis identifies a substantial depletion of B-lineage populations, accompanied by reduced expression of key B-cell developmental regulators and lineage-associated markers, including:

- *BACH2*
- *PAX5*
- *CD79A*

The observed B-lineage proportion decreases from 43.2% in controls to 1.4% in SCID, representing a 41.8-percentage-point reduction.

### 2.2. Expansion of Hematopoietic Stem and Progenitor Populations

HSPC-like populations exhibit a marked increase in relative abundance:

- Control: 8.3%
- SCID: 54.2%
- Absolute difference: +45.9 percentage points.

This expansion is accompanied by increased *SPINK2* expression, with a reported 3.4-fold change (FDR = 7.5 × 10⁻³¹⁵; pseudobulk P = 0.004).

### 2.3. Myeloid Lineage Redistribution

The analysis identifies an increased representation of neutrophil progenitor populations:

- Control: 5.1%
- SCID: 22.8%
- Absolute difference: +17.7 percentage points.

### 2.4. Altered Intercellular Communication

CellChat analysis identifies a substantial reduction in inferred intercellular communication strength:

| Metric               | Control |  SCID |
| -------------------- | ------: | ----: |
| Interaction strength |   5.808 | 0.935 |

This corresponds to an approximately 6.4-fold reduction in the measured interaction strength.

Notable alterations include reduced representation of stromal-associated MIF–CD74/CD44 and CD99 signaling axes.

### 2.5. Spatial Organization of Progenitor-Associated Niches

Spatial transcriptomic analysis identifies non-random spatial expression patterns for selected hematopoietic progenitor and lymphoid differentiation markers.

| Gene   | Moran's I |
| ------ | --------: |
| *RAG1* |      0.72 |
| *DNTT* |      0.60 |

These findings provide a spatial perspective on the distribution of progenitor-associated transcriptional programs within the analyzed tissue sections.

---

## 3. Study Design and Public Datasets

The computational framework incorporates publicly available transcriptomic and molecular resources.

| Dataset                 | Repository          | Accession                                                                 | Application                                           |
| ----------------------- | ------------------- | ------------------------------------------------------------------------- | ----------------------------------------------------- |
| Single-cell RNA-seq     | NCBI GEO            | [GSE214693](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214693) | Control vs. SCID hematopoietic progenitor profiling   |
| Spatial Transcriptomics | NCBI GEO            | [GSE207206](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207206) | Visium spatial niche characterization                 |
| Tissue Expression       | GTEx                | [GTEx v8](https://gtexportal.org/)                                        | Tissue-specificity assessment                         |
| Cancer Expression       | TCGA/GDC            | [TCGA-BRCA](https://portal.gdc.cancer.gov/)                               | Exploratory external expression and survival analyses |
| Protein Expression      | Human Protein Atlas | [HPA](https://www.proteinatlas.org/)                                      | Protein-level expression assessment                   |

**Single-cell cohort:** 4 donors, comprising 2 controls and 2 SCID samples.

**Spatial cohort:** Publicly available Visium datasets.

External validation analyses are treated as complementary analyses rather than independent replication of the primary SCID cohort.

---

## 4. Computational Pipeline Architecture

The repository contains 11 sequential R scripts, organized into modular analytical stages.

```text
SCID-SingleCell-Visium-Atlas/
│
├── README.md
├── LICENSE
│
├── scripts/
│   ├── 00_environment_setup_and_dependencies.R
│   ├── 01_geo_data_download_and_ingestion.R
│   ├── 02_scrnaseq_qc_and_filtering.R
│   ├── 03_normalization_hvg_and_pca.R
│   ├── 04_harmony_batch_integration_and_clustering.R
│   ├── 05_tsne_umap_and_lineage_annotation.R
│   ├── 06_cell_lineage_composition_and_donor_delta.R
│   ├── 07_single_cell_wilcoxon_differential_expression.R
│   ├── 08_pseudobulk_deseq2_aggregation_and_testing.R
│   ├── 09_cellchat_intercellular_signaling_analysis.R
│   └── 10_spatial_visium_morans_i_autocorrelation.R
│
├── data/
│   ├── raw/
│   ├── processed/
│   └── metadata/
│
├── results/
│   ├── quality_control/
│   ├── dimensionality_reduction/
│   ├── differential_expression/
│   ├── cell_composition/
│   ├── cell_communication/
│   └── spatial_transcriptomics/
│
├── figures/
│
└── docs/
    └── graphical_abstract_scid_progenitor_arrest_v2.png
```

### Pipeline Modules

| Script | Analytical module                                       |
| ------ | ------------------------------------------------------- |
| `00`   | Environment initialization and dependency management    |
| `01`   | GEO dataset retrieval and data ingestion                |
| `02`   | Single-cell quality control and filtering               |
| `03`   | Normalization, highly variable genes and PCA            |
| `04`   | Harmony integration and graph-based clustering          |
| `05`   | UMAP/t-SNE visualization and lineage annotation         |
| `06`   | Cell population composition and donor-level comparisons |
| `07`   | Single-cell differential expression                     |
| `08`   | Pseudobulk aggregation and DESeq2 analysis              |
| `09`   | CellChat v2 intercellular communication analysis        |
| `10`   | Visium spatial deconvolution and Moran's I analysis     |

---

## 5. Software Requirements and Dependencies

### Core Environment

\<p>
\<img src="[https://img.shields.io/badge/R-4.3%2B-276DC3?style=flat-square](https://img.shields.io/badge/R-4.3%2B-276DC3?style=flat-square)" alt="R">
\<img src="[https://img.shields.io/badge/RStudio-Compatible-75AADB?style=flat-square](https://img.shields.io/badge/RStudio-Compatible-75AADB?style=flat-square)" alt="RStudio">
\<img src="[https://img.shields.io/badge/OS-Windows%20%7C%20macOS%20%7C%20Linux-555555?style=flat-square](https://img.shields.io/badge/OS-Windows%20%7C%20macOS%20%7C%20Linux-555555?style=flat-square)" alt="Operating Systems">
\</p>

| Package / Framework                                                | Version target | Primary application                 |
| ------------------------------------------------------------------ | -------------- | ----------------------------------- |
| [R](https://www.r-project.org/)                                    | ≥ 4.3.0        | Statistical computing               |
| [Seurat](https://satijalab.org/seurat/)                            | v5             | Single-cell analysis                |
| [Harmony](https://github.com/immunogenomics/harmony)               | v1.2           | Batch integration                   |
| [DESeq2](https://bioconductor.org/packages/DESeq2)                 | Bioconductor   | Pseudobulk differential expression  |
| [CellChat](https://github.com/jinworks/CellChat)                   | v2             | Cell-cell communication             |
| [spatialDWLS](https://github.com/drieslab/spatialDWLS)             | GitHub         | Spatial cell-type deconvolution     |
| [ComplexHeatmap](https://bioconductor.org/packages/ComplexHeatmap) | Bioconductor   | Heatmap visualization               |
| [data.table](https://r-datatable.com/)                             | CRAN           | High-performance data processing    |
| [tidyverse](https://www.tidyverse.org/)                            | CRAN           | Data manipulation and visualization |
| [GEOquery](https://bioconductor.org/packages/GEOquery)             | Bioconductor   | GEO data retrieval                  |
| [ggplot2](https://ggplot2.tidyverse.org/)                          | CRAN           | Statistical visualization           |

Additional dependencies are installed and managed through the environment setup script.

### Installation

Clone the repository:

```bash
git clone https://github.com/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas.git

cd SCID-SingleCell-Visium-Atlas
```

Open R or RStudio and initialize the project:

```r
options(
  scid.base_dir = getwd()
)

source(
  "scripts/00_environment_setup_and_dependencies.R"
)
```

The setup script is responsible for checking and installing the required CRAN and Bioconductor dependencies.

**Note:** CellChat v2 and spatialDWLS may require installation from their respective GitHub repositories. Their installation procedures should be handled separately where necessary.

---

## 6. Running the Analysis

Execute the pipeline sequentially to preserve data dependencies between analytical stages.

```r
# Initialize project environment
options(scid.base_dir = getwd())

# Step 00: Dependencies
source("scripts/00_environment_setup_and_dependencies.R")

# Step 01: GEO data acquisition
source("scripts/01_geo_data_download_and_ingestion.R")

# Step 02: Quality control
source("scripts/02_scrnaseq_qc_and_filtering.R")

# Step 03: Normalization and PCA
source("scripts/03_normalization_hvg_and_pca.R")

# Step 04: Harmony integration
source("scripts/04_harmony_batch_integration_and_clustering.R")

# Step 05: Cell annotation
source("scripts/05_tsne_umap_and_lineage_annotation.R")

# Step 06: Cell composition
source("scripts/06_cell_lineage_composition_and_donor_delta.R")

# Step 07: Differential expression
source("scripts/07_single_cell_wilcoxon_differential_expression.R")

# Step 08: Pseudobulk DESeq2
source("scripts/08_pseudobulk_deseq2_aggregation_and_testing.R")

# Step 09: CellChat analysis
source("scripts/09_cellchat_intercellular_signaling_analysis.R")

# Step 10: Spatial transcriptomics
source("scripts/10_spatial_visium_morans_i_autocorrelation.R")
```

**Execution recommendation:** Run each module independently and inspect its output before proceeding to the next stage. This facilitates error tracing, reproducibility and intermediate-result validation.

---

## 7. Methodological Framework

### 7.1. Single-Cell Quality Control

The single-cell preprocessing workflow includes:

- Quality assessment of individual cells.
- Mitochondrial transcript proportion assessment.
- Filtering based on predefined QC criteria.
- Normalization and identification of highly variable genes.
- Principal component analysis.

A mitochondrial transcript threshold of less than 15% is used as a filtering criterion in the described workflow.

### 7.2. Batch Integration and Clustering

Harmony is applied to address donor-associated technical variation while retaining biologically meaningful cellular heterogeneity.

The integration workflow uses:

- Donor-level batch information.
- The first 20 principal components.
- Graph-based clustering.
- UMAP and t-SNE visualization.

### 7.3. Differential Gene Expression

Differential expression is evaluated using complementary analytical approaches:

1. Cell-level Wilcoxon testing for exploratory lineage-associated expression patterns.
2. Donor-level pseudobulk aggregation using raw count matrices.
3. DESeq2-based statistical modeling.

The pseudobulk framework is particularly important for avoiding the assumption that individual cells represent independent biological replicates.

**Statistical consideration:** The primary SCID dataset contains only four donors. Consequently, donor-level estimates, statistical power and generalizability must be interpreted in the context of this limited biological sample size.

### 7.4. Cell-Cell Communication

CellChat v2 is used to characterize inferred ligand-receptor communication networks.

The analytical framework includes:

- Ligand-receptor interaction inference.
- Network-level communication strength estimation.
- Comparison of selected signaling pathways.
- Equal-cell subsampling sensitivity analysis.
- Evaluation of potential composition-related effects.

The reported sensitivity analysis uses 500 cells per group across 50 iterations.

### 7.5. Spatial Transcriptomic Analysis

Visium spatial transcriptomic data are analyzed to characterize tissue-associated expression patterns and progenitor-cell niches.

The workflow incorporates:

- Spatial expression visualization.
- Cell-type deconvolution using spatialDWLS.
- Progenitor-associated marker assessment.
- Moran's I spatial autocorrelation.
- Spatial interpretation of selected lineage markers.

---

## 8. Reproducibility and Data Availability

This repository is designed to support transparent and reproducible computational analysis.

The project uses publicly accessible datasets from NCBI GEO and complementary external molecular resources.

For reproducibility, users should retain:

- Original GEO accession identifiers.
- Donor and sample metadata.
- Package versions and R session information.
- Intermediate processed objects.
- Analysis parameters and filtering thresholds.
- Statistical outputs and visualization settings.

Recommended environment documentation:

```r
# Record R and package versions
sessionInfo()

# Export session information
writeLines(
  capture.output(sessionInfo()),
  "results/sessionInfo.txt"
)
```

The complete analytical workflow is intended to be executed in the documented script order.

---

## 9. Citation

If you use this repository, computational workflows or analytical results in your research, please cite the associated manuscript and repository.

### Manuscript

```bibtex
@article{Heidarzadeh2026SCID,
  title = {
    Deciphering Human B-Lymphopoiesis Arrest and HSPC
    Expansion in SCID: An Integrative Single-Cell
    and Spatial Transcriptomic Atlas
  },
  author = {
    Heidarzadeh-Pilehrood, Roozbeh et al.
  },
  journal = {Medical Sciences},
  year = {2026},
  note = {Under Review}
}
```

### Repository

A permanent repository citation will be added following Zenodo DOI registration.

**Repository:**
[https://github.com/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas](https://github.com/heidarzadehroozbeh-cmyk/SCID-SingleCell-Visium-Atlas)

---

## 10. License

This project is distributed under the MIT License.

See the [LICENSE](LICENSE) file for details.

---

## 11. Author and Contact

**Lead Author and Repository Maintainer**

**Roozbeh Heidarzadeh-Pilehrood, PhD**

Human Genetics | Single-Cell Genomics | Spatial Transcriptomics | Translational Research

GitHub: [@heidarzadehroozbeh-cmyk](https://github.com/heidarzadehroozbeh-cmyk)

LinkedIn: [Roozbeh Heidarzadeh-Pilehrood](https://www.linkedin.com/in/roozbeh-heidarzadeh/)

---

\<p align="center">   \<b>Integrating cellular resolution with spatial context to understand human hematopoietic dysfunction.\</b> \</p>

\<p align="center">   \<sub>Reproducible computational genomics • Single-cell transcriptomics • Spatial molecular biology\</sub> \</p>
