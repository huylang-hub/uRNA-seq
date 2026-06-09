# BALF cfRNA Analysis Pipeline

This repository contains the R analysis pipeline for Bronchoalveolar Lavage Fluid (BALF) cfRNA expression datasets.

## Prerequisites

The pipeline was developed and tested with the following package versions. Pinning to these versions is recommended for reproducibility.

| Package | Version | Source |
|------------------|---------|--------------|
| limma | 3.44.3 | Bioconductor |
| edgeR | 3.30.3 | Bioconductor |
| org.Hs.eg.db | 3.11.4 | Bioconductor |
| AnnotationDbi | 1.50.3 | Bioconductor |
| clusterProfiler | 3.16.1 | Bioconductor |
| ggplot2 | 3.3.5 | CRAN |
| pheatmap | 1.0.13 | CRAN |
| pROC | 1.18.0 | CRAN |
| dplyr | 1.0.7 | CRAN |
| VennDiagram | 1.7.3 | CRAN |
| ggpubr | 0.4.0 | CRAN |
| RColorBrewer | 1.1.3 | CRAN |

Install the CRAN packages with:

```r
install.packages(c("ggplot2", "pheatmap", "pROC", "dplyr",
                   "VennDiagram", "ggpubr", "RColorBrewer"))
```

Install the Bioconductor packages with:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("limma", "edgeR", "org.Hs.eg.db",
                       "AnnotationDbi", "clusterProfiler"))
```

## How to Run

1. Place your clean `BALF_cfRNA_counts.csv` under `./data/` (rownames: Ensembl gene IDs; 24 columns: COPD_1–8, PF_1–8, LC_1–8; values: raw counts).
2. Run the pipeline from the project root: `source("analysis_pipeline.R")`.
3. Outputs are written to `./results/tables/` (CSV tables) and `./results/figures/` (PDF/PNG figures).

