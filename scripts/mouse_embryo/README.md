# Embryo RNA-seq Analysis Pipeline

This repository contains the R analysis pipeline for mouse embryo RNA-seq
expression datasets (mRNA and total RNA). It covers two analyses:

- **PCA** — sample-level principal component analysis on FPKM values.
- **Stage-specific genes & heatmap** — identification of stage-specific
  expressed genes from raw counts, visualization as a heatmap, and GO
  enrichment of the stage-specific gene sets.

## Prerequisites

The pipeline was developed and tested with the following package versions.
Pinning to these versions is recommended for reproducibility.

### PCA analysis (`PCA.R`)

| Package     | Version | Source |
|-------------|---------|--------|
| factoextra  | 1.0.7   | CRAN   |
| cluster     | 2.1.4   | CRAN   |
| ggplot2     | 4.0.1   | CRAN   |
| dplyr       | 1.1.3   | CRAN   |

Install the CRAN packages with:

```r
install.packages(c("factoextra", "cluster", "ggplot2", "dplyr"))
```

### Stage-specific genes & heatmap analysis (`Heatmap.R`)

| Package         | Version | Source       |
|-----------------|---------|--------------|
| DESeq2          | 1.28.1  | Bioconductor |
| clusterProfiler | 3.16.1  | Bioconductor |
| org.Mm.eg.db    | 3.11.4  | Bioconductor |
| pheatmap        | 1.0.13  | CRAN         |
| dplyr           | 1.0.7   | CRAN         |
| tidyr           | 1.2.0   | CRAN         |
| ggplot2         | 3.3.5   | CRAN         |
| RColorBrewer    | 1.1.3   | CRAN         |

Install the CRAN packages with:

```r
install.packages(c("pheatmap", "dplyr", "tidyr", "ggplot2", "RColorBrewer"))
```

Install the Bioconductor packages with:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("DESeq2", "clusterProfiler", "org.Mm.eg.db"))
```

> **Note:** The two scripts pin different versions of `dplyr` (1.1.3 for PCA,
> 1.0.7 for the heatmap) and `ggplot2` (4.0.1 vs 3.3.5). A single R session can
> only load one version of each package at a time. If you run both scripts in
> the same environment, reconcile these to one version each; if they run in
> separate environments, no action is needed.

## How to Run

### PCA analysis

1. Place your FPKM matrix under `./data/`, using either
   `embryo_mRNA_fpkm.csv` or `embryo_totalRNA_fpkm.csv`
   (rownames: Ensembl gene IDs; columns: samples; values: FPKM).
2. Run from the project root: `source("PCA.R")`.

### Stage-specific genes & heatmap analysis

1. Place your raw count matrix under `./data/`, using either
   `embryo_mRNA_counts.csv` or `embryo_totalRNA_counts.csv`
   (rownames: Ensembl gene IDs; columns: samples grouped by developmental
   stage; values: raw counts).
2. Run from the project root: `source("Heatmap.R")`.