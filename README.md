# RNA-seq Analysis Pipelines

This repository contains a complete RNA-seq workflow, from raw FASTQ
processing through downstream R-based analysis and visualization. It is
organized into three components:

1. **Upstream processing** — a Bash pipeline that turns paired-end
   uRNA-seq (Total RNA-seq) FASTQ files into gene-level read counts.
2. **BALF cfRNA analysis** — R pipeline for Bronchoalveolar Lavage Fluid
   cfRNA expression datasets (differential expression, ROC, Venn, GO).
3. **Embryo RNA-seq analysis** — R pipelines for PCA and stage-specific
   gene/heatmap analysis of mouse embryo mRNA and total RNA datasets.

---

## 1. Upstream Processing (`uRNA_seq_pipeline.sh`)

Bash pipeline to process paired-end uRNA-seq data from raw FASTQ to
gene-level read counts: adapter trimming, QC, splice-aware alignment,
PCR duplicate removal, and quantification.

### Environment setup

- Install miniconda if you do not have it: https://docs.conda.io/en/latest/miniconda.html
- Clone this repo and change into the directory.
- Create the environment:

  ```bash
  conda env create -f environment.yml
  # or
  mamba env create -f environment.yml

  conda activate rna-seq-mamba
  ```

### Required reference files

Place these under `./reference/`, or update the paths (`GENOME_INDEX`,
`SPLICE_SITES`, `ANNOTATION_GTF`) inside the script:

- HISAT2 genome index (prefix: `genome_index`)
- Known splice site file (`splicesites.txt`, extracted with HISAT2 tools)
- Gene annotation in GTF format (`annotation.gtf`)

### Input data

- Paired-end FASTQ files in the working directory, named
  `<SAMPLE>_R1.fastq.gz` and `<SAMPLE>_R2.fastq.gz`.
- Add sample names to the `SAMPLES` array in `uRNA_seq_pipeline.sh`
  (e.g., `SAMPLES=("sample1" "sample2")`).

### Run

Edit the **Configuration** section inside `uRNA_seq_pipeline.sh` to set
reference paths, the `SAMPLES` array, and compute resources (threads),
then run:

```bash
chmod +x uRNA_seq_pipeline.sh
./uRNA_seq_pipeline.sh
```

---

## 2. BALF cfRNA Analysis (`analysis_pipeline.R`)

R analysis pipeline for BALF cfRNA expression datasets.

### Required packages

| Package         | Version | Source       |
|-----------------|---------|--------------|
| limma           | 3.44.3  | Bioconductor |
| edgeR           | 3.30.3  | Bioconductor |
| org.Hs.eg.db    | 3.11.4  | Bioconductor |
| AnnotationDbi   | 1.50.3  | Bioconductor |
| clusterProfiler | 3.16.1  | Bioconductor |
| ggplot2         | 3.3.5   | CRAN         |
| pheatmap        | 1.0.13  | CRAN         |
| pROC            | 1.18.0  | CRAN         |
| dplyr           | 1.0.7   | CRAN         |
| VennDiagram     | 1.7.3   | CRAN         |
| ggpubr          | 0.4.0   | CRAN         |
| RColorBrewer    | 1.1.3   | CRAN         |

```r
install.packages(c("ggplot2", "pheatmap", "pROC", "dplyr",
                   "VennDiagram", "ggpubr", "RColorBrewer"))

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("limma", "edgeR", "org.Hs.eg.db",
                       "AnnotationDbi", "clusterProfiler"))
```

### Run

1. Place `BALF_cfRNA_counts.csv` under `./data/` (rownames: Ensembl gene
   IDs; 24 columns: COPD_1–8, PF_1–8, LC_1–8; values: raw counts).
2. Run from the project root: `source("analysis_pipeline.R")`.
3. Outputs go to `./results/tables/` (CSV) and `./results/figures/` (PDF/PNG).

---

## 3. Embryo RNA-seq Analysis

R pipelines for mouse embryo RNA-seq datasets (mRNA and total RNA),
covering two analyses:

- **PCA** (`PCA.R`) — sample-level principal component analysis on FPKM.
- **Stage-specific genes & heatmap** (`Heatmap.R`) — stage-specific gene
  identification from raw counts, heatmap visualization, and GO enrichment.

### Required packages

**PCA analysis (`PCA.R`)**

| Package    | Version | Source |
|------------|---------|--------|
| factoextra | 1.0.7   | CRAN   |
| cluster    | 2.1.4   | CRAN   |
| ggplot2    | 4.0.1   | CRAN   |
| dplyr      | 1.1.3   | CRAN   |

```r
install.packages(c("factoextra", "cluster", "ggplot2", "dplyr"))
```

**Stage-specific genes & heatmap (`Heatmap.R`)**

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

```r
install.packages(c("pheatmap", "dplyr", "tidyr", "ggplot2", "RColorBrewer"))

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("DESeq2", "clusterProfiler", "org.Mm.eg.db"))
```

> **Note:** `PCA.R` and `Heatmap.R` pin different versions of `dplyr`
> (1.1.3 vs 1.0.7) and `ggplot2` (4.0.1 vs 3.3.5). A single R session can
> only load one version of each package at a time. If you run both scripts
> in the same environment, reconcile these to one version each; if they run
> in separate environments, no action is needed.

### Run

**PCA analysis**

1. Place the FPKM matrix under `./data/`, using either
   `embryo_mRNA_fpkm.csv` or `embryo_totalRNA_fpkm.csv`
   (rownames: Ensembl gene IDs; columns: samples; values: FPKM).
2. Run from the project root: `source("PCA.R")`.

**Stage-specific genes & heatmap**

1. Place the raw count matrix under `./data/`, using either
   `embryo_mRNA_counts.csv` or `embryo_totalRNA_counts.csv`
   (rownames: Ensembl gene IDs; columns: samples grouped by developmental
   stage; values: raw counts).
2. Run from the project root: `source("Heatmap.R")`.