# 
## Overview

Bash pipeline to process paired-end uRNA-seq (Total RNA-seq) data from raw FASTQ to gene-level read counts, including adapter trimming, QC, splice-aware alignment, PCR duplicate removal, and quantification.

## Getting started

- Install miniconda if you do not have it already - https://docs.conda.io/en/latest/miniconda.html
- Git clone this repo
- Change into this directory
- Create a virtual environment with required packages.

    ```bash
    conda env create -f environment.yml
##  or 
    mamba env create -f environment.yml 
    conda activate rna-seq-mamba
    ```

- Edit the **Configuration section inside `uRNA_seq_pipeline.sh`** to set your reference paths, the `SAMPLES` array, and compute resources (e.g., number of threads).

## Required reference files

- HISAT2 genome index (Prefix: `genome_index`)
- Known splice site file (`splicesites.txt`, extracted with HISAT2 tools)
- Gene annotation in GTF format (`annotation.gtf`)

Place these under the `./reference/` directory, or update the corresponding paths (`GENOME_INDEX`, `SPLICE_SITES`, `ANNOTATION_GTF`) directly within the script.

## Input data

- Paired-end FASTQ files must be located in the working directory and named using the format: `<SAMPLE>_R1.fastq.gz` and `<SAMPLE>_R2.fastq.gz`
- Add your sample names to the `SAMPLES` array in `uRNA_seq_pipeline.sh` (e.g., `SAMPLES=("sample1" "sample2")`).

## To run code

```bash
chmod +x uRNA_seq_pipeline.sh
./uRNA_seq_pipeline.sh
