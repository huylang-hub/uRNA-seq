#!/usr/bin/env bash
#
# uRNA-seq batch processing pipeline (with PCR duplicate removal)
# Usage: ./uRNA_seq_pipeline.sh
#
# Required tools: trim_galore, fastqc, hisat2, samtools, picard, featureCounts
#
# Expected directory layout (relative to the working directory):
#   ./reference/genome_index            HISAT2 genome index prefix
#   ./reference/splicesites.txt         HISAT2 known splice sites
#   ./reference/annotation.gtf          Gene annotation in GTF format
#   ./<SAMPLE>_R1.fastq.gz          Raw paired-end reads (R1)
#   ./<SAMPLE>_R2.fastq.gz          Raw paired-end reads (R2)

set -euo pipefail

# ---------------- Configuration ----------------
THREADS=16
GENOME_INDEX="./reference/genome_index"
SPLICE_SITES="./reference/splicesites.txt"
ANNOTATION_GTF="./reference/annotation.gtf"
OUTPUT_COUNTS="all_samples_counts.txt"
REPORT="processing_report.txt"

# Sample list - edit as needed
SAMPLES=("")

# Working directories
LOG_DIR="./logs"
FASTQC_DIR="./fastqc_results"
TMP_DIR="./tmp"

mkdir -p "${LOG_DIR}" "${FASTQC_DIR}" "${TMP_DIR}"

echo "Starting Total RNA-seq batch processing (with PCR duplicate removal)..."
echo "Number of samples: ${#SAMPLES[@]}"
echo "Start time: $(date)"

# ---------------- Stage 1: per-sample processing ----------------
for SAMPLE in "${SAMPLES[@]}"; do
    echo "=========================================="
    echo "Processing sample: ${SAMPLE}"
    echo "Start time: $(date)"

    # File paths
    R1_RAW="${SAMPLE}_R1.fastq.gz"
    R2_RAW="${SAMPLE}_R2.fastq.gz"
    R1_TRIMMED="${SAMPLE}_R1_val_1.fq.gz"
    R2_TRIMMED="${SAMPLE}_R2_val_2.fq.gz"
    SAM_FILE="${SAMPLE}.sam"
    BAM_SORTED="${SAMPLE}.sorted.bam"
    BAM_DEDUP="${SAMPLE}_dedup.bam"
    METRICS_FILE="${SAMPLE}_picard.metrics"
    RG_BAM="${TMP_DIR}/${SAMPLE}_with_rg.bam"

    # Step 1: Adapter trimming and quality control
    echo "Step 1: Trim Galore..."
    if ! trim_galore --paired -j 4 --phred33 --clip_R1 7 \
                     --quality 20 --length 10 --stringency 3 \
                     "${R1_RAW}" "${R2_RAW}" \
                     2> "${LOG_DIR}/${SAMPLE}_trim_galore.log"; then
        echo "ERROR: ${SAMPLE} adapter trimming failed"
        continue
    fi

    # Step 2: FastQC on trimmed reads
    echo "Step 2: FastQC..."
    fastqc -t 8 "${R1_TRIMMED}" "${R2_TRIMMED}" \
           -o "${FASTQC_DIR}/" \
           2> "${LOG_DIR}/${SAMPLE}_fastqc.log" || true

    # Step 3: HISAT2 alignment
    echo "Step 3: HISAT2 alignment..."
    if ! hisat2 -p "${THREADS}" \
                --dta \
                --rna-strandness RF \
                --known-splicesite-infile "${SPLICE_SITES}" \
                -x "${GENOME_INDEX}" \
                -1 "${R1_TRIMMED}" \
                -2 "${R2_TRIMMED}" \
                -S "${SAM_FILE}" \
                --summary-file "${LOG_DIR}/${SAMPLE}_hisat2_summary.txt" \
                2> "${LOG_DIR}/${SAMPLE}_hisat2.log"; then
        echo "ERROR: ${SAMPLE} HISAT2 alignment failed"
        continue
    fi

    # Step 4: Convert SAM to sorted BAM
    echo "Step 4: SAM -> sorted BAM..."
    if ! samtools view -@ "${THREADS}" -bS "${SAM_FILE}" \
         | samtools sort -@ "${THREADS}" -o "${BAM_SORTED}" - \
             2> "${LOG_DIR}/${SAMPLE}_samtools.log"; then
        echo "ERROR: ${SAMPLE} BAM conversion failed"
        continue
    fi

    # Step 5: Index sorted BAM (required by Picard)
    echo "Step 5: Indexing BAM..."
    samtools index "${BAM_SORTED}" 2>> "${LOG_DIR}/${SAMPLE}_samtools.log"

    # Step 6: Remove PCR duplicates with Picard
    echo "Step 6: Picard MarkDuplicates..."

    # 6a: Add read group information
    if ! picard AddOrReplaceReadGroups \
        --INPUT "${BAM_SORTED}" \
        --OUTPUT "${RG_BAM}" \
        --RGID "${SAMPLE//[^a-zA-Z0-9_.-]/_}" \
        --RGLB "lib1" \
        --RGPL "ILLUMINA" \
        --RGPU "unit1" \
        --RGSM "${SAMPLE}" \
        2> "${LOG_DIR}/${SAMPLE}_AddReadGroups.log"; then
        echo "ERROR: ${SAMPLE} AddOrReplaceReadGroups failed"
        continue
    fi

    # 6b: Mark and remove duplicates
    if ! picard MarkDuplicates \
        --INPUT "${RG_BAM}" \
        --OUTPUT "${BAM_DEDUP}" \
        --METRICS_FILE "${METRICS_FILE}" \
        --REMOVE_DUPLICATES true \
        --CREATE_INDEX true \
        --ASSUME_SORTED true \
        2> "${LOG_DIR}/${SAMPLE}_MarkDuplicates.log"; then
        echo "ERROR: ${SAMPLE} MarkDuplicates failed"
        rm -f "${RG_BAM}"
        continue
    fi

    # 6c: Clean up intermediate read-group BAM
    rm -f "${RG_BAM}"

    # Clean up intermediate files to save space
    echo "Cleaning up intermediate files..."
    rm -f "${SAM_FILE}"
    rm -f "${BAM_SORTED}" "${BAM_SORTED}.bai"

    echo "Sample ${SAMPLE} processed successfully."
    echo "Finish time: $(date)"
    echo "=========================================="
done

echo "All samples processed."
echo "Starting featureCounts quantification..."
echo "Start time: $(date)"

# ---------------- Stage 2: featureCounts quantification ----------------
BAM_FILES=()
for SAMPLE in "${SAMPLES[@]}"; do
    BAM_FILE="${SAMPLE}_dedup.bam"
    if [ -f "${BAM_FILE}" ]; then
        BAM_FILES+=("${BAM_FILE}")
    else
        echo "WARNING: ${BAM_FILE} not found, skipping."
    fi
done

echo "BAM files to process: ${BAM_FILES[*]}"

# Step 7: featureCounts
echo "Step 7: featureCounts..."
if featureCounts -t transcript -g gene_id -p -T "${THREADS}" \
                 -s 2 \
                 -a "${ANNOTATION_GTF}" \
                 -o "${OUTPUT_COUNTS}" \
                 "${BAM_FILES[@]}" \
                 2> "${LOG_DIR}/featureCounts.log"; then
    echo "featureCounts completed."
    echo "Output file: ${OUTPUT_COUNTS}"
else
    echo "ERROR: featureCounts failed"
fi

echo "Pipeline finished."
echo "End time: $(date)"

# ---------------- Generate processing report ----------------
echo "Generating processing report..."
{
    echo "=== RNA-seq processing report (with PCR duplicate removal) ==="
    echo "Date: $(date)"
    echo "Number of samples: ${#SAMPLES[@]}"
    echo "Successfully processed BAM files: ${#BAM_FILES[@]}"
    echo "Counts output file: ${OUTPUT_COUNTS}"
    echo "Log directory: ${LOG_DIR}/"
    echo ""
    echo "Duplicate removal statistics:"
} > "${REPORT}"

for SAMPLE in "${SAMPLES[@]}"; do
    METRICS_FILE="${SAMPLE}_picard.metrics"
    if [ -f "${METRICS_FILE}" ]; then
        echo "Sample ${SAMPLE}:" >> "${REPORT}"
        grep -A 2 "## METRICS" "${METRICS_FILE}" | tail -n 1 >> "${REPORT}"
    fi
done

echo "Processing report saved to: ${REPORT}"