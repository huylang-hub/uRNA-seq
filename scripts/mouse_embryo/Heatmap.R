# ==============================================================================
# Stage-Specific Gene Clustering Heatmap (Mouse Early Embryo Development)
# ------------------------------------------------------------------------------
# Input:   data/embryo_totalRNA_counts.csv or embryo_mRNA_counts.csv
#          - rownames: gene IDs
#          - 12 columns: MII, 1C, E2C, L2C, 4C, 8C (2 replicates each)
#          - values: raw counts
# Output:  stage_specific_heatmap/ (CSV tables, PDF plots, analysis report)
# Method:  DESeq2 one-vs-rest DE analysis + specificity scoring per stage
# Usage:   Rscript Heatmap.R
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Environment setup
# ------------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(pheatmap)
  library(ggplot2)
  library(RColorBrewer)
  library(gridExtra)
})
setwd("D:\\uRNA-seq\\")

mycounts <- as.matrix(read.csv("data/embryo_mRNA_counts.csv",
                               row.names = 1, check.names = FALSE))
colnames(mycounts) <- c("MII_1", "MII_2", "1C_1", "1C_2", "E2C_1", "E2C_2",
                        "L2C_1", "L2C_2", "4C_1", "4C_2", "8C_1", "8C_2")

output_dir <- "stage_specific_heatmap"
if (!dir.exists(output_dir)) dir.create(output_dir)

expr_data <- mycounts
cat("Expression matrix dimensions:", dim(expr_data), "\n")
cat("Sample names:", colnames(expr_data), "\n")

# ------------------------------------------------------------------------------
# 2. Build sample metadata (three groups: MII, 1C, 2C-8C)
# ------------------------------------------------------------------------------
samples <- colnames(expr_data)

# Assign each sample to a developmental stage
stage <- character(length(samples))
for (i in seq_along(samples)) {
  sample_name <- samples[i]
  if (grepl("MII", sample_name)) {
    stage[i] <- "MII"
  } else if (grepl("1C|1c", sample_name, ignore.case = TRUE)) {
    stage[i] <- "1C"
  } else if (grepl("E2C|L2C|4C|8C", sample_name)) {
    stage[i] <- "2C-8C"
  } else {
    stage[i] <- "Unknown"
  }
}

sample_info <- data.frame(
  sample = samples,
  stage  = factor(stage, levels = c("MII", "1C", "2C-8C"))
)
rownames(sample_info) <- samples

cat("\nSample count per group:\n")
print(table(sample_info$stage))

# ------------------------------------------------------------------------------
# 3. Filter low-expression genes
# ------------------------------------------------------------------------------
keep <- rowSums(expr_data > 10) >= 2
expr_filtered <- expr_data[keep, ]
cat("\nGenes retained after filtering:", nrow(expr_filtered), "\n")

# ------------------------------------------------------------------------------
# 4. Build main DESeq2 object
# ------------------------------------------------------------------------------
count_matrix <- as.matrix(expr_filtered)
mode(count_matrix) <- "integer"

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = sample_info,
  design    = ~ stage
)
dds <- DESeq(dds)

# ------------------------------------------------------------------------------
# 5. Normalized counts for specificity scoring
# ------------------------------------------------------------------------------
norm_counts <- counts(dds, normalized = TRUE)

# ------------------------------------------------------------------------------
# 6. One-vs-rest differential expression per stage
# ------------------------------------------------------------------------------
stages <- levels(dds$stage)
stage_specific_genes     <- list()  # genes used in heatmap (1/10 subset)
stage_all_specific_genes <- list()  # all specific genes (no cap)

# Analysis thresholds
log2fc_threshold       <- 2
padj_threshold         <- 0.05
specificity_threshold  <- 3
expr_threshold         <- 20
stage_ratio_threshold  <- 2

cat("\n=== Starting per-stage specific gene analysis ===\n")

for (i in seq_along(stages)) {
  current_stage <- stages[i]
  cat("\nAnalyzing stage:", current_stage, "\n")
  
  # Relabel samples as target (current stage) vs others
  temp_info <- sample_info
  temp_info$group <- ifelse(temp_info$stage == current_stage, "target", "others")
  temp_info$group <- factor(temp_info$group, levels = c("others", "target"))
  
  # Build a DESeq2 object for this contrast
  temp_dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData   = temp_info,
    design    = ~ group
  )
  temp_dds <- DESeq(temp_dds)
  
  res <- results(temp_dds, contrast = c("group", "target", "others"),
                 alpha = padj_threshold)
  
  # Significantly up-regulated genes
  sig_up <- rownames(res)[which(
    res$padj < padj_threshold &
      res$log2FoldChange > log2fc_threshold &
      !is.na(res$padj)
  )]
  
  cat("  DE analysis: found", length(sig_up), "significantly up-regulated genes\n")
  
  if (length(sig_up) > 0) {
    target_samples <- rownames(temp_info)[temp_info$group == "target"]
    other_samples  <- rownames(temp_info)[temp_info$group == "others"]
    
    target_mean <- rowMeans(norm_counts[sig_up, target_samples, drop = FALSE])
    other_mean  <- rowMeans(norm_counts[sig_up, other_samples,  drop = FALSE])
    
    # Specificity score: target-stage expression / other-stage expression
    specificity_score <- target_mean / (other_mean + 1)
    
    # Mean expression per stage
    stage_means <- matrix(0, nrow = length(sig_up), ncol = length(stages))
    rownames(stage_means) <- sig_up
    colnames(stage_means) <- stages
    for (j in seq_along(stages)) {
      stage_samples <- rownames(sample_info)[sample_info$stage == stages[j]]
      if (length(stage_samples) > 0) {
        stage_means[, j] <- rowMeans(norm_counts[sig_up, stage_samples, drop = FALSE])
      }
    }
    
    # Stage with highest expression per gene
    max_stage      <- apply(stage_means, 1, which.max)
    max_stage_name <- stages[max_stage]
    
    # Ratio of current-stage expression to the next-highest stage
    stage_ratios <- numeric(length(sig_up))
    names(stage_ratios) <- sig_up
    for (gene in sig_up) {
      expr_values        <- stage_means[gene, ]
      current_expr       <- expr_values[current_stage]
      other_stages_expr  <- expr_values[names(expr_values) != current_stage]
      if (length(other_stages_expr) > 0) {
        other_expr          <- max(other_stages_expr)
        stage_ratios[gene]  <- current_expr / (other_expr + 1)
      } else {
        stage_ratios[gene]  <- Inf
      }
    }
    
    # Combined selection criteria
    selected_genes <- sig_up[
      specificity_score > specificity_threshold &
        target_mean > expr_threshold &
        max_stage_name == current_stage &
        stage_ratios > stage_ratio_threshold
    ]
    
    cat("  Specificity filter: found", length(selected_genes),
        "stage-specific highly-expressed genes\n")
    
    stage_all_specific_genes[[current_stage]] <- selected_genes
    
    # Take 1/10 of genes for the heatmap (min 10, max 200)
    if (length(selected_genes) > 0) {
      specificity_scores_selected <- specificity_score[selected_genes]
      selected_genes_sorted <- selected_genes[order(-specificity_scores_selected)]
      
      n_genes_total <- length(selected_genes_sorted)
      n_for_heatmap <- max(10, min(200, round(n_genes_total / 10)))
      
      cat(sprintf("  Genes used in heatmap: %d (%.1f%% of total)\n",
                  n_for_heatmap, (n_for_heatmap / n_genes_total) * 100))
      
      stage_specific_genes[[current_stage]] <-
        selected_genes_sorted[1:n_for_heatmap]
    } else {
      stage_specific_genes[[current_stage]] <- character(0)
    }
    
    # Save detailed gene information (all selected genes)
    if (length(selected_genes) > 0) {
      gene_info <- data.frame(
        GeneID            = selected_genes,
        Stage             = current_stage,
        log2FoldChange    = res[selected_genes, "log2FoldChange"],
        padj              = res[selected_genes, "padj"],
        Specificity_Score = specificity_score[selected_genes],
        Mean_Expr_Target  = target_mean[selected_genes],
        Mean_Expr_Others  = other_mean[selected_genes],
        Fold_Change       = 2^res[selected_genes, "log2FoldChange"],
        Max_Expr_Stage    = max_stage_name[selected_genes],
        Ratio_vs_Second   = stage_ratios[selected_genes],
        stringsAsFactors  = FALSE
      )
      
      # Add per-stage expression columns
      for (stage_name in stages) {
        gene_info[[paste0("Expr_", stage_name)]] <-
          stage_means[selected_genes, stage_name]
      }
      
      gene_info <- gene_info[order(-gene_info$Specificity_Score), ]
      gene_info$In_Heatmap <-
        gene_info$GeneID %in% stage_specific_genes[[current_stage]]
      
      write.csv(gene_info,
                file.path(output_dir, paste0(current_stage, "_specific_genes.csv")),
                row.names = FALSE)
    }
  } else {
    stage_specific_genes[[current_stage]]     <- character(0)
    stage_all_specific_genes[[current_stage]] <- character(0)
    cat("  No significantly up-regulated genes found\n")
  }
}

# ------------------------------------------------------------------------------
# 7. Summarize results
# ------------------------------------------------------------------------------
cat("\n=== Stage-specific gene summary ===\n")
cat("=== All selected genes ===\n")
for (stage in stages) {
  n_genes <- length(stage_all_specific_genes[[stage]])
  cat(sprintf("%-10s: %4d genes\n", stage, n_genes))
}

cat("\n=== Genes used in heatmap (1/10 per stage) ===\n")
heatmap_genes_count <- 0
for (stage in stages) {
  n_genes <- length(stage_specific_genes[[stage]])
  cat(sprintf("%-10s: %4d genes (%.1f%%)\n",
              stage, n_genes,
              ifelse(length(stage_all_specific_genes[[stage]]) > 0,
                     (n_genes / length(stage_all_specific_genes[[stage]])) * 100, 0)))
  heatmap_genes_count <- heatmap_genes_count + n_genes
}

all_heatmap_genes <- unique(unlist(stage_specific_genes))
cat(sprintf("\nHeatmap total: %d genes\n", length(all_heatmap_genes)))

# ------------------------------------------------------------------------------
# 8. Draw heatmap (1/10 subset, preserving stage proportions)
# ------------------------------------------------------------------------------
if (length(all_heatmap_genes) > 0) {
  # VST-transformed expression matrix
  vsd      <- vst(dds, blind = FALSE)
  expr_mat <- assay(vsd)[all_heatmap_genes, ]
  
  # Z-score normalization with truncation at +/- 2.5
  expr_zscore <- t(scale(t(expr_mat)))
  expr_zscore[expr_zscore >  2.5] <-  2.5
  expr_zscore[expr_zscore < -2.5] <- -2.5
  
  # Order samples by stage
  sample_order <- order(sample_info$stage)
  
  # Map each heatmap gene to its specific stage
  gene_stage <- rep(NA, length(all_heatmap_genes))
  names(gene_stage) <- all_heatmap_genes
  for (stage in stages) {
    genes_in_stage <- stage_specific_genes[[stage]]
    if (length(genes_in_stage) > 0) {
      gene_stage[genes_in_stage] <- stage
    }
  }
  
  # Order genes by stage, then by specificity score within each stage
  gene_order <- c()
  for (stage in stages) {
    genes_in_stage <- names(gene_stage)[gene_stage == stage]
    if (length(genes_in_stage) > 0) {
      stage_samples <- rownames(sample_info)[sample_info$stage == stage]
      other_samples <- rownames(sample_info)[sample_info$stage != stage]
      if (length(stage_samples) > 0 && length(other_samples) > 0) {
        stage_mean         <- rowMeans(norm_counts[genes_in_stage, stage_samples, drop = FALSE])
        other_mean         <- rowMeans(norm_counts[genes_in_stage, other_samples, drop = FALSE])
        specificity_scores <- stage_mean / (other_mean + 1)
        genes_in_stage     <- genes_in_stage[order(-specificity_scores)]
      }
      gene_order <- c(gene_order, genes_in_stage)
    }
  }
  
  # Color scheme
  stage_colors <- c(
    MII     = "#E41A1C",
    `1C`    = "#377EB8",
    `2C-8C` = "#4DAF4A"
  )
  
  # Annotations
  row_annotation <- data.frame(Stage = gene_stage[gene_order])
  rownames(row_annotation) <- gene_order
  
  col_annotation <- data.frame(Stage = sample_info[sample_order, "stage"])
  rownames(col_annotation) <- colnames(expr_mat)[sample_order]
  
  cat("\n=== Heatmap parameter setup ===\n")
  
  # Gene count per stage
  stage_counts <- sapply(stages, function(s) sum(gene_stage == s, na.rm = TRUE))
  total_genes  <- sum(stage_counts)
  
  cat("Heatmap gene count per stage:\n")
  for (i in seq_along(stages)) {
    cat(sprintf("  %-10s: %d genes (%.1f%%)\n",
                stages[i], stage_counts[i],
                (stage_counts[i] / total_genes) * 100))
  }
  
  base_width <- 12  # heatmap width (inches)
  
  if (total_genes > 0) {
    # Genes displayed per vertical inch, scaled by total count
    if (total_genes <= 100) {
      genes_per_inch <- 8
    } else if (total_genes <= 300) {
      genes_per_inch <- 12
    } else if (total_genes <= 600) {
      genes_per_inch <- 15
    } else {
      genes_per_inch <- 20
    }
    
    calculated_height <- total_genes / genes_per_inch
    plot_height       <- max(8, min(16, calculated_height))
    
    cat("\nHeatmap settings:\n")
    cat(sprintf("  Total genes: %d\n", total_genes))
    cat(sprintf("  Genes per inch: %d\n", genes_per_inch))
    cat(sprintf("  Calculated height: %.1f in\n", calculated_height))
    cat(sprintf("  Used height: %.1f in\n", plot_height))
    cat(sprintf("  Used width: %.1f in\n", base_width))
    cat(sprintf("  Aspect ratio: %.2f\n", plot_height / base_width))
    
    # Average per-gene height in points (1 inch = 72 points)
    avg_gene_height <- plot_height / total_genes * 72
    
    # Column gap positions aligned with the reordered samples
    ordered_stage_counts <- table(sample_info[sample_order, "stage"])
    gaps_col_pos <- cumsum(ordered_stage_counts)[-length(stages)]
    
    # Main heatmap
    pdf(file.path(output_dir, "stage_specific_genes_heatmap_proportion.pdf"),
        width = base_width, height = plot_height)
    pheatmap(
      expr_zscore[gene_order, sample_order],
      color             = colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(100),
      cluster_rows      = FALSE,
      cluster_cols      = FALSE,
      show_rownames     = total_genes <= 200,
      show_colnames     = TRUE,
      annotation_row    = row_annotation,
      annotation_col    = col_annotation,
      annotation_colors = list(Stage = stage_colors),
      main = paste0("Stage-Specific Highly Expressed Genes\n",
                    "(Showing 1/10 of each stage, total: ", total_genes, " genes)"),
      fontsize          = 10,
      fontsize_row      = ifelse(total_genes <= 100, 8,
                                 ifelse(total_genes <= 200, 6, 4)),
      fontsize_col      = 10,
      gaps_row          = cumsum(stage_counts)[-length(stage_counts)],
      gaps_col          = gaps_col_pos,
      cellwidth         = 30,
      cellheight        = ifelse(total_genes <= 400, avg_gene_height / 2, NA)
    )
    dev.off()
    cat("\nProportional heatmap saved to: stage_specific_genes_heatmap_proportion.pdf\n")
    
    # ----------------------------------------------------------------------
    # 9. Bar charts comparing total vs heatmap gene counts per stage
    # ----------------------------------------------------------------------
    pdf(file.path(output_dir, "stage_gene_proportion_diagram.pdf"),
        width = 10, height = 6)
    
    prop_data <- data.frame(
      Stage         = factor(stages, levels = stages),
      Total_Genes   = sapply(stage_all_specific_genes, length),
      Heatmap_Genes = stage_counts
    )
    
    p1 <- ggplot(prop_data, aes(x = Stage, y = Total_Genes, fill = Stage)) +
      geom_bar(stat = "identity") +
      geom_text(aes(label = Total_Genes), vjust = -0.3, size = 5) +
      scale_fill_manual(values = stage_colors) +
      theme_minimal() +
      theme(legend.position = "none") +
      labs(title = "Total Stage-Specific Genes", x = "Stage", y = "Number of Genes") +
      ylim(0, max(prop_data$Total_Genes) * 1.2)
    
    p2 <- ggplot(prop_data, aes(x = Stage, y = Heatmap_Genes, fill = Stage)) +
      geom_bar(stat = "identity") +
      geom_text(aes(label = paste0(Heatmap_Genes, "\n(",
                                   round((Heatmap_Genes / Total_Genes) * 100, 1), "%)")),
                vjust = -0.3, size = 4) +
      scale_fill_manual(values = stage_colors) +
      theme_minimal() +
      theme(legend.position = "none") +
      labs(title = "Genes in Heatmap (1/10 of each stage)",
           x = "Stage", y = "Number of Genes") +
      ylim(0, max(prop_data$Heatmap_Genes) * 1.2)
    
    grid.arrange(p1, p2, ncol = 2,
                 top = "Comparison: Total Genes vs Heatmap Genes (1/10 sampling)")
    dev.off()
    cat("Gene count comparison saved to: stage_gene_proportion_diagram.pdf\n")
    
  } else {
    cat("\nWarning: no genes available for the heatmap\n")
  }
  
  # ----------------------------------------------------------------------
  # 10. Save full stage-specific gene list
  # ----------------------------------------------------------------------
  all_genes_df <- data.frame()
  for (stage in stages) {
    genes_in_stage <- stage_all_specific_genes[[stage]]
    if (length(genes_in_stage) > 0) {
      temp_df <- data.frame(
        GeneID         = genes_in_stage,
        Specific_Stage = stage,
        In_Heatmap     = genes_in_stage %in% stage_specific_genes[[stage]],
        stringsAsFactors = FALSE
      )
      all_genes_df <- rbind(all_genes_df, temp_df)
    }
  }
  write.csv(all_genes_df,
            file.path(output_dir, "all_stage_specific_genes.csv"),
            row.names = FALSE)
  
  # ----------------------------------------------------------------------
  # 11. Generate analysis report
  # ----------------------------------------------------------------------
  sink(file.path(output_dir, "analysis_report.txt"))
  cat("=== Mouse Early Embryo Development Stage-Specific Gene Analysis Report ===\n\n")
  cat("Analysis date:", date(), "\n\n")
  
  cat("Sample grouping strategy:\n")
  cat("  - MII:   Oocyte stage\n")
  cat("  - 1C:    Zygote stage\n")
  cat("  - 2C-8C: 2- to 8-cell stage (E2C, L2C, 4C, 8C combined)\n\n")
  
  cat("Analysis parameters:\n")
  cat("  - log2FoldChange threshold:", log2fc_threshold, "\n")
  cat("  - Adjusted p-value threshold:", padj_threshold, "\n")
  cat("  - Specificity score threshold:", specificity_threshold, "\n")
  cat("  - Expression threshold:", expr_threshold, "\n")
  cat("  - Stage ratio threshold:", stage_ratio_threshold, "\n\n")
  
  cat("Stage-specific gene counts:\n")
  for (stage in stages) {
    total   <- length(stage_all_specific_genes[[stage]])
    heatmap <- length(stage_specific_genes[[stage]])
    cat(sprintf("  %-10s: %4d total genes, %d shown in heatmap (%.1f%%)\n",
                stage, total, heatmap,
                ifelse(total > 0, (heatmap / total) * 100, 0)))
  }
  
  cat("\nHeatmap strategy notes:\n")
  cat("  1. Each stage contributes 1/10 of its specific genes to the heatmap\n")
  cat("  2. Minimum 10, maximum 200 genes per stage\n")
  cat("  3. Gene counts in the heatmap reflect true proportional differences\n")
  cat("  4. All selected genes are saved in the CSV files\n")
  
  sink()
  
  cat("\n=== Analysis complete ===\n")
  cat("All results saved to '", output_dir, "' directory\n", sep = "")
} else {
  cat("\nWarning: no stage-specific genes found\n")
}
# ==============================================================================
#######################################################

# GO analysis

library(clusterProfiler)
library(org.Mm.eg.db)
library(dplyr)
library(tidyr)

# Set working directory

output_dir <- "stage_specific_heatmap"
if (!dir.exists(output_dir)) dir.create(output_dir)

# 1. Read per-stage specific gene lists
stages <- c("MII", "1C", "2C-8C")
stage_genes <- list()

cat("=== Reading per-stage specific genes ===\n")
for (stage in stages) {
  gene_file <- file.path(output_dir, paste0(stage, "_specific_genes.csv"))
  if (file.exists(gene_file)) {
    gene_data <- read.csv(gene_file, stringsAsFactors = FALSE)
    if (nrow(gene_data) > 0) {
      # Extract the GeneID column
      stage_genes[[stage]] <- gene_data$GeneID
      cat(stage, ": read", length(stage_genes[[stage]]), "genes\n")
      
      # Show examples and check for version suffixes
      if (length(stage_genes[[stage]]) > 0) {
        cat("  First 3 gene IDs:\n")
        for (i in seq_len(min(3, length(stage_genes[[stage]])))) {
          gene_id <- stage_genes[[stage]][i]
          cat("    ", gene_id)
          
          # Check whether a version suffix is present
          if (grepl("\\.", gene_id)) {
            clean_id <- sub("\\..*", "", gene_id)
            cat(" -> cleaned:", clean_id, " (version suffix removed)")
          }
          cat("\n")
        }
      }
    } else {
      stage_genes[[stage]] <- character(0)
      cat(stage, ": no genes\n")
    }
  } else {
    stage_genes[[stage]] <- character(0)
    cat(stage, ": file not found\n")
  }
}

# 2. Helper: clean Ensembl IDs (strip version suffix)
clean_ensembl_ids <- function(gene_ids) {
  cleaned <- gene_ids
  
  # Strip version suffix (drop everything after the dot)
  cleaned <- sub("\\..*", "", cleaned)
  
  # Keep only valid Ensembl gene ID format
  cleaned <- cleaned[grepl("^ENS[A-Z]*G[0-9]+", cleaned)]
  
  # De-duplicate
  cleaned <- unique(cleaned)
  
  # Drop empty / NA values
  cleaned <- cleaned[cleaned != "" & !is.na(cleaned)]
  
  return(cleaned)
}

# 3. Clean all gene IDs (strip version suffixes)
cat("\n=== Cleaning gene IDs (stripping version suffixes) ===\n")

stage_genes_clean <- list()
for (stage in stages) {
  original_count <- length(stage_genes[[stage]])
  stage_genes_clean[[stage]] <- clean_ensembl_ids(stage_genes[[stage]])
  clean_count <- length(stage_genes_clean[[stage]])
  
  cat(stage, ": from", original_count, "down to", clean_count, "genes")
  if (original_count > clean_count) {
    cat(" (removed", original_count - clean_count, "invalid IDs)")
  }
  cat("\n")
  
  # Show cleaned examples
  if (clean_count > 0) {
    cat("  Cleaned examples: ", paste(head(stage_genes_clean[[stage]], 3), collapse = ", "), "\n")
  }
}

# 4. Prepare and clean the background gene set
background_genes <- rownames(expr_filtered)
cat("\nOriginal background gene set: ", length(background_genes), "genes\n")

background_clean <- clean_ensembl_ids(background_genes)
cat("Cleaned background gene set: ", length(background_clean), "genes\n")

# 5. Test gene conversion (verify cleaning result)
cat("\n=== Testing gene conversion ===\n")

# Collect all genes for testing
all_test_genes <- unique(unlist(stage_genes_clean))
if (length(all_test_genes) > 0) {
  test_gene <- all_test_genes[1]
  cat("Test gene (cleaned):", test_gene, "\n")
  
  tryCatch({
    # Try converting a single gene
    test_result <- bitr(test_gene,
                        fromType = "ENSEMBL",
                        toType = c("ENTREZID", "SYMBOL"),
                        OrgDb = org.Mm.eg.db)
    
    if (nrow(test_result) > 0) {
      cat("Conversion successful!\n")
      cat("  -> ENTREZID:", test_result$ENTREZID[1], "\n")
      cat("  -> SYMBOL:", test_result$SYMBOL[1], "\n")
    } else {
      cat("Conversion failed: no matching gene found\n")
    }
  }, error = function(e) {
    cat("Conversion error:", e$message, "\n")
  })
} else {
  cat("No genes available for testing\n")
}

# 6. Batch convert gene IDs
cat("\n=== Batch converting gene IDs ===\n")

# Convert stage-specific genes
stage_genes_entrez <- list()
stage_genes_symbol <- list()
stage_conversion_tables <- list()

for (stage in stages) {
  if (length(stage_genes_clean[[stage]]) > 0) {
    cat(stage, "stage: converting", length(stage_genes_clean[[stage]]), "genes...")
    
    # tryCatch only returns a value; no outer-scope assignment inside it
    conversion <- tryCatch(
      bitr(stage_genes_clean[[stage]],
           fromType = "ENSEMBL",
           toType = c("ENTREZID", "SYMBOL"),
           OrgDb = org.Mm.eg.db),
      error = function(e) {
        cat(" conversion error:", e$message, "\n")
        NULL
      }
    )
    
    if (!is.null(conversion) && nrow(conversion) > 0) {
      # Extract converted IDs
      stage_genes_entrez[[stage]] <- na.omit(unique(conversion$ENTREZID))
      stage_genes_symbol[[stage]] <- na.omit(unique(conversion$SYMBOL))
      
      # Save the conversion table
      stage_conversion_tables[[stage]] <- conversion
      
      # Write to file
      write.csv(conversion,
                file.path(output_dir, paste0(stage, "_gene_conversion.csv")),
                row.names = FALSE)
      
      cat(" converted", length(stage_genes_entrez[[stage]]), "ENTREZ genes (",
          round(length(stage_genes_entrez[[stage]]) / length(stage_genes_clean[[stage]]) * 100, 1), "%)\n")
    } else {
      stage_genes_entrez[[stage]] <- character(0)
      stage_genes_symbol[[stage]] <- character(0)
      if (!is.null(conversion)) cat(" conversion failed: no matches found\n")
    }
  } else {
    stage_genes_entrez[[stage]] <- character(0)
    stage_genes_symbol[[stage]] <- character(0)
  }
}

# Convert background genes
cat("Background genes: converting", length(background_clean), "genes...")

bg_conversion <- tryCatch(
  bitr(background_clean,
       fromType = "ENSEMBL",
       toType = c("ENTREZID", "SYMBOL"),
       OrgDb = org.Mm.eg.db),
  error = function(e) {
    cat(" conversion error:", e$message, "\n")
    NULL
  }
)

if (!is.null(bg_conversion) && nrow(bg_conversion) > 0) {
  background_entrez <- na.omit(unique(bg_conversion$ENTREZID))
  background_symbol <- na.omit(unique(bg_conversion$SYMBOL))
  
  cat(" converted", length(background_entrez), "ENTREZ genes\n")
  
  # Save the background conversion table
  write.csv(bg_conversion,
            file.path(output_dir, "background_gene_conversion.csv"),
            row.names = FALSE)
} else {
  # Fall back to all mouse ENTREZ genes as the universe
  background_entrez <- keys(org.Mm.eg.db, keytype = "ENTREZID")
  background_symbol <- character(0)
  cat(" using all mouse ENTREZ genes as background:", length(background_entrez), "\n")
}

# 7. Conversion statistics
cat("\n=== Gene conversion statistics ===\n")
for (stage in stages) {
  original <- length(stage_genes[[stage]])
  cleaned <- length(stage_genes_clean[[stage]])
  converted <- length(stage_genes_entrez[[stage]])
  
  if (original > 0) {
    cat(sprintf("%-10s: original: %4d -> cleaned: %4d (%.1f%%) -> converted: %4d (%.1f%%)\n",
                stage, original, cleaned, cleaned / original * 100,
                converted, ifelse(cleaned > 0, converted / cleaned * 100, 0)))
  }
}

# 8. GO enrichment analysis
cat("\n=== Starting GO enrichment analysis ===\n")
library(dplyr)
select <- dplyr::select
go_results <- list()
pvalue_cutoff <- 0.05
qvalue_cutoff <- 0.2
min_gs_size <- 10
max_gs_size <- 500
ontologies <- c("BP", "MF", "CC")  # Biological Process, Molecular Function, Cellular Component

for (stage in stages) {
  if (length(stage_genes_entrez[[stage]]) > 0) {
    cat("\nAnalyzing stage:", stage, "\n")
    cat("Available ENTREZ genes:", length(stage_genes_entrez[[stage]]), "\n")
    cat("Corresponding SYMBOL genes:", length(stage_genes_symbol[[stage]]), "\n")
    
    # Run GO analysis for each ontology
    for (ontology in ontologies) {
      cat("  Analyzing", ontology, "...")
      
      tryCatch({
        # GO enrichment (input ENTREZID, output SYMBOL)
        ego <- enrichGO(
          gene          = stage_genes_entrez[[stage]],
          universe      = background_entrez,
          OrgDb         = org.Mm.eg.db,
          keyType       = "ENTREZID",
          ont           = ontology,
          pvalueCutoff  = pvalue_cutoff,
          pAdjustMethod = "BH",
          qvalueCutoff  = qvalue_cutoff,
          minGSSize     = min_gs_size,
          maxGSSize     = max_gs_size,
          readable      = TRUE,  # key: convert ENTREZID to SYMBOL in output
          pool          = TRUE
        )
        
        if (!is.null(ego) && nrow(ego) > 0) {
          ego_df <- as.data.frame(ego)
          
          if (nrow(ego_df) > 0) {
            # Add stage and ontology columns
            ego_df$Stage <- stage
            ego_df$Ontology <- ontology
            
            # Rename geneID column to Symbol_Genes (explicitly SYMBOL format)
            ego_df <- ego_df %>%
              rename(Symbol_Genes = geneID) %>%
              select(Stage, Ontology, ID, Description,
                     pvalue, p.adjust, qvalue,
                     GeneRatio, BgRatio, Count, Symbol_Genes, everything())
            
            # Add original Ensembl gene information
            if (!is.null(stage_conversion_tables[[stage]])) {
              # Get the conversion table for this stage
              conv_table <- stage_conversion_tables[[stage]]
              
              # Add Ensembl IDs for each GO term
              ego_df$Ensembl_Genes <- sapply(strsplit(ego_df$Symbol_Genes, "/"), function(symbols) {
                # Map SYMBOL back to Ensembl ID
                ensembl_ids <- conv_table$ENSEMBL[conv_table$SYMBOL %in% symbols]
                paste(unique(ensembl_ids), collapse = "/")
              })
            }
            
            go_results[[paste(stage, ontology, sep = "_")]] <- ego_df
            cat(" found", nrow(ego_df), "significant terms\n")
          } else {
            cat(" no significant terms\n")
          }
        } else {
          cat(" no significant terms\n")
        }
      }, error = function(e) {
        cat(" error:", e$message, "\n")
      })
    }
  } else {
    cat("\n", stage, ": no ENTREZ genes available, skipping GO analysis\n", sep = "")
  }
}

# 9. Process and analyze results
if (length(go_results) > 0) {
  cat("\n=== Processing GO results ===\n")
  
  # Merge all results
  all_go_results <- do.call(rbind, go_results)
  rownames(all_go_results) <- NULL
  
  # Compute fold enrichment
  all_go_results <- all_go_results %>%
    mutate(
      GeneRatio_num = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])),
      BgRatio_num = sapply(strsplit(BgRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])),
      Fold_Enrichment = GeneRatio_num / BgRatio_num,
      Percent_Genes = round(Count / as.numeric(sub("/.*", "", BgRatio)) * 100, 2)
    ) %>%
    select(-GeneRatio_num, -BgRatio_num) %>%
    arrange(Stage, Ontology, pvalue)
  
  cat("Total significant GO terms found:", nrow(all_go_results), "\n")
  
  # 10. Save results in various formats
  cat("\n=== Saving result files ===\n")
  
  # 10.1 Main result table (SYMBOL format)
  main_results <- all_go_results %>%
    select(Stage, Ontology, ID, Description,
           pvalue, p.adjust, qvalue, Fold_Enrichment,
           Count, Percent_Genes, Symbol_Genes) %>%
    arrange(Stage, Ontology, pvalue)
  
  write.csv(main_results,
            file.path(output_dir, "GO_results_main_symbol.csv"),
            row.names = FALSE)
  cat("1. Main table (SYMBOL format): GO_results_main_symbol.csv\n")
  
  # 10.2 Full table including Ensembl IDs
  if ("Ensembl_Genes" %in% colnames(all_go_results)) {
    full_results <- all_go_results %>%
      select(Stage, Ontology, ID, Description,
             pvalue, p.adjust, qvalue, Fold_Enrichment,
             Count, Percent_Genes, Symbol_Genes, Ensembl_Genes)
    
    write.csv(full_results,
              file.path(output_dir, "GO_results_full_with_ensembl.csv"),
              row.names = FALSE)
    cat("2. Full table (with Ensembl): GO_results_full_with_ensembl.csv\n")
  }
  
  # 10.3 Save Top 20 results per stage
  for (stage in stages) {
    stage_results <- all_go_results %>%
      filter(Stage == stage)
    
    if (nrow(stage_results) > 0) {
      # Top 20 sorted by p-value
      top_20 <- stage_results %>%
        group_by(Ontology) %>%
        slice_min(pvalue, n = 20) %>%
        ungroup() %>%
        select(Ontology, ID, Description, pvalue, p.adjust,
               Fold_Enrichment, Count, Symbol_Genes) %>%
        arrange(Ontology, pvalue)
      
      write.csv(top_20,
                file.path(output_dir, paste0(stage, "_GO_top20_symbol.csv")),
                row.names = FALSE)
      
      cat("3.", stage, "stage Top 20: ", stage, "_GO_top20_symbol.csv\n", sep = "")
    }
  }
  
  # 10.4 Build gene-to-GO-term relationship table
  cat("\nBuilding gene-to-GO-term relationship table...\n")
  
  gene_go_relations <- data.frame()
  for (i in seq_len(nrow(all_go_results))) {
    row <- all_go_results[i, ]
    symbols <- unlist(strsplit(row$Symbol_Genes, "/"))
    
    for (symbol in symbols) {
      gene_go_relations <- rbind(gene_go_relations, data.frame(
        Stage = row$Stage,
        Ontology = row$Ontology,
        GO_ID = row$ID,
        GO_Description = row$Description,
        Gene_Symbol = symbol,
        pvalue = row$pvalue,
        p.adjust = row$p.adjust,
        Fold_Enrichment = row$Fold_Enrichment,
        stringsAsFactors = FALSE
      ))
    }
  }
  
  if (nrow(gene_go_relations) > 0) {
    # Add Ensembl ID information
    # Merge all conversion tables
    all_conversion <- do.call(rbind, stage_conversion_tables)
    gene_go_relations <- gene_go_relations %>%
      left_join(unique(all_conversion[, c("SYMBOL", "ENSEMBL", "ENTREZID")]),
                by = c("Gene_Symbol" = "SYMBOL"))
    
    write.csv(gene_go_relations,
              file.path(output_dir, "gene_GO_relationships.csv"),
              row.names = FALSE)
    cat("4. Gene-GO term relationship table: gene_GO_relationships.csv\n")
  }
  
  # 10.5 Statistics summary
  go_stats <- all_go_results %>%
    group_by(Stage, Ontology) %>%
    summarise(
      GO_Count = n(),
      Avg_Fold_Enrichment = round(mean(Fold_Enrichment), 2),
      Max_Fold_Enrichment = round(max(Fold_Enrichment), 2),
      Min_pvalue = format(min(pvalue), scientific = TRUE, digits = 3),
      Median_pvalue = format(median(pvalue), scientific = TRUE, digits = 3),
      .groups = 'drop'
    )
  
  write.csv(go_stats,
            file.path(output_dir, "GO_statistics_summary.csv"),
            row.names = FALSE)
  cat("5. Statistics summary: GO_statistics_summary.csv\n")
  
  # 11. Generate analysis report
  sink(file.path(output_dir, "GO_analysis_final_report.txt"))
  cat("=== GO Enrichment Analysis Final Report ===\n\n")
  cat("Analysis date:", date(), "\n\n")
  
  cat("Key processing steps:\n")
  cat("  1. Original Ensembl IDs carry version suffixes (e.g. ENSMUSG00000000001.15)\n")
  cat("  2. Cleaning: strip version suffix (-> ENSMUSG00000000001)\n")
  cat("  3. Conversion: ENSEMBL -> ENTREZID + SYMBOL\n")
  cat("  4. GO analysis: enrichment using ENTREZID\n")
  cat("  5. Output: gene names in SYMBOL format\n\n")
  
  cat("Gene conversion statistics:\n")
  for (stage in stages) {
    original <- length(stage_genes[[stage]])
    cleaned <- length(stage_genes_clean[[stage]])
    converted <- length(stage_genes_entrez[[stage]])
    
    cat(sprintf("  %-10s: original: %4d -> cleaned: %4d (kept %.1f%%) -> converted: %4d (success %.1f%%)\n",
                stage, original, cleaned,
                ifelse(original > 0, cleaned / original * 100, 0),
                converted, ifelse(cleaned > 0, converted / cleaned * 100, 0)))
  }
  
  cat("\nGO enrichment overview:\n")
  print(go_stats)
  
  cat("\nMost significant GO terms (Top 1 per ontology per stage):\n")
  for (stage in stages) {
    stage_top <- all_go_results %>%
      filter(Stage == stage) %>%
      group_by(Ontology) %>%
      slice_min(pvalue, n = 1) %>%
      ungroup()
    
    if (nrow(stage_top) > 0) {
      cat("\n", stage, "stage:\n")
      for (i in seq_len(nrow(stage_top))) {
        cat("  ", stage_top$Ontology[i], ": ", stage_top$Description[i],
            "\n     p=", format(stage_top$pvalue[i], scientific = TRUE, digits = 3),
            ", Fold=", round(stage_top$Fold_Enrichment[i], 1),
            ", genes=", stage_top$Count[i], "\n", sep = "")
      }
    }
  }
  
  cat("\nOutput file guide:\n")
  cat("  1. GO_results_main_symbol.csv - main table (recommended)\n")
  cat("  2. gene_GO_relationships.csv - gene-to-GO-term mapping\n")
  cat("  3. [stage]_GO_top20_symbol.csv - Top 20 terms per stage\n")
  cat("  4. GO_statistics_summary.csv - statistics summary\n")
  cat("  5. [stage]_gene_conversion.csv - per-stage conversion tables\n")
  cat("  6. background_gene_conversion.csv - background conversion table\n")
  
  sink()
  
  cat("\n=== GO analysis complete! ===\n")
  cat("\nMain result files:\n")
  cat("  1. GO_results_main_symbol.csv (gene names in SYMBOL format)\n")
  cat("  2. gene_GO_relationships.csv (detailed gene-GO relationships)\n")
  cat("  3. Per-stage Top 20 result files\n")
  cat("\nAll files saved to: ", output_dir, "\n", sep = "")
  
} else {
  cat("\nWarning: no significant GO enrichment results found\n")
  
  cat("\nDebugging suggestions:\n")
  cat("1. Verify that gene cleaning ran correctly\n")
  cat("2. Inspect per-stage conversion tables ([stage]_gene_conversion.csv)\n")
  cat("3. Try relaxing the thresholds:\n")
  cat("   pvalue_cutoff <- 0.1\n")
  cat("   qvalue_cutoff <- 0.3\n")
  cat("   min_gs_size <- 5\n")
  cat("4. Test gene conversion directly:\n")
  cat("   bitr(c('ENSMUSG00000000001'), fromType='ENSEMBL', toType=c('ENTREZID','SYMBOL'), OrgDb=org.Mm.eg.db)\n")
}

