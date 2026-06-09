# ============================================================
# RNA-seq Differential Expression & Biomarker Analysis
# LC vs COPD vs PF ！ Plasma/BAL cfRNA
# ============================================================

cat(">> Step 1: Loading libraries and preparing output directories...\n")

cran_pkgs <- c("ggplot2", "pheatmap", "pROC", "dplyr",
               "VennDiagram", "ggpubr", "RColorBrewer", "grid")
bioc_pkgs <- c("limma", "edgeR", "org.Hs.eg.db", "AnnotationDbi", "clusterProfiler")

new_cran <- cran_pkgs[!(cran_pkgs %in% rownames(installed.packages()))]
if (length(new_cran) > 0) install.packages(new_cran)

new_bioc <- bioc_pkgs[!(bioc_pkgs %in% rownames(installed.packages()))]
if (length(new_bioc) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(new_bioc, update = FALSE, ask = FALSE)
}

suppressPackageStartupMessages({
  library(limma); library(edgeR); library(ggplot2); library(pheatmap)
  library(pROC); library(dplyr); library(org.Hs.eg.db); library(AnnotationDbi)
  library(VennDiagram); library(ggpubr); library(RColorBrewer); library(grid); library(clusterProfiler)
})

data_file  <- "data/BALF_cfRNA_counts.csv"
output_dir <- "results/tables"
figure_dir <- "results/figures"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
if (!dir.exists(figure_dir)) dir.create(figure_dir, recursive = TRUE)

# ============================================================
# Step 2: Read count matrix and build sample metadata
# ============================================================
cat(">> Step 2: Reading count matrix and building sample metadata...\n")

if (!file.exists(data_file)) stop(sprintf("Input file not found: '%s'.", data_file))

mycounts <- as.matrix(read.csv(data_file, row.names = 1, check.names = FALSE))


# ============================================================
# Step 3: Reorder samples (COPD | PF | LC)
# ============================================================
cat(">> Step 3: Reordering samples...\n")

sample_names  <- colnames(mycounts)
copd_samples  <- sample_names[grepl("COPD", sample_names, ignore.case = TRUE)]
pf_samples    <- sample_names[grepl("PF",   sample_names, ignore.case = TRUE)]
lc_samples    <- sample_names[grepl("LC",   sample_names, ignore.case = TRUE)]
mycounts      <- mycounts[, c(copd_samples, pf_samples, lc_samples)]

# ============================================================
# Step 4: Clean Ensembl IDs and map to gene symbols
# ============================================================
cat(">> Step 4: Cleaning Ensembl IDs and mapping to gene symbols...\n")

clean_ensembl_ids <- function(ids) {
  ids <- gsub("\\.\\d+", "", ids)
  ids <- gsub(".*\\|", "", ids)
  ids <- gsub("^.*:", "", ids)
  return(ids)
}

original_ids <- rownames(mycounts)
cleaned_ids  <- clean_ensembl_ids(original_ids)

if (any(duplicated(cleaned_ids))) {
  row_means <- rowMeans(mycounts)
  temp_df   <- data.frame(original_id = original_ids,cleaned_id  = cleaned_ids,
                          mean_expr   = row_means)
  temp_df   <- temp_df %>%
    group_by(cleaned_id) %>%
    slice_max(order_by = mean_expr, n = 1) %>%
    ungroup()
  mycounts    <- mycounts[temp_df$original_id, ]
  cleaned_ids <- temp_df$cleaned_id
}
rownames(mycounts) <- cleaned_ids

id_mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = cleaned_ids,
  columns = c("ENSEMBL", "SYMBOL"),
  keytype = "ENSEMBL"
)
id_mapping     <- id_mapping[!is.na(id_mapping$SYMBOL), ]
id_mapping     <- id_mapping[!duplicated(id_mapping$ENSEMBL), ]
id_mapping     <- id_mapping[!duplicated(id_mapping$SYMBOL), ]
matched_ensembl <- intersect(rownames(mycounts), id_mapping$ENSEMBL)
mycounts        <- mycounts[matched_ensembl, ]
symbol_map      <- setNames(id_mapping$SYMBOL, id_mapping$ENSEMBL)
rownames(mycounts) <- symbol_map[rownames(mycounts)]

# ============================================================
# Step 5: Build sample info and filter low-expressed genes
# ============================================================
cat(">> Step 5: Building sample info and filtering genes...\n")

n_copd <- length(copd_samples)
n_pf   <- length(pf_samples)
n_lc   <- length(lc_samples)

sample_info <- data.frame(
  sample_id = colnames(mycounts),
  disease   = factor(c(rep("COPD", n_copd), rep("PF", n_pf), rep("LC", n_lc)),levels = c("COPD", "PF", "LC")),
  is_LC     = as.factor(c(rep(0, n_copd + n_pf), rep(1, n_lc))),
  row.names = colnames(mycounts)
)

cpm_matrix       <- cpm(mycounts)
keep_genes       <- rowMeans(cpm_matrix >= 0.5) >= 0.75
mycounts_filtered <- mycounts[keep_genes, ]

# ============================================================
# Step 6: Differential expression analysis (limma-voom)
# ============================================================
cat(">> Step 6: Running differential expression analysis...\n")

dge    <- DGEList(counts = mycounts_filtered, samples = sample_info,
                  group  = sample_info$disease)
dge    <- calcNormFactors(dge, method = "TMM")
logCPM <- cpm(dge, log = TRUE, prior.count = 1)

design<- model.matrix(~0 + disease, data = sample_info)
colnames(design) <- levels(sample_info$disease)
v<- voom(dge, design, plot = FALSE)
fit             <- lmFit(v, design)
contrast_matrix <- makeContrasts(LC_vs_COPD = LC - COPD,
                                 LC_vs_PF   = LC - PF,
                                 levels     = design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# ============================================================
# Step 7: Identify LC-specific genes
# ============================================================
cat(">> Step 7: Identifying LC-specific genes...\n")

pval_cutoff <- 0.05
logFC_cutoff <- 1

res_LC_vs_COPD <- topTable(fit2, coef = "LC_vs_COPD", number = Inf, adjust.method = "none")
res_LC_vs_PF   <- topTable(fit2, coef = "LC_vs_PF",   number = Inf, adjust.method = "none")

LC_up_vs_COPD   <- rownames(res_LC_vs_COPD)[res_LC_vs_COPD$P.Value < pval_cutoff & res_LC_vs_COPD$logFC >  logFC_cutoff]
LC_up_vs_PF     <- rownames(res_LC_vs_PF  )[res_LC_vs_PF$P.Value   < pval_cutoff & res_LC_vs_PF$logFC   >  logFC_cutoff]
LC_down_vs_COPD <- rownames(res_LC_vs_COPD)[res_LC_vs_COPD$P.Value < pval_cutoff & res_LC_vs_COPD$logFC < -logFC_cutoff]
LC_down_vs_PF   <- rownames(res_LC_vs_PF  )[res_LC_vs_PF$P.Value   < pval_cutoff & res_LC_vs_PF$logFC   < -logFC_cutoff]

LC_specific_up   <- intersect(LC_up_vs_COPD,   LC_up_vs_PF)
LC_specific_down <- intersect(LC_down_vs_COPD, LC_down_vs_PF)
LC_specific_all  <- c(LC_specific_up, LC_specific_down)

cat(">> LC-specific upregulated genes  :", length(LC_specific_up),   "\n")
cat(">> LC-specific downregulated genes:", length(LC_specific_down), "\n")
cat(">> LC-specific genes total        :", length(LC_specific_all),  "\n")

# ============================================================
# Step 8: Compute per-gene AUC
# ============================================================
cat(">> Step 8: Computing per-gene AUC values...\n")

calculate_gene_auc <- function(gene, expr_matrix, group_vector) {
  roc_obj   <- roc(response  = group_vector,
                   predictor = as.numeric(expr_matrix[gene, ]),
                   quiet     = TRUE)
  auc_value <- as.numeric(auc(roc_obj))
  if (auc_value < 0.5) auc_value <- 1 - auc_value
  return(auc_value)
}

group_binary <- as.numeric(as.character(sample_info$is_LC))

auc_results <- data.frame(
  Gene      = LC_specific_all,
  AUC       = sapply(LC_specific_all,function(g) calculate_gene_auc(g, logCPM, group_binary)),
  Direction = c(rep("Up", length(LC_specific_up)),
                rep("Down", length(LC_specific_down))),
  stringsAsFactors = FALSE
)

auc_results$logFC_vs_COPD <- res_LC_vs_COPD[auc_results$Gene, "logFC"]
auc_results$logFC_vs_PF   <- res_LC_vs_PF  [auc_results$Gene, "logFC"]
auc_results$Pval_vs_COPD  <- res_LC_vs_COPD[auc_results$Gene, "P.Value"]
auc_results$Pval_vs_PF    <- res_LC_vs_PF  [auc_results$Gene, "P.Value"]
auc_results$Mean_logFC    <- (auc_results$logFC_vs_COPD + auc_results$logFC_vs_PF) / 2

auc_results  <- auc_results[order(-auc_results$AUC), ]
rownames(auc_results) <- NULL
cat(">> AUC computation complete:", nrow(auc_results), "genes.\n")

# ============================================================
# Step 9: Select Top genes by AUC
# ============================================================
cat(">> Step 9: Selecting top genes by AUC...\n")

auc_up   <- subset(auc_results, Direction == "Up")
auc_down <- subset(auc_results, Direction == "Down")

get_top <- function(df, n = 10) {
  if (nrow(df) == 0) return(NULL)
  for (cutoff in c(0.9, 0.85)) {
    top <- subset(df, AUC >= cutoff)
    if (nrow(top) >= n) return(head(top, n))
  }
  head(df, min(n, nrow(df)))
}

top10_up   <- get_top(auc_up,   10)
top10_down <- get_top(auc_down, 10)
top5_up    <- get_top(auc_up,    5)
top5_down  <- get_top(auc_down,  5)
top10_genes_heatmap <- c(top5_up$Gene, top5_down$Gene)

cat(">> ROC Top 10 Up  :", paste(top10_up$Gene,   collapse = ", "), "\n")
cat(">> ROC Top 10 Down:", paste(top10_down$Gene, collapse = ", "), "\n")
cat(">> Heatmap Top 5 Up  :", paste(top5_up$Gene,   collapse = ", "), "\n")
cat(">> Heatmap Top 5 Down:", paste(top5_down$Gene, collapse = ", "), "\n")

# ============================================================
# Step 10: ROC curve ！ Top 3 upregulated genes
# ============================================================
cat(">> Step 10: Plotting ROC curves for top 3 upregulated genes...\n")

if (length(top10_up$Gene) >= 3) {
  top3_genes  <- head(top10_up$Gene, 3)
  gene_colors <- setNames(c("#E64B35", "#4DBBD5", "#00A087"), top3_genes)
  
  roc_list      <- list()
  legend_labels <- character()
  
  for (gene in top3_genes) {
    res_roc <- roc(sample_info$is_LC, logCPM[gene, ], quiet = TRUE)
    res_ci  <- ci.auc(res_roc, conf.level = 0.95)
    roc_list[[gene]] <- res_roc
    legend_labels    <- c(legend_labels,paste0(gene, " (AUC = ", sprintf("%.2f", res_ci[2]),
                                               " [", sprintf("%.2f", res_ci[1]),
                                               "-", sprintf("%.2f", res_ci[3]), "])"))
  }
  
  p_roc <- ggroc(roc_list, legacy.axes = TRUE, size = 1.0) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                color = "grey60", linewidth = 0.6) +
    scale_color_manual(values = gene_colors, labels = legend_labels) +
    labs(x = "False positive rate", y = "True positive rate") +
    theme_bw() +
    theme(
      panel.grid     = element_blank(),
      panel.border   = element_rect(color = "black", fill = NA, size = 1),
      axis.title     = element_text(size = 12),
      axis.text      = element_text(size = 10),
      legend.position = c(0.62, 0.18),
      legend.title   = element_blank(),
      legend.text    = element_text(size = 9),
      plot.margin    = margin(10, 10, 10, 10)
    )
  
  ggsave(file.path(figure_dir, "ROC_Top3_Up_AUC.pdf"), p_roc, width = 5, height = 5)
  ggsave(file.path(figure_dir, "ROC_Top3_Up_AUC.png"), p_roc, width = 5, height = 5, dpi = 300)
  cat(">> Saved: ROC_Top3_Up_AUC.{pdf/png}\n")
}

# ============================================================
# Step 11: Heatmap ！ Top 5 Up + Top 5 Down AUC genes
# ============================================================
cat(">> Step 11: Plotting heatmap for top 10 AUC genes...\n")

if (length(top10_genes_heatmap) > 0) {
  plot_matrix <- logCPM[top10_genes_heatmap, , drop = FALSE]
  plot_matrix <- t(scale(t(plot_matrix)))
  
  annotation_col <- data.frame(Group = sample_info$disease,
                               row.names = colnames(plot_matrix))
  annotation_row <- data.frame(
    Direction = c(rep("Up", length(top5_up$Gene)),
                  rep("Down", length(top5_down$Gene))),
    row.names = top10_genes_heatmap
  )
  ann_colors <- list(
    Group     = c("LC" = "#E64B35", "COPD" = "#4DBBD5", "PF" = "#00A087"),
    Direction = c("Up" = "#E64B35", "Down" = "#3C5488")
  )
  
  p_heatmap <- pheatmap(
    plot_matrix,
    annotation_col      = annotation_col,
    annotation_row      = annotation_row,
    annotation_colors   = ann_colors,
    show_colnames       = FALSE,
    show_rownames       = TRUE,
    cluster_cols        = TRUE,
    cluster_rows        = FALSE,
    annotation_names_col = FALSE,
    annotation_names_row = FALSE,
    main= "Top 5 Up & Top 5 Down AUC Genes (LC vs Others)",
    color               = colorRampPalette(c("#3C5488", "white", "#E64B35"))(100),
    border_color        = NA,
    fontsize_row        = 11,
    treeheight_col      = 25,
    silent              = TRUE
  )
  
  for (ext in c("pdf", "png")) {
    out_file <- file.path(figure_dir, paste0("Heatmap_Top10_AUC_Genes.", ext))
    if (ext == "pdf") pdf(out_file, width = 8, height = 5)
    else              png(out_file, width = 8, height = 5, units = "in", res = 300)
    grid::grid.newpage(); grid::grid.draw(p_heatmap$gtable)
    dev.off()
  }
  cat(">> Saved: Heatmap_Top10_AUC_Genes.{pdf/png}\n")
}

# ============================================================
# Step 12: Volcano plots ！ LC vs COPD and LC vs PF
# ============================================================
cat(">> Step 12: Plotting volcano plots...\n")

plot_volcano <- function(res_df, title_text, pCutoff = 0.05, fcCutoff = 1) {
  df <- data.frame(gene   = rownames(res_df),
                   logFC  = res_df$logFC,
                   pvalue = res_df$P.Value,
                   stringsAsFactors = FALSE)
  df$neg_log10P <- -log10(df$pvalue)
  df$group      <- "NS"
  df$group[df$pvalue < pCutoff & df$logFC >  fcCutoff] <- "Up"
  df$group[df$pvalue < pCutoff & df$logFC < -fcCutoff] <- "Down"
  df$group <- factor(df$group, levels = c("Down", "NS", "Up"))
  
  n_up   <- sum(df$group == "Up")
  n_down <- sum(df$group == "Down")
  n_ns   <- sum(df$group == "NS")
  
  sig  <- df[df$group != "NS", ]
  x_max <- if (nrow(sig) > 0) max(abs(sig$logFC)) * 1.15 else max(abs(df$logFC)) * 1.1
  
  ggplot(df, aes(x = logFC, y = neg_log10P, color = group)) +
    geom_point(size = 2.5, alpha = 0.75) +
    scale_color_manual(
      values = c("Down" = "#3C5488", "NS" = "grey75", "Up" = "#E64B35"),
      labels = c(paste0("Down (", n_down, ")"),
                 paste0("NS (", n_ns, ")"),
                 paste0("Up (", n_up, ")")),
      guide  = guide_legend(override.aes = list(size = 4, alpha = 1))
    ) +
    geom_vline(xintercept = c(-fcCutoff, fcCutoff),
               linetype = "dashed", color = "grey40", size = 0.5) +
    geom_hline(yintercept = -log10(pCutoff),
               linetype = "dashed", color = "grey40", size = 0.5) +
    coord_cartesian(xlim = c(-x_max, x_max)) +
    labs(title = title_text,
         x     = expression(log[2] ~ Fold ~ Change),
         y     = expression(-log[10] ~ P ~ value),
         color = NULL) +
    theme_bw() +
    theme(
      panel.grid   = element_blank(),
      panel.border = element_rect(color = "black", size = 1),
      plot.title   = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title   = element_text(size = 12),
      axis.text    = element_text(size = 10),
      legend.position   = c(0.15, 0.88),
      legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
      legend.text       = element_text(size = 10),
      legend.key        = element_rect(fill = "white")
    )
}

p_volc1 <- plot_volcano(res_LC_vs_COPD, "LC vs COPD")
ggsave(file.path(figure_dir, "Volcano_LC_vs_COPD.pdf"), p_volc1, width = 6, height = 5)
ggsave(file.path(figure_dir, "Volcano_LC_vs_COPD.png"), p_volc1, width = 6, height = 5, dpi = 300)

p_volc2 <- plot_volcano(res_LC_vs_PF, "LC vs PF")
ggsave(file.path(figure_dir, "Volcano_LC_vs_PF.pdf"), p_volc2, width = 6, height = 5)
ggsave(file.path(figure_dir, "Volcano_LC_vs_PF.png"), p_volc2, width = 6, height = 5, dpi = 300)
cat(">> Saved: Volcano_LC_vs_COPD.{pdf/png} & Volcano_LC_vs_PF.{pdf/png}\n")

# ============================================================
# Step 13: Venn diagrams ！ LC-specific up- and downregulated genes
# ============================================================
cat(">> Step 13: Plotting Venn diagrams...\n")

draw_venn <- function(set1, set2, labels, colors, fills, title, out_stem) {
  vp <- venn.diagram(
    x        = setNames(list(set1, set2), labels),
    filename = NULL,
    scaled   = FALSE, euler.d = FALSE,
    col      = colors,  fill    = fills,
    cex      = 1.8, fontface = "bold",
    cat.cex  = 1.2, cat.fontface = "bold",
    cat.col  = colors, cat.pos = c(-20, 20), cat.dist = c(0.05, 0.05),
    main     = title, main.cex = 1.4, main.fontface = "bold",
    margin   = 0.1
  )
  for (ext in c("pdf", "png")) {
    out <- file.path(figure_dir, paste0(out_stem, ".", ext))
    if (ext == "pdf") pdf(out, width = 6, height = 6)
    else              png(out, width = 6, height = 6, units = "in", res = 300)
    grid.draw(vp); dev.off()
  }
  invisible(vp)
}

vp_up <- draw_venn(
  LC_up_vs_COPD, LC_up_vs_PF,
  labels   = c("Up in LC vs COPD", "Up in LC vs PF"),
  colors   = c("#E64B35", "#F39B7F"),
  fills    = c("#E64B3580", "#F39B7F80"),
  title    = "LC-Specific Upregulated Genes",
  out_stem = "Venn_LC_Specific_Up"
)

vp_down <- draw_venn(
  LC_down_vs_COPD, LC_down_vs_PF,
  labels   = c("Down in LC vs COPD", "Down in LC vs PF"),
  colors   = c("#3C5488", "#8491B4"),
  fills    = c("#3C548880", "#8491B480"),
  title    = "LC-Specific Downregulated Genes",
  out_stem = "Venn_LC_Specific_Down"
)

# Combined side-by-side
pdf(file.path(figure_dir, "Venn_LC_Specific_Combined.pdf"), width = 12, height = 6)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2)))
pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1)); grid.draw(vp_up);   popViewport()
pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2)); grid.draw(vp_down); popViewport()
dev.off()
cat(">> Saved: Venn_LC_Specific_{Up/Down/Combined}.{pdf/png}\n")

# ============================================================
# Step 14: Boxplots ！ Top 5 upregulated genes across groups
# ============================================================
cat(">> Step 14: Plotting expression boxplots for top 5 upregulated genes...\n")

comparisons_list <- list(c("LC", "COPD"), c("LC", "PF"), c("COPD", "PF"))

for (gene in top5_up$Gene) {
  expr_values <- logCPM[gene, ]
  plot_df     <- data.frame(
    Expression = as.numeric(expr_values),
    Group      = factor(sample_info[names(expr_values), "disease"],
                        levels = c("LC", "COPD", "PF"))
  )
  
  p_box <- ggplot(plot_df, aes(x = Group, y = Expression, fill = Group)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.7,color = "black", linewidth = 0.6) +
    geom_jitter(width = 0.15, size = 1.8, alpha = 0.6, color = "black") +
    scale_fill_manual(values = c("LC" = "#E64B35", "COPD" = "#4DBBD5", "PF" = "#00A087")) +
    stat_compare_means(comparisons = comparisons_list, method = "wilcox.test",
                       label = "p.signif", size = 4.5, tip.length = 0.02) +
    labs(title = paste0(gene, " Expression Across Groups"),
         x = NULL, y = expression(log[2] ~ CPM)) +
    theme_bw() +
    theme(
      panel.grid    = element_blank(),
      panel.border  = element_rect(color = "black", size = 1),
      plot.title    = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title.y  = element_text(size = 12),
      axis.text     = element_text(size = 11),
      legend.position = "none"
    )
  
  ggsave(file.path(figure_dir, paste0("Boxplot_", gene, "_expression.pdf")),
         p_box, width = 4, height = 5)
  ggsave(file.path(figure_dir, paste0("Boxplot_", gene, "_expression.png")),
         p_box, width = 4, height = 5, dpi = 300)
  cat(">> Saved: Boxplot_", gene, "_expression.{pdf/png}\n", sep = "")
}
cat(">> Step 14 complete: all boxplots saved.\n")

# ============================================================
# Step 15: Bootstrap resampling + LOOCV for KNSTRN
# ============================================================
cat(">> Step 15: Bootstrap resampling and LOOCV for KNSTRN...\n")

gene_target <- "KNSTRN"

ana_df <- data.frame(
  Expression = as.numeric(logCPM[gene_target, ]),
  Label      = as.factor(ifelse(sample_info[colnames(logCPM), "disease"] == "LC", 1, 0))
)
cat(">> Sample counts: LC =", sum(ana_df$Label == 1),
    ", non-LC =", sum(ana_df$Label == 0), "\n")

# --- Part A: Bootstrap (1000 iterations) ---
set.seed(42)
n_boot    <- 1000
boot_aucs <- vapply(seq_len(n_boot), function(i) {
  idx  <- sample(nrow(ana_df), replace = TRUE)
  bdat <- ana_df[idx, ]
  if (length(unique(bdat$Label)) < 2) return(NA_real_)
  fit  <- glm(Label ~ Expression, data = bdat, family = binomial)
  auc(roc(bdat$Label, predict(fit, bdat, type = "response"), quiet = TRUE))
}, numeric(1))
boot_aucs <- boot_aucs[!is.na(boot_aucs)]

boot_mean <- mean(boot_aucs)
boot_ci   <- quantile(boot_aucs, probs = c(0.025, 0.975))
cat(">> Bootstrap AUC:", round(boot_mean, 4),
    " 95% CI [", round(boot_ci[1], 4), ",", round(boot_ci[2], 4), "]\n")

p_boot <- ggplot(data.frame(AUC = boot_aucs), aes(x = AUC)) +
  geom_histogram(bins = 50, fill = "#E64B35", color = "white", alpha = 0.85) +
  geom_vline(xintercept = boot_mean, linetype = "dashed", color = "black",    size = 0.8) +
  geom_vline(xintercept = boot_ci,   linetype = "dotted", color = "#3C5488",  size = 0.7) +
  annotate("text", x = boot_mean - 0.02, y = Inf, vjust = 2, hjust = 1,
           label    = paste0("Mean AUC = ", round(boot_mean, 3),
                             "\n95% CI [", round(boot_ci[1], 3),
                             ", ", round(boot_ci[2], 3), "]"),
           size = 4, fontface = "bold") +
  labs(title = paste0("Bootstrap AUC Distribution ！ ", gene_target,
                      " (n = ", n_boot, ")"),
       x = "AUC", y = "Frequency") +
  theme_bw() +
  theme(panel.grid  = element_blank(),
        panel.border = element_rect(color = "black", size = 1),
        plot.title  = element_text(hjust = 0.5, size = 13, face = "bold"),
        axis.title  = element_text(size = 12), axis.text = element_text(size = 10))

ggsave(file.path(figure_dir, "Bootstrap_AUC_KNSTRN.pdf"), p_boot, width = 6, height = 4.5)
ggsave(file.path(figure_dir, "Bootstrap_AUC_KNSTRN.png"), p_boot, width = 6, height = 4.5, dpi = 300)
cat(">> Saved: Bootstrap_AUC_KNSTRN.{pdf/png}\n")

# --- Part B: LOOCV ---
n_samples   <- nrow(ana_df)
loocv_probs <- loocv_labels <- numeric(n_samples)

for (i in seq_len(n_samples)) {
  train <- ana_df[-i, ]; test <- ana_df[i, , drop = FALSE]
  if (length(unique(train$Label)) < 2) { loocv_probs[i] <- NA; next }
  fit             <- glm(Label ~ Expression, data = train, family = binomial)
  loocv_probs[i]  <- predict(fit, test, type = "response")
  loocv_labels[i] <- as.numeric(as.character(test$Label))
}

valid_idx        <- !is.na(loocv_probs)
roc_loocv        <- roc(loocv_labels[valid_idx], loocv_probs[valid_idx], quiet = TRUE)
auc_loocv        <- auc(roc_loocv)
ci_loocv         <- ci.auc(roc_loocv)
cat(">> LOOCV AUC:", round(auc_loocv, 4),
    " 95% CI [", round(ci_loocv[1], 4), ",", round(ci_loocv[3], 4), "]\n")

p_loocv <- ggroc(roc_loocv, color = "#E64B35", linewidth = 1.2, legacy.axes = TRUE) +
  geom_segment(aes(x = 0, xend = 1, y = 0, yend = 1),
               linetype = "dashed", color = "grey50", size = 0.6) +
  annotate("text", x = 0.55, y = 0.15,
           label    = paste0("LOOCV AUC = ", round(auc_loocv, 3),
                             "\n95% CI [", round(ci_loocv[1], 3),
                             ", ", round(ci_loocv[3], 3), "]"),
           size = 4.5, color = "#E64B35", fontface = "bold") +
  labs(title = paste0("LOOCV ROC Curve ！ ", gene_target),
       x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)") +
  coord_equal() +
  theme_bw() +
  theme(panel.grid  = element_blank(),
        panel.border = element_rect(color = "black", size = 1),
        plot.title  = element_text(hjust = 0.5, size = 13, face = "bold"),
        axis.title  = element_text(size = 12), axis.text = element_text(size = 10))

ggsave(file.path(figure_dir, "LOOCV_ROC_KNSTRN.pdf"), p_loocv, width = 5.5, height = 5)
ggsave(file.path(figure_dir, "LOOCV_ROC_KNSTRN.png"), p_loocv, width = 5.5, height = 5, dpi = 300)
cat(">> Saved: LOOCV_ROC_KNSTRN.{pdf/png}\n")

# --- Part C: Summary table ---
fit_full  <- glm(Label ~ Expression, data = ana_df, family = binomial)
auc_full  <- auc(roc(ana_df$Label, predict(fit_full, ana_df, type = "response"), quiet = TRUE))

summary_table <- data.frame(
  Method    = c("Full Data (Original)", "Bootstrap (1000x)", "LOOCV"),
  AUC       = round(c(auc_full, boot_mean, auc_loocv), 4),
  CI_Lower  = c(NA, round(boot_ci[1],   4), round(ci_loocv[1], 4)),
  CI_Upper  = c(NA, round(boot_ci[2],   4), round(ci_loocv[3], 4))
)

cat("\n>> KNSTRN Diagnostic Performance Summary:\n")
print(summary_table, row.names = FALSE)

write.csv(summary_table, file.path(output_dir, "KNSTRN_Bootstrap_LOOCV_Summary.csv"),
          row.names = FALSE)
cat(">> Saved: KNSTRN_Bootstrap_LOOCV_Summary.csv\n")
cat(">> Step 15 complete: Bootstrap + LOOCV analysis finished.\n")

warnings()
# ============================================================
# Step 16: LC-specific DEG heatmap + GO enrichment analysis
# ============================================================
cat(">> Step 16: LC-specific DEG heatmap & GO enrichment analysis...\n")

cat(">> LC-specific upregulated genes  :", length(LC_specific_up),   "\n")
cat(">> LC-specific downregulated genes:", length(LC_specific_down), "\n")
cat(">> LC-specific genes total        :", length(LC_specific_all),  "\n")

# ------------------------------------------------------------
# Part A: Heatmap (all upregulated + top 60 downregulated, no clustering)
# ------------------------------------------------------------
group_levels        <- c("LC", "COPD", "PF")
sample_info$disease <- factor(sample_info$disease, levels = group_levels)
ordered_samples     <- rownames(sample_info)[order(sample_info$disease)]

up_valid   <- LC_specific_up[LC_specific_up     %in% rownames(logCPM)]
down_valid <- LC_specific_down[LC_specific_down %in% rownames(logCPM)]
cat(">> Valid upregulated genes (in logCPM)  :", length(up_valid),   "\n")
cat(">> Valid downregulated genes (in logCPM):", length(down_valid), "\n")

# Downregulated: keep only top 60 by the more significant P.Value across both contrasts
if (length(down_valid) > 60) {
  down_min_pval        <- pmin(res_LC_vs_COPD[down_valid, "P.Value"],
                               res_LC_vs_PF[down_valid,   "P.Value"], na.rm = TRUE)
  names(down_min_pval) <- down_valid
  down_top60           <- names(sort(down_min_pval))[1:60]
  cat(">> Too many downregulated genes (", length(down_valid),
      "); selecting top 60 most significant for the heatmap.\n")
} else {
  down_top60 <- down_valid
  cat(">> Downregulated genes <= 60; including all in the heatmap.\n")
}

gene_order <- c(up_valid, down_top60)
cat(">> Heatmap genes total:", length(gene_order),
    " (Up:", length(up_valid), ", Down_top60:", length(down_top60), ")\n")

# Row-wise z-score with extreme-value clipping to [-3, 3]
heatmap_scaled <- t(scale(t(logCPM[gene_order, ordered_samples])))
heatmap_scaled[heatmap_scaled >  3] <-  3
heatmap_scaled[heatmap_scaled < -3] <- -3

col_anno <- data.frame(Disease   = sample_info[ordered_samples, "disease"],
                       row.names = ordered_samples)
row_anno <- data.frame(
  Direction = factor(c(rep("Up", length(up_valid)), rep("Down", length(down_top60))),
                     levels = c("Up", "Down")),
  row.names = gene_order
)
ann_colors <- list(
  Disease   = c("LC" = "#E64B35", "COPD" = "#4DBBD5", "PF" = "#00A087"),
  Direction = c("Up" = "#D73027", "Down" = "#4575B4")
)
heatmap_colors <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)

group_counts  <- table(sample_info[ordered_samples, "disease"])[group_levels]
gaps_col_pos  <- cumsum(group_counts)[1:(length(group_levels) - 1)]
show_rownames <- length(gene_order) <= 100
heat_height   <- max(8, length(gene_order) * 0.15 + 3)

heatmap_args <- list(
  mat               = heatmap_scaled,
  cluster_rows      = FALSE,
  cluster_cols      = FALSE,
  show_rownames     = show_rownames,
  show_colnames     = FALSE,
  annotation_col    = col_anno,
  annotation_row    = row_anno,
  annotation_colors = ann_colors,
  color             = heatmap_colors,
  border_color      = NA,
  gaps_col          = gaps_col_pos,
  gaps_row          = length(up_valid),
  fontsize_row      = 5.5,
  fontsize_col      = 6,
  main              = paste0("LC-Specific DEGs Heatmap (Up: ", length(up_valid),
                             ", Down Top60: ", length(down_top60), ")")
)

# Save PDF
do.call(pheatmap, c(heatmap_args,
                    filename = file.path(figure_dir, "LC_Specific_DEGs_Heatmap.pdf"),
                    width    = 10, height = heat_height))

# Save PNG
png(file.path(figure_dir, "LC_Specific_DEGs_Heatmap.png"),
    width = 10, height = heat_height, units = "in", res = 300)
do.call(pheatmap, heatmap_args)
dev.off()
cat(">> Saved: LC_Specific_DEGs_Heatmap.{pdf/png}\n")

# ------------------------------------------------------------
# Part B: GO enrichment ！ LC upregulated genes (BP + CC + MF)
# ------------------------------------------------------------
cat(">> GO analysis: LC upregulated genes...\n")

up_entrez <- bitr(up_valid, fromType = "SYMBOL", toType = "ENTREZID",
                  OrgDb = org.Hs.eg.db)
cat(">> Upregulated Symbol->Entrez conversion:", nrow(up_entrez), "/", length(up_valid), "\n")

go_up <- enrichGO(
  gene          = up_entrez$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  ont           = "ALL",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

n_sig_up <- nrow(go_up@result[go_up@result$p.adjust < 0.05, ])
cat(">> Upregulated GO enriched terms:", n_sig_up, "\n")
write.csv(as.data.frame(go_up),
          file.path(output_dir, "GO_LC_Upregulated_All.csv"), row.names = FALSE)

if (n_sig_up > 0) {
  go_up_df <- as.data.frame(go_up)
  
  # Top 10 terms per ontology
  go_up_top <- do.call(rbind, lapply(c("BP", "CC", "MF"), function(ont) {
    sub_df <- go_up_df[go_up_df$ONTOLOGY == ont, ]
    head(sub_df[order(sub_df$p.adjust), ], 10)
  }))
  
  go_up_top$Description_short <- ifelse(
    nchar(go_up_top$Description) > 55,
    paste0(substr(go_up_top$Description, 1, 52), "..."),
    go_up_top$Description
  )
  go_up_top$ONTOLOGY <- factor(go_up_top$ONTOLOGY, levels = c("BP", "CC", "MF"))
  go_up_top          <- go_up_top[order(go_up_top$ONTOLOGY, go_up_top$p.adjust), ]
  go_up_top$Description_short <- factor(go_up_top$Description_short,
                                        levels = rev(go_up_top$Description_short))
  
  p_go_up <- ggplot(go_up_top,
                    aes(x = -log10(p.adjust), y = Description_short, fill = ONTOLOGY)) +
    geom_bar(stat = "identity", width = 0.75) +
    scale_fill_manual(values = c("BP" = "#E64B35", "CC" = "#4DBBD5", "MF" = "#00A087")) +
    labs(title = "GO Enrichment - LC Upregulated Genes",
         x     = expression(-log[10](adjusted ~ italic(P))),
         y     = NULL, fill = "Ontology") +
    theme_bw() +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.border       = element_rect(color = "black", size = 1),
      plot.title         = element_text(hjust = 0.5, size = 13, face = "bold"),
      axis.title         = element_text(size = 11),
      axis.text.y        = element_text(size = 8),
      axis.text.x        = element_text(size = 10),
      legend.position    = "right"
    )
  
  ggsave(file.path(figure_dir, "GO_LC_Upregulated_Barplot.pdf"), p_go_up, width = 10, height = 7)
  ggsave(file.path(figure_dir, "GO_LC_Upregulated_Barplot.png"), p_go_up, width = 10, height = 7, dpi = 300)
  cat(">> Saved: GO_LC_Upregulated_Barplot.{pdf/png}\n")
} else {
  cat(">> No significant GO terms for upregulated genes (p.adjust < 0.05).\n")
}

# ------------------------------------------------------------
# Part C: GO enrichment ！ LC downregulated genes (all genes, BP barplot only)
# ------------------------------------------------------------
cat(">> GO analysis: LC downregulated genes (all genes, BP barplot only)...\n")

# Note: GO analysis uses ALL downregulated genes (not the top 60) for completeness
down_entrez <- bitr(down_valid, fromType = "SYMBOL", toType = "ENTREZID",
                    OrgDb = org.Hs.eg.db)
cat(">> Downregulated Symbol->Entrez conversion:", nrow(down_entrez), "/", length(down_valid), "\n")

go_down <- enrichGO(
  gene          = down_entrez$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  ont           = "ALL",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

n_sig_down <- nrow(go_down@result[go_down@result$p.adjust < 0.05, ])
cat(">> Downregulated GO enriched terms (all):", n_sig_down, "\n")
write.csv(as.data.frame(go_down),
          file.path(output_dir, "GO_LC_Downregulated_All.csv"), row.names = FALSE)

if (n_sig_down > 0) {
  go_down_df     <- as.data.frame(go_down)
  go_down_bp     <- go_down_df[go_down_df$ONTOLOGY == "BP", ]
  go_down_bp     <- go_down_bp[order(go_down_bp$p.adjust), ]
  go_down_bp_top <- head(go_down_bp, 15)   # top 15 BP terms
  
  if (nrow(go_down_bp_top) > 0) {
    go_down_bp_top$Description_short <- ifelse(
      nchar(go_down_bp_top$Description) > 55,
      paste0(substr(go_down_bp_top$Description, 1, 52), "..."),
      go_down_bp_top$Description
    )
    go_down_bp_top$Description_short <- factor(go_down_bp_top$Description_short,
                                               levels = rev(go_down_bp_top$Description_short))
    
    p_go_down <- ggplot(go_down_bp_top,
                        aes(x = -log10(p.adjust), y = Description_short)) +
      geom_bar(stat = "identity", width = 0.75, fill = "#4575B4") +
      labs(title = "GO Enrichment (BP) - LC Downregulated Genes",
           x     = expression(-log[10](adjusted ~ italic(P))),
           y     = NULL) +
      theme_bw() +
      theme(
        panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        panel.border       = element_rect(color = "black", size = 1),
        plot.title         = element_text(hjust = 0.5, size = 13, face = "bold"),
        axis.title         = element_text(size = 11),
        axis.text.y        = element_text(size = 9),
        axis.text.x        = element_text(size = 10)
      )
    
    ggsave(file.path(figure_dir, "GO_LC_Downregulated_BP_Barplot.pdf"), p_go_down, width = 10, height = 6)
    ggsave(file.path(figure_dir, "GO_LC_Downregulated_BP_Barplot.png"), p_go_down, width = 10, height = 6, dpi = 300)
    cat(">> Saved: GO_LC_Downregulated_BP_Barplot.{pdf/png}\n")
  } else {
    cat(">> No significant BP terms for downregulated genes.\n")
  }
} else {
  cat(">> No significant GO terms for downregulated genes (p.adjust < 0.05).\n")
}

# ------------------------------------------------------------
# Part D: Output summary
# ------------------------------------------------------------
cat(">> Step 16 output files:\n")
cat(">>   Heatmap (all Up + Down Top60): LC_Specific_DEGs_Heatmap.{pdf/png}\n")
cat(">>   GO Up (BP+CC+MF): GO_LC_Upregulated_All.csv, GO_LC_Upregulated_Barplot.{pdf/png}\n")
cat(">>   GO Down (all terms saved, BP plotted): GO_LC_Downregulated_All.csv, GO_LC_Downregulated_BP_Barplot.{pdf/png}\n")
cat(">> Step 16 complete.\n")


