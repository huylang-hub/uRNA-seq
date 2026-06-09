# ==============================================================================
# PCA of Embryo RNA-seq Data
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Load data and preprocess
# ------------------------------------------------------------------------------
mycounts <- as.matrix(read.csv("data/embryo_mRNA_fpkm.csv",
                               row.names = 1, check.names = FALSE))

# Log2 transformation
data <- log2(mycounts + 1)
colnames(data) <- c("MII_1", "MII_2", "1C_1", "1C_2", "E2C_1", "E2C_2",
                    "L2C_1", "L2C_2", "4C_1", "4C_2", "8C_1", "8C_2")

library(factoextra)
library(cluster)
library(ggplot2)
library(dplyr)

# ------------------------------------------------------------------------------
# 2. Data preparation
# ------------------------------------------------------------------------------
cat("=== Data Preparation ===\n")
sample_data <- t(data)  # Transpose: rows = samples, columns = genes
cat(sprintf("Data dimensions: %d samples x %d genes\n",
            nrow(sample_data), ncol(sample_data)))

# ------------------------------------------------------------------------------
# 3. Handle zero-variance genes
# ------------------------------------------------------------------------------
cat("\n=== Handling Zero-Variance Genes ===\n")
gene_variances <- apply(sample_data, 2, var, na.rm = TRUE)
zero_var_genes <- which(gene_variances == 0)

if (length(zero_var_genes) > 0) {
  cat(sprintf("Detected %d genes with zero variance\n", length(zero_var_genes)))
  sample_data_all <- sample_data
  sample_data_for_pca <- sample_data[, -zero_var_genes]
  cat(sprintf("PCA will use %d genes with non-zero variance\n",
              ncol(sample_data_for_pca)))
} else {
  sample_data_all <- sample_data
  sample_data_for_pca <- sample_data
  cat("No zero-variance genes detected\n")
}

# ------------------------------------------------------------------------------
# 4. Extract biological groups from sample names
# ------------------------------------------------------------------------------
cat("\n=== Extracting Biological Groups ===\n")
if (!exists("groups")) {
  groups <- gsub("_[0-9]+$", "", rownames(sample_data_all))
  cat("Automatically extracting biological groups from sample names...\n")
}

# ------------------------------------------------------------------------------
# 5. Create merged groups
# ------------------------------------------------------------------------------
cat("\n=== Creating Merged Groups ===\n")

# Ensure groups is a character vector, not a function
if (is.function(groups)) {
  cat("Warning: 'groups' is a function; re-extracting from sample names\n")
  groups <- gsub("_[0-9]+$", "", rownames(sample_data_all))
} else if (!is.character(groups)) {
  groups <- as.character(groups)
}

cat("First few values of 'groups':\n")
print(head(groups))
cat("Class of 'groups':", class(groups), "\n")

# Define merge rules
group_mapping_vector <- c(
  "MII" = "Early_Stage",
  "1C"  = "Early_Stage",
  "E2C" = "E2C",
  "L2C" = "L2C",
  "4C"  = "Mid_Late_Stage",
  "8C"  = "Mid_Late_Stage"
)

# Build merged groups safely
n_samples <- length(groups)
merged_groups <- character(n_samples)

for (i in 1:n_samples) {
  current_group <- groups[i]
  if (current_group %in% names(group_mapping_vector)) {
    merged_groups[i] <- group_mapping_vector[current_group]
  } else {
    merged_groups[i] <- current_group
    cat("Warning: group '", current_group, "' not found in mapping table\n",
        sep = "")
  }
}

# Convert to factor with specified order
merged_groups <- factor(merged_groups,
                        levels = c("Early_Stage", "E2C", "L2C", "Mid_Late_Stage"))

cat("\nGroup merge mapping:\n")
unique_original <- unique(groups)
mapping_df <- data.frame(
  Original = unique_original,
  Merged = sapply(unique_original, function(x) {
    if (x %in% names(group_mapping_vector)) {
      return(group_mapping_vector[x])
    } else {
      return(x)
    }
  })
)
print(mapping_df)

# ------------------------------------------------------------------------------
# 6. Create subgroup information (to distinguish subgroups by shape)
# ------------------------------------------------------------------------------
cat("\n=== Creating Subgroup Information ===\n")

subgroup_info <- character(length(groups))

for (i in seq_along(groups)) {
  if (groups[i] %in% c("MII", "1C")) {
    subgroup_info[i] <- paste("Early:", groups[i])
  } else if (groups[i] %in% c("4C", "8C")) {
    subgroup_info[i] <- paste("Mid-Late:", groups[i])
  } else if (groups[i] == "E2C") {
    subgroup_info[i] <- "E2C"
  } else if (groups[i] == "L2C") {
    subgroup_info[i] <- "L2C"
  } else {
    subgroup_info[i] <- groups[i]
  }
}

# Convert to factor with specified order
subgroup_info <- factor(subgroup_info,
                        levels = c("Early: MII", "Early: 1C", "E2C", "L2C",
                                   "Mid-Late: 4C", "Mid-Late: 8C"))

cat("\nSubgroup information:\n")
print(table(subgroup_info))

# ------------------------------------------------------------------------------
# 7. Create constraint matrix (must-link constraints)
# ------------------------------------------------------------------------------
cat("\n=== Creating Constraint Matrix ===\n")
create_constraint_matrix <- function(groups, sample_names) {
  n_samples <- length(sample_names)
  constraint_matrix <- matrix(0, nrow = n_samples, ncol = n_samples)
  rownames(constraint_matrix) <- sample_names
  colnames(constraint_matrix) <- sample_names
  
  unique_groups <- unique(groups)
  for (group in unique_groups) {
    group_indices <- which(groups == group)
    if (length(group_indices) > 1) {
      for (i in 1:(length(group_indices) - 1)) {
        for (j in (i + 1):length(group_indices)) {
          idx_i <- group_indices[i]
          idx_j <- group_indices[j]
          constraint_matrix[idx_i, idx_j] <- 1
          constraint_matrix[idx_j, idx_i] <- 1
        }
      }
    }
  }
  return(constraint_matrix)
}

constraint_matrix <- create_constraint_matrix(merged_groups,
                                              rownames(sample_data_all))
n_constraints <- sum(constraint_matrix) / 2
cat(sprintf("Created %d must-link constraints\n", n_constraints))

# ------------------------------------------------------------------------------
# 8. Constraint-based clustering using prior knowledge
# ------------------------------------------------------------------------------
cat("\n=== Performing Constraint-Based Clustering ===\n")

constrained_kmeans <- function(data, k, constraints, max_iter = 100) {
  n_samples <- nrow(data)
  n_features <- ncol(data)
  
  unique_groups <- unique(merged_groups)
  initial_centers <- matrix(0, nrow = k, ncol = n_features)
  
  # Compute initial centers from merged groups
  for (i in 1:min(k, length(unique_groups))) {
    group_samples <- which(merged_groups == unique_groups[i])
    if (length(group_samples) > 0) {
      initial_centers[i, ] <- colMeans(data[group_samples, , drop = FALSE])
    }
  }
  
  # If k exceeds number of groups, pick remaining centers randomly
  if (k > length(unique_groups)) {
    for (i in (length(unique_groups) + 1):k) {
      initial_centers[i, ] <- data[sample(1:n_samples, 1), ]
    }
  }
  
  set.seed(123)
  cluster_assignments <- rep(0, n_samples)
  
  # Initial assignment: satisfy constraints first
  for (i in 1:n_samples) {
    constrained_samples <- which(constraint_matrix[i, ] == 1)
    if (length(constrained_samples) > 0) {
      assigned_clusters <- cluster_assignments[constrained_samples]
      assigned_clusters <- assigned_clusters[assigned_clusters > 0]
      if (length(assigned_clusters) > 0) {
        cluster_assignments[i] <- assigned_clusters[1]
        next
      }
    }
    distances <- apply(initial_centers, 1, function(center) {
      sum((data[i, ] - center)^2)
    })
    cluster_assignments[i] <- which.min(distances)
  }
  
  # Iterative optimization
  for (iter in 1:max_iter) {
    centers <- matrix(0, nrow = k, ncol = n_features)
    counts <- rep(0, k)
    
    # Update centers
    for (cluster in 1:k) {
      cluster_samples <- which(cluster_assignments == cluster)
      if (length(cluster_samples) > 0) {
        centers[cluster, ] <- colMeans(data[cluster_samples, , drop = FALSE])
        counts[cluster] <- length(cluster_samples)
      }
    }
    
    # Reassign samples, respecting constraints
    changed <- FALSE
    for (i in 1:n_samples) {
      distances <- apply(centers, 1, function(center) {
        sum((data[i, ] - center)^2)
      })
      
      constrained_samples <- which(constraint_matrix[i, ] == 1)
      if (length(constrained_samples) > 0) {
        constrained_clusters <- unique(cluster_assignments[constrained_samples])
        constrained_clusters <- constrained_clusters[constrained_clusters > 0]
        
        if (length(constrained_clusters) > 0) {
          valid_distances <- distances[constrained_clusters]
          if (length(valid_distances) > 0) {
            new_cluster <- constrained_clusters[which.min(valid_distances)]
            if (cluster_assignments[i] != new_cluster) {
              cluster_assignments[i] <- new_cluster
              changed <- TRUE
            }
            next
          }
        }
      }
      
      new_cluster <- which.min(distances)
      if (cluster_assignments[i] != new_cluster) {
        cluster_assignments[i] <- new_cluster
        changed <- TRUE
      }
    }
    
    if (!changed) break
  }
  
  return(list(clusters = cluster_assignments, centers = centers))
}

optimal_k <- length(unique(merged_groups))
cat(sprintf("Using K = %d clusters (based on number of merged groups)\n",
            optimal_k))

constrained_result <- constrained_kmeans(sample_data_all, optimal_k,
                                         constraint_matrix)
cluster_assignments <- constrained_result$clusters

# ------------------------------------------------------------------------------
# 9. Evaluate clustering results
# ------------------------------------------------------------------------------
cat("\n=== Evaluating Clustering Results ===\n")

comparison_df <- data.frame(
  Sample = rownames(sample_data_all),
  Original_Group = groups,
  SubGroup = subgroup_info,
  Merged_Group = merged_groups,
  Constrained_Cluster = cluster_assignments,
  stringsAsFactors = FALSE
)

merged_consistency <- comparison_df %>%
  group_by(Merged_Group) %>%
  summarize(
    Samples = n(),
    Clusters_Present = paste(sort(unique(Constrained_Cluster)), collapse = ", "),
    Unique_Clusters = n_distinct(Constrained_Cluster),
    Is_Consistent = (Unique_Clusters == 1),
    .groups = "drop"
  )

cat("\nCluster distribution per merged group:\n")
print(merged_consistency)

overall_consistency <- mean(merged_consistency$Is_Consistent) * 100
cat(sprintf("\nWithin-group consistency of constrained clustering: %.1f%%\n",
            overall_consistency))

# ------------------------------------------------------------------------------
# 10. PCA for visualization
# ------------------------------------------------------------------------------
cat("\n=== Performing PCA ===\n")
pca_result <- prcomp(sample_data_for_pca, scale. = TRUE, center = TRUE)

pc_summary <- summary(pca_result)
pc1_var <- round(pc_summary$importance[2, 1] * 100, 1)
pc2_var <- round(pc_summary$importance[2, 2] * 100, 1)
total_var <- pc1_var + pc2_var

cat("PCA results:\n")
cat(sprintf("  PC1 explained variance: %.1f%%\n", pc1_var))
cat(sprintf("  PC2 explained variance: %.1f%%\n", pc2_var))

# ------------------------------------------------------------------------------
# 11. Build PCA visualization data
# ------------------------------------------------------------------------------
pca_data <- data.frame(
  PC1 = pca_result$x[, 1],
  PC2 = pca_result$x[, 2],
  Sample = rownames(sample_data_for_pca),
  Constrained_Cluster = as.factor(cluster_assignments),
  Original_Group = groups,
  SubGroup = subgroup_info,
  Merged_Group = merged_groups
)

# ------------------------------------------------------------------------------
# 12. Build shape and color mappings
# ------------------------------------------------------------------------------
cat("\n=== Building Color and Shape Mappings ===\n")

# Custom shape mapping
shape_mapping <- c(
  "Early: MII"   = 16,  # filled circle
  "Early: 1C"    = 1,   # open circle
  "E2C"          = 17,  # filled triangle
  "L2C"          = 2,   # open triangle
  "Mid-Late: 4C" = 15,  # filled square
  "Mid-Late: 8C" = 0    # open square
)

# Cluster colors (Set2 palette)
cluster_colors <- RColorBrewer::brewer.pal(max(3, optimal_k), "Set2")[1:optimal_k]
names(cluster_colors) <- 1:optimal_k

# Map each SubGroup to its cluster color
subgroup_cluster_mapping <- character(length(levels(pca_data$SubGroup)))
names(subgroup_cluster_mapping) <- levels(pca_data$SubGroup)

for (subgroup in levels(pca_data$SubGroup)) {
  subgroup_clusters <- unique(pca_data$Constrained_Cluster[pca_data$SubGroup == subgroup])
  if (length(subgroup_clusters) == 1) {
    subgroup_cluster_mapping[subgroup] <- cluster_colors[as.character(subgroup_clusters)]
  } else {
    subgroup_cluster_mapping[subgroup] <- cluster_colors[as.character(subgroup_clusters[1])]
  }
}

cat("SubGroup-to-cluster color mapping:\n")
print(data.frame(
  SubGroup = names(subgroup_cluster_mapping),
  Color = subgroup_cluster_mapping,
  Cluster = sapply(names(subgroup_cluster_mapping), function(sg) {
    paste(unique(pca_data$Constrained_Cluster[pca_data$SubGroup == sg]),
          collapse = ",")
  })
))

# Standard SubGroup colors (based on merged stages)
standard_color_mapping <- c(
  "Early: MII"   = "#E41A1C",  # red    - Early stage
  "Early: 1C"    = "#E41A1C",  # red    - Early stage
  "E2C"          = "#377EB8",  # blue   - E2C stage
  "L2C"          = "#4DAF4A",  # green  - L2C stage
  "Mid-Late: 4C" = "#984EA3",  # purple - Mid-Late stage
  "Mid-Late: 8C" = "#984EA3"   # purple - Mid-Late stage
)

# ------------------------------------------------------------------------------
# 13. Visualization: cluster ellipses only
# ------------------------------------------------------------------------------
cat("\n=== Plot: Cluster Ellipses Only ===\n")

main_plot2 <- ggplot(pca_data, aes(x = PC1, y = PC2)) +
  # Points: shape and standard color by SubGroup
  geom_point(aes(color = SubGroup, shape = SubGroup),
             size = 5, alpha = 0.85, stroke = 1.2) +
  # Cluster ellipses in gray (no cluster color)
  stat_ellipse(aes(group = Constrained_Cluster),
               type = "norm", level = 0.68,
               color = "gray50", linetype = "dashed",
               size = 0.8, alpha = 0.7) +
  # SubGroup color mapping
  scale_color_manual(
    name = "Sub-Group",
    values = standard_color_mapping,
    labels = c("MII", "1C", "E2C", "L2C", "4C", "8C")
  ) +
  # SubGroup shape mapping
  scale_shape_manual(
    name = "Sub-Group",
    values = shape_mapping,
    labels = c("MII", "1C", "E2C", "L2C", "4C", "8C")
  ) +
  labs(
    title = "Constrained Clustering - Cluster Ellipses Only",
    subtitle = paste("Gray ellipses show clusters | Group consistency:",
                     round(overall_consistency, 1), "%",
                     "| PC1+PC2:", total_var, "% variance"),
    x = paste("PC1 (", pc1_var, "%)"),
    y = paste("PC2 (", pc2_var, "%)")
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 15),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    legend.position = "right",
    legend.box = "vertical",
    axis.line = element_line(color = "black", size = 0.8),
    axis.ticks = element_line(color = "black", size = 0.8),
    axis.ticks.length = unit(0.15, "cm"),
    panel.border = element_rect(color = "black", fill = NA, size = 1.2)
  ) +
  scale_x_continuous(expand = expansion(mult = 0.05)) +
  scale_y_continuous(expand = expansion(mult = 0.05))

print(main_plot2)
