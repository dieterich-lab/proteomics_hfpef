library(data.table)
library(SummarizedExperiment)
library(MultiAssayExperiment)
library(S4Vectors)
library(edgeR)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(patchwork)


# ============================================================
# 1. Data preparation & Normalization (RNA-seq + Proteomics)
# ============================================================

prepare_matrix <- function(se, method = c("TMM", "vsn", "none"), filter = TRUE, max_na_prop = 0.5) {
  method <- match.arg(method)
  meta <- droplevels(as.data.frame(colData(se)))
  
  # 1) RNA-seq (method = "TMM")
  if (method == "TMM") {
    mat <- as.matrix(assay(se, "counts"))
    stopifnot(identical(colnames(mat), rownames(meta)), all(colSums(mat) > 0))
    
    y <- DGEList(counts = mat)
    if (filter) {
      keep <- filterByExpr(y, group = meta$condition)
      stopifnot(sum(keep) >= 2)
      y <- y[keep, , keep.lib.sizes = FALSE]
    }
    stopifnot(all(y$samples$lib.size > 0))
    y <- normLibSizes(y, method = "TMM")
    expr_mat <- edgeR::cpm(y, log = TRUE, prior.count = 2)
    
    meta$LibrarySize <- y$samples$lib.size
    meta$NormFactor <- y$samples$norm.factors
    meta$EffectiveLibrarySize <- meta$LibrarySize * meta$NormFactor
    
    return(list(expr = expr_mat, expr_pca = expr_mat, meta = meta,
                method = "TMM", unit = "log2 CPM"))
  }
  
  # 2) Proteomics: reuse precomputed assays ("vsn_observed" & "vsn") from prepare_protein()
  stopifnot(all(c("vsn", "vsn_observed", "counts") %in% assayNames(se)))
  
  expr_vsn <- as.matrix(assay(se, "vsn_observed"))
  expr_imp <- as.matrix(assay(se, "vsn"))
  
  if (filter) {
    keep <- rowMeans(!is.na(expr_vsn)) >= (1 - max_na_prop)
    stopifnot(sum(keep) >= 2)
    expr_vsn <- expr_vsn[keep, , drop = FALSE]
    expr_imp <- expr_imp[keep, , drop = FALSE]
  }
  
  meta$DetectedProteins <- colSums(!is.na(expr_vsn))
  meta$MedianIntensity <- apply(expr_vsn, 2, median, na.rm = TRUE)
  
  return(list(expr = expr_vsn, expr_pca = expr_imp, meta = meta,
              method = "VSN", unit = "VSN log2 Intensity"))
}


# ============================================================
# 2. Common plotting settings
# ============================================================

diet_colors <- c(Ctrl = "#4E79A7", HFD = "#E15759")

sample_order <- function(meta) {
  order(meta$tissue, meta$time, meta$diet, meta$mouse)
}

sample_theme <- function() {
  theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          panel.grid.major.x = element_blank(),
          panel.grid.minor = element_blank(),
          legend.position = "top",
          strip.background = element_rect(fill = "grey95"))
}


# ============================================================
# 3. Sample-level QC statistics (Counts / Intensity & Detected)
# ============================================================

qc_counts <- function(se, method = "TMM") {
  meta <- as.data.frame(colData(se))
  mat <- as.matrix(assay(se, "counts"))
  
  if (method == "TMM") {
    meta$TotalCounts <- colSums(mat)
    meta$Detected <- colSums(mat > 0)
    if ("unique_counts" %in% assayNames(se)) meta$UniqueCounts <- colSums(assay(se, "unique_counts"))
    if ("full_length_counts" %in% assayNames(se)) meta$FullLengthCounts <- colSums(assay(se, "full_length_counts"))
    metrics <- intersect(c("TotalCounts", "Detected", "UniqueCounts", "FullLengthCounts"), names(meta))
  } else {
    meta$TotalIntensity <- colSums(2^mat, na.rm = TRUE)
    meta$Detected <- colSums(!is.na(mat))
    metrics <- c("TotalIntensity", "Detected")
  }
  
  meta <- meta[sample_order(meta), , drop = FALSE]
  meta$label <- factor(meta$label, levels = meta$label)
  
  plot_bar <- function(metric) {
    ggplot(meta, aes(x = label, y = .data[[metric]], fill = diet)) +
      geom_col(width = 0.85) +
      facet_grid(~ tissue + time, scales = "free_x", space = "free_x") +
      scale_fill_manual(values = diet_colors) +
      scale_x_discrete(labels = function(x) sub("_.*", "", x)) +
      scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.05))) +
      labs(x = "Mouse", y = metric, title = metric) +
      sample_theme()
  }
  
  plots <- setNames(lapply(metrics, plot_bar), metrics)
  return(list(sample_qc = meta, plots = plots))
}


# ============================================================
# 4. PCA (NA-safe + within-condition centroid lines)
# ============================================================

plot_pca <- function(norm, color_by = "tissue", title = "PCA") {
  meta <- norm$meta
  mat_pca <- if (!is.null(norm$expr_pca)) norm$expr_pca else norm$expr
  mat_pca <- mat_pca[complete.cases(mat_pca), , drop = FALSE]
  
  pca <- prcomp(t(mat_pca), center = TRUE, scale. = FALSE)
  variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  
  meta$PC1 <- pca$x[, 1]
  meta$PC2 <- pca$x[, 2]
  
  centroids <- aggregate(cbind(PC1, PC2) ~ condition, data = meta, FUN = mean)
  meta <- merge(meta, centroids, by = "condition", suffixes = c("", "_center"))
  
  ggplot(meta, aes(PC1, PC2, color = .data[[color_by]], shape = diet)) +
    geom_segment(aes(xend = PC1_center, yend = PC2_center), alpha = 0.45, linewidth = 0.5) +
    geom_point(size = 3) +
    geom_text_repel(aes(label = mouse), size = 3, max.overlaps = Inf, seed = 42) +
    labs(x = sprintf("PC1 (%.1f%%)", variance[1]),
         y = sprintf("PC2 (%.1f%%)", variance[2]), title = title) +
    theme_bw(base_size = 12)
}


# ============================================================
# 5. Sample correlation (All samples, NA-safe, 3x3 gaps)
# ============================================================

plot_correlation <- function(norm, cluster = FALSE, title = "Sample correlation") {
  meta <- norm$meta
  idx <- sample_order(meta)
  meta <- meta[idx, , drop = FALSE]
  mat <- norm$expr[, idx, drop = FALSE]
  
  cor_mat <- cor(mat, method = "pearson", use = "pairwise.complete.obs")
  annotation <- droplevels(meta[, c("tissue", "time", "diet"), drop = FALSE])
  
  cond_vec <- as.character(meta$condition)
  gaps <- if (!cluster) which(head(cond_vec, -1) != tail(cond_vec, -1)) else NULL
  
  min_val <- max(0.5, floor(quantile(cor_mat, 0.05, na.rm = TRUE) * 100) / 100)
  breaks <- unique(c(min(cor_mat, na.rm = TRUE), seq(min_val, 1, length.out = 100)))
  
  labels <- paste(meta$mouse, meta$time, meta$diet, sep = "_")
  distance <- as.dist(1 - cor_mat)
  
  pheatmap(
    cor_mat,
    annotation_col = annotation, annotation_row = annotation,
    cluster_rows = cluster, cluster_cols = cluster,
    clustering_distance_rows = distance, clustering_distance_cols = distance,
    gaps_row = gaps, gaps_col = gaps,
    breaks = breaks,
    labels_row = labels, labels_col = labels,
    color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(length(breaks) - 1),
    border_color = NA, fontsize_row = 7, fontsize_col = 7,
    main = title, silent = TRUE
  )
}


# ============================================================
# 6. Within-group replicate correlation
# ============================================================

plot_within_cor <- function(norm) {
  meta <- norm$meta
  idx <- sample_order(meta)
  meta <- meta[idx, , drop = FALSE]
  cor_mat <- cor(norm$expr[, idx, drop = FALSE], method = "pearson", use = "pairwise.complete.obs")
  
  meta$TimeDiet <- factor(
    paste(meta$time, meta$diet, sep = "_"),
    levels = unique(paste(meta$time, meta$diet, sep = "_"))
  )
  
  res_list <- lapply(split(seq_len(nrow(meta)), meta$condition, drop = TRUE), function(rows) {
    if (length(rows) < 2L) return(NULL)
    sub_c <- cor_mat[rows, rows, drop = FALSE]
    pairs <- combn(as.character(meta$mouse[rows]), 2, FUN = paste, collapse = " vs ")
    data.frame(
      tissue = meta$tissue[rows[1]],
      TimeDiet = meta$TimeDiet[rows[1]],
      diet = meta$diet[rows[1]],
      Pair = pairs,
      r = sub_c[upper.tri(sub_c)],
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, res_list)
  
  ggplot(df, aes(x = TimeDiet, y = r, color = diet)) +
    geom_boxplot(outlier.shape = NA, width = 0.5, fill = "grey95") +
    geom_jitter(width = 0.12, size = 2.2) +
    geom_text_repel(
      data = subset(df, r < quantile(df$r, 0.15, na.rm = TRUE)),
      aes(label = Pair), size = 2.8, max.overlaps = 20, seed = 42
    ) +
    facet_grid(~ tissue, scales = "free_x", space = "free_x") +
    scale_color_manual(values = diet_colors) +
    labs(x = NULL, y = "Within-group Pearson r", title = "Within-Group Replicate Correlation") +
    sample_theme()
}


# ============================================================
# 7. Expression distribution
# ============================================================

plot_distribution <- function(norm) {
  meta <- norm$meta
  meta <- meta[sample_order(meta), , drop = FALSE]
  mat <- norm$expr[, rownames(meta), drop = FALSE]
  
  if (nrow(mat) > 30000L) {
    set.seed(42)
    mat <- mat[sample(nrow(mat), 30000L), , drop = FALSE]
  }
  
  df <- data.frame(Sample = rep(colnames(mat), each = nrow(mat)),
                   Expression = as.vector(mat))
  df <- df[is.finite(df$Expression), , drop = FALSE]
  
  idx <- match(df$Sample, rownames(meta))
  df$tissue <- meta$tissue[idx]
  df$time <- meta$time[idx]
  df$diet <- meta$diet[idx]
  df$Sample <- factor(df$Sample, levels = rownames(meta))
  
  ggplot(df, aes(Sample, Expression, fill = diet)) +
    geom_boxplot(outlier.shape = NA, width = 0.8) +
    facet_grid(~ tissue + time, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = diet_colors) +
    scale_x_discrete(labels = function(x) sub("_.*", "", x)) +
    labs(x = "Mouse", y = norm$unit, title = paste("Distribution -", norm$method)) +
    sample_theme()
}


# ============================================================
# 8. Run QC
# ============================================================

qc <- function(se, method = "TMM", filter = TRUE, cluster = FALSE) {
  result <- qc_counts(se, method = method)
  meta <- as.data.frame(colData(se))
  
  subsets <- list(All = se)
  for (t_name in levels(meta$tissue)) {
    if (any(meta$tissue == t_name)) {
      subsets[[t_name]] <- se[, meta$tissue == t_name]
    }
  }
  
  result$normalization <- list()
  
  for (name in names(subsets)) {
    message("Running QC: ", name)
    
    norm <- prepare_matrix(subsets[[name]], method = method, filter = filter)
    color_by <- if (name == "All") "tissue" else "time"
    
    result$plots[[paste0("PCA_", name)]] <- plot_pca(norm, color_by, paste("PCA -", name))
    result$normalization[[name]] <- norm$meta
    
    if (name == "All") {
      result$plots$Correlation <- plot_correlation(norm, cluster, "Correlation - All")
      result$plots$Distribution <- plot_distribution(norm)
      result$plots$WithinCor <- plot_within_cor(norm)
    }
  }
  
  return(result)
}


# ============================================================
# 9. Save QC
# ============================================================

save_qc <- function(result, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  plots <- result$plots
  
  # 1. Count / Intensity statistics
  count_names <- intersect(
    c("TotalCounts", "TotalIntensity", "Detected", "UniqueCounts", "FullLengthCounts"),
    names(plots)
  )
  p_counts <- wrap_plots(plots[count_names], ncol = 1, guides = "collect") &
    theme(legend.position = "top")
  ggsave(file.path(out_dir, "Counts.pdf"), p_counts,
         width = 18, height = 3 * length(count_names))
  
  # 2. PCA
  pca_names <- grep("^PCA_", names(plots), value = TRUE)
  p_pca <- wrap_plots(plots[pca_names], ncol = 2)
  ggsave(file.path(out_dir, "PCA.pdf"), p_pca,
         width = 14, height = 12)
  
  # 3. Correlation heatmap (All samples only)
  p_cor <- wrap_elements(full = plots$Correlation$gtable)
  ggsave(file.path(out_dir, "Correlation.pdf"), p_cor,
         width = 16, height = 15)
  
  # 4. Within-group replicate correlation
  ggsave(file.path(out_dir, "WithinCor.pdf"),
         plots$WithinCor, width = 18, height = 5)
  
  # 5. Expression distribution
  ggsave(file.path(out_dir, "Distribution.pdf"),
         plots$Distribution, width = 18, height = 4)
  
  # 6. Statistics
  fwrite(result$sample_qc, file.path(out_dir, "sample_qc.tsv"), sep = "\t")
  norm <- rbindlist(result$normalization, idcol = "Subset")
  fwrite(norm, file.path(out_dir, "normalization.tsv"), sep = "\t")
  
  invisible(result)
}


# ============================================================
# 10. Main (Unified RNA-seq + Proteomics execution)
# ============================================================

# 1) RNA-seq
source("loaddata_RNAseq.R")
rna_data <- load_data("/prj/Dewenter_HFpEF/mRNA/Dorado_v200/finalbams")
save_qc(qc(rna_data[["gene"]], method = "TMM"), "results/QC/gene")
save_qc(qc(rna_data[["transcript"]], method = "TMM"), "results/QC/transcript")

# 2) Proteomics (load protein_se.rds generated by load_protein)
prot_se <- readRDS("results/protein_se.rds")
save_qc(qc(prot_se, method = "vsn"), "results/QC/protein")