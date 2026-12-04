library(data.table)
library(SummarizedExperiment)
library(MultiAssayExperiment)
library(S4Vectors)
library(edgeR)
library(ggplot2)
library(ggrepel)
library(pheatmap)


# ============================================================
# 1. Load data
# ============================================================

load_data <- function(data_dir) {
  
  read_file <- function(name) {
    fread(file.path(data_dir, paste0("NanoporeRNASeq_", name)))
  }
  
  gene <- read_file("counts_gene.txt")
  tx <- read_file("counts_transcript.txt")
  cpm <- read_file("CPM_transcript.txt")
  full <- read_file("fullLengthCounts_transcript.txt")
  uniq <- read_file("uniqueCounts_transcript.txt")
  gtf <- read_file("extended_annotations.gtf")
  
  # Expression matrices
  samples <- setdiff(names(gene), "GENEID")
  
  make_matrix <- function(dt, id_col) {
    stopifnot(id_col %in% names(dt), all(samples %in% names(dt)), !anyDuplicated(dt[[id_col]]))
    mat <- as.matrix(dt[, ..samples])
    rownames(mat) <- dt[[id_col]]
    stopifnot(is.numeric(mat), all(is.finite(mat)), all(mat >= 0))
    mat
  }
  
  gene_counts <- make_matrix(gene, "GENEID")
  tx_counts <- make_matrix(tx, "TXNAME")
  
  align_matrix <- function(dt) {
    mat <- make_matrix(dt, "TXNAME")
    stopifnot(setequal(rownames(mat), rownames(tx_counts)))
    mat[rownames(tx_counts), samples, drop = FALSE]
  }
  
  tx_cpm <- align_matrix(cpm)
  tx_full <- align_matrix(full)
  tx_unique <- align_matrix(uniq)
  
  # Sample metadata
  sample_meta <- as.data.frame(tstrsplit(samples, "_", fixed = TRUE))
  colnames(sample_meta) <- c("Mouse", "Tissue", "Time", "Diet", "Field5", "Field6")
  
  sample_meta$Sample <- samples
  sample_meta$Mouse <- factor(sample_meta$Mouse)
  sample_meta$Tissue <- factor(toupper(sample_meta$Tissue), levels = c("LV", "RV", "AT"))
  sample_meta$Time <- factor(sample_meta$Time, levels = c("Day03", "Day07", "Day35", "Day63"))
  sample_meta$Diet <- factor(sample_meta$Diet, levels = c("Ctrl", "HFD"))
  sample_meta$Group <- with(sample_meta, interaction(Tissue, Time, Diet, sep = "_", drop = TRUE))
  
  stopifnot(!anyNA(sample_meta))
  rownames(sample_meta) <- samples
  sample_meta <- DataFrame(sample_meta)
  
  # GTF annotation
  setnames(gtf, c("chromosome", "source", "feature", "start", "end", "score", "strand", "phase", "attributes"))
  
  gtf[, gene_id := fifelse(grepl('gene_id "[^"]+"', attributes),
                           sub('.*gene_id "([^"]+)".*', "\\1", attributes), NA_character_)]
  
  gtf[, transcript_id := fifelse(grepl('transcript_id "[^"]+"', attributes),
                                 sub('.*transcript_id "([^"]+)".*', "\\1", attributes), NA_character_)]
  
  exons <- unique(gtf[feature == "exon" & !is.na(transcript_id),
                      .(transcript_id, chromosome, start, end, strand)])
  
  tx_structure <- exons[, .(n_exons = .N, transcript_length = sum(end - start + 1)), by = transcript_id]
  idx <- match(tx$TXNAME, tx_structure$transcript_id)
  
  tx_annotation <- DataFrame(
    transcript_id = tx$TXNAME, gene_id = tx$GENEID,
    n_exons = tx_structure$n_exons[idx],
    transcript_length = tx_structure$transcript_length[idx],
    is_novel = grepl("^BambuTx", tx$TXNAME), row.names = tx$TXNAME
  )
  
  gene_annotation <- DataFrame(gene_id = gene$GENEID,
                               is_novel = grepl("^BambuGene", gene$GENEID),
                               row.names = gene$GENEID)
  
  # SummarizedExperiment
  gene_se <- SummarizedExperiment(
    assays = list(counts = gene_counts),
    rowData = gene_annotation, colData = sample_meta
  )
  
  tx_se <- SummarizedExperiment(
    assays = list(counts = tx_counts, cpm = tx_cpm,
                  full_length_counts = tx_full, unique_counts = tx_unique),
    rowData = tx_annotation, colData = sample_meta
  )
  
  # MultiAssayExperiment
  mae <- MultiAssayExperiment(
    experiments = ExperimentList(gene = gene_se, transcript = tx_se),
    colData = sample_meta,
    metadata = list(gtf = gtf, organism = "Mus musculus",
                    technology = "Nanopore RNA-seq", quantification = "Bambu")
  )
  
  return(mae)
}


# ============================================================
# 2. Normalization
# ============================================================

normalize_data <- function(se, method = "TMM", filter = TRUE) {
  
  method <- match.arg(method, c("TMM", "none"))
  counts <- assay(se, "counts")
  meta <- droplevels(as.data.frame(colData(se)))
  
  stopifnot(identical(colnames(counts), rownames(meta)), all(colSums(counts) > 0))
  
  y <- DGEList(counts = counts)
  
  if (filter) {
    keep <- filterByExpr(y, group = meta$Group)
    stopifnot(sum(keep) >= 2)
    y <- y[keep, , keep.lib.sizes = FALSE]
  }
  
  stopifnot(all(y$samples$lib.size > 0))
  
  y <- calcNormFactors(y, method = method)
  logcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)
  
  meta$LibrarySize <- y$samples$lib.size
  meta$NormFactor <- y$samples$norm.factors
  meta$EffectiveLibrarySize <- meta$LibrarySize * meta$NormFactor
  
  return(list(dge = y, logcpm = logcpm, meta = meta, method = method))
}


# ============================================================
# 3. Common plotting settings
# ============================================================

diet_colors <- c(Ctrl = "#4E79A7", HFD = "#E15759")

sample_order <- function(meta) {
  order(meta$Tissue, meta$Time, meta$Diet, meta$Mouse)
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
# 4. Count statistics
# ============================================================

qc_counts <- function(se) {
  
  counts <- assay(se, "counts")
  meta <- as.data.frame(colData(se))
  
  meta$TotalCounts <- colSums(counts)
  meta$Detected <- colSums(counts > 0)
  meta$Detected10 <- colSums(counts >= 10)
  
  if ("unique_counts" %in% assayNames(se)) {
    meta$UniqueCounts <- colSums(assay(se, "unique_counts"))
  }
  
  if ("full_length_counts" %in% assayNames(se)) {
    meta$FullLengthCounts <- colSums(assay(se, "full_length_counts"))
  }
  
  meta <- meta[sample_order(meta), , drop = FALSE]
  meta$Sample <- factor(meta$Sample, levels = meta$Sample)
  
  plot_bar <- function(metric) {
    ggplot(meta, aes(x = Sample, y = .data[[metric]], fill = Diet)) +
      geom_col(width = 0.85) +
      facet_grid(~ Tissue + Time, scales = "free_x", space = "free_x") +
      scale_fill_manual(values = diet_colors) +
      scale_x_discrete(labels = function(x) sub("_.*", "", x)) +
      scale_y_continuous(labels = scales::label_comma(),
                         expand = expansion(mult = c(0, 0.05))) +
      labs(x = "Mouse", y = metric, title = metric) +
      sample_theme()
  }
  
  metrics <- intersect(c("TotalCounts", "Detected", "Detected10",
                         "UniqueCounts", "FullLengthCounts"), names(meta))
  
  plots <- setNames(lapply(metrics, plot_bar), metrics)
  
  return(list(sample_qc = meta, plots = plots))
}


# ============================================================
# 5. PCA
# ============================================================

plot_pca <- function(norm, color_by = "Tissue", title = "PCA") {
  
  meta <- norm$meta
  pca <- prcomp(t(norm$logcpm), center = TRUE, scale. = FALSE)
  variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  
  meta$PC1 <- pca$x[, 1]
  meta$PC2 <- pca$x[, 2]
  
  ggplot(meta, aes(PC1, PC2, color = .data[[color_by]], shape = Diet)) +
    geom_point(size = 3) +
    geom_text_repel(aes(label = Mouse), size = 3, max.overlaps = Inf, seed = 42) +
    labs(x = sprintf("PC1 (%.1f%%)", variance[1]),
         y = sprintf("PC2 (%.1f%%)", variance[2]), title = title) +
    theme_bw(base_size = 12)
}


# ============================================================
# 6. Sample correlation
# ============================================================

plot_correlation <- function(norm, cluster = FALSE, title = "Sample correlation") {
  
  meta <- norm$meta
  idx <- sample_order(meta)
  meta <- meta[idx, , drop = FALSE]
  mat <- norm$logcpm[, idx, drop = FALSE]
  
  cor_mat <- cor(mat, method = "pearson")
  annotation <- meta[, c("Tissue", "Time", "Diet"), drop = FALSE]
  annotation <- droplevels(annotation)
  
  labels <- paste(meta$Mouse, meta$Tissue, sep = "_")
  distance <- as.dist(1 - cor_mat)
  
  pheatmap(
    cor_mat,
    annotation_col = annotation, annotation_row = annotation,
    cluster_rows = cluster, cluster_cols = cluster,
    clustering_distance_rows = distance, clustering_distance_cols = distance,
    labels_row = labels, labels_col = labels,
    color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
    border_color = NA, fontsize_row = 7, fontsize_col = 7,
    main = title, silent = TRUE
  )
}


# ============================================================
# 7. Expression distribution
# ============================================================

plot_distribution <- function(norm) {
  
  meta <- norm$meta
  meta <- meta[sample_order(meta), , drop = FALSE]
  mat <- norm$logcpm[, rownames(meta), drop = FALSE]
  
  df <- data.frame(Sample = rep(colnames(mat), each = nrow(mat)),
                   Expression = as.vector(mat))
  
  idx <- match(df$Sample, rownames(meta))
  df$Tissue <- meta$Tissue[idx]
  df$Time <- meta$Time[idx]
  df$Diet <- meta$Diet[idx]
  df$Sample <- factor(df$Sample, levels = rownames(meta))
  
  ggplot(df, aes(Sample, Expression, fill = Diet)) +
    geom_boxplot(outlier.shape = NA, width = 0.8) +
    facet_grid(~ Tissue + Time, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = diet_colors) +
    scale_x_discrete(labels = function(x) sub("_.*", "", x)) +
    labs(x = "Mouse", y = "log2 CPM", title = paste("Distribution -", norm$method)) +
    sample_theme()
}


# ============================================================
# 8. Run QC
# ============================================================

qc <- function(se, method = "TMM", filter = TRUE, cluster = FALSE) {
  
  result <- qc_counts(se)
  meta <- as.data.frame(colData(se))
  
  subsets <- list(All = se)
  for (tissue in unique(as.character(meta$Tissue))) {
    subsets[[tissue]] <- se[, meta$Tissue == tissue]
  }
  
  result$normalization <- list()
  
  for (name in names(subsets)) {
    
    message("Running QC: ", name)
    
    norm <- normalize_data(subsets[[name]], method = method, filter = filter)
    color_by <- if (name == "All") "Tissue" else "Time"
    
    result$plots[[paste0("PCA_", name)]] <- plot_pca(norm, color_by, paste("PCA -", name))
    result$plots[[paste0("Correlation_", name)]] <- plot_correlation(norm, cluster, paste("Correlation -", name))
    result$normalization[[name]] <- norm$meta
    
    if (name == "All") {
      result$plots$Distribution <- plot_distribution(norm)
    }
  }
  
  return(result)
}


# ============================================================
# 9. Save QC
# ============================================================
library(patchwork)

save_qc <- function(result, out_dir) {
  
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  plots <- result$plots
  
  # 1. Count statistics
  count_names <- intersect(
    c("TotalCounts", "Detected", "Detected10", "UniqueCounts", "FullLengthCounts"),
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
  
  # 3. Correlation heatmaps
  cor_names <- grep("^Correlation_", names(plots), value = TRUE)
  cor_plots <- lapply(plots[cor_names], function(p) wrap_elements(full = p$gtable))
  p_cor <- wrap_plots(cor_plots, ncol = 2)
  
  ggsave(file.path(out_dir, "Correlation.pdf"), p_cor,
         width = 22, height = 22)
  
  # 4. Expression distribution
  ggsave(file.path(out_dir, "Distribution.pdf"),
         plots$Distribution, width = 18, height = 4)
  
  # 5. Statistics
  fwrite(result$sample_qc, file.path(out_dir, "sample_qc.tsv"), sep = "\t")
  
  norm <- rbindlist(result$normalization, idcol = "Subset")
  fwrite(norm, file.path(out_dir, "normalization.tsv"), sep = "\t")
  
  invisible(result)
}

# ============================================================
# 10. Main
# ============================================================

data_dir <- "/prj/Dewenter_HFpEF/mRNA/Dorado_v200/finalbams"

data <- load_data(data_dir)

gene_qc <- qc(data[["gene"]], method = "TMM")
tx_qc <- qc(data[["transcript"]], method = "TMM")

save_qc(gene_qc, "results/QC/gene")
save_qc(tx_qc, "results/QC/transcript")