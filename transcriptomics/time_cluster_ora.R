run_time_clusters <- function(ttopList, out_dir, k = 6, p_cut = 0.01, scale_shape = FALSE, run_go = TRUE) {
  time_levels <- c("Day03", "Day07", "Day35", "Day63")
  tissue_levels <- c("LV", "RV", "AT")
  
  clean_gene <- function(x) trimws(sub(";.*", "", as.character(x)))
  
  parse_contrast <- function(cn) {
    data.frame(
      contrast = cn,
      tissue = factor(sub("_.*$", "", cn), levels = tissue_levels),
      time = factor(sub("^[^_]+_([^_]+)_.*$", "\\1", cn), levels = time_levels),
      stringsAsFactors = FALSE
    )
  }
  
  # ======================= 1. Prepare long table =======================
  contrast_meta <- parse_contrast(names(ttopList))
  stopifnot(!anyNA(contrast_meta$tissue), !anyNA(contrast_meta$time))
  
  long <- do.call(rbind, lapply(names(ttopList), function(nm) {
    x <- ttopList[[nm]]
    stopifnot(all(c("id", "gene_symbol", "diff", "p.val") %in% names(x)))
    data.frame(
      contrast = nm,
      id = as.character(x$id),
      gene = clean_gene(x$gene_symbol),
      log2FC = x$diff,
      p.val = x$p.val,
      stringsAsFactors = FALSE
    )
  }))
  long <- merge(long, contrast_meta, by = "contrast")
  
  # ======================= 2. Trajectory clustering =======================
  eligible <- unique(long$id[is.finite(long$p.val) & long$p.val < p_cut])
  gene_out <- lapply(tissue_levels, function(tt) {
    dd <- long[long$tissue == tt & long$id %in% eligible & !is.na(long$id) & nzchar(long$id), ]
    if (!nrow(dd)) return(NULL)
    fc <- tapply(dd$log2FC, list(dd$id, dd$time), mean)
    fc <- fc[rowSums(is.finite(fc)) == length(time_levels), , drop = FALSE]
    if (!nrow(fc)) return(NULL)
    data.frame(
      tissue = tt,
      id = rownames(fc),
      gene = dd$gene[match(rownames(fc), dd$id)],
      fc,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })
  gene_out <- Filter(Negate(is.null), gene_out)
  if (!length(gene_out)) stop("No complete trajectories passed the gene filter.")
  gene_all <- do.call(rbind, gene_out)
  fc <- as.matrix(gene_all[, time_levels])
  mat <- if (scale_shape) {
    m <- t(scale(t(fc)))
    m[!is.finite(m)] <- 0
    m
  } else {
    fc
  }
  
  if (nrow(unique(mat)) < k || nrow(mat) <= k)
    stop("Too few distinct trajectories for the selected k.")
  
  set.seed(42)
  km <- kmeans(mat, centers = k, nstart = 50, iter.max = 100)
  ord <- order(tapply(fc[, ncol(fc)], km$cluster, mean))
  group <- match(km$cluster, ord)
  centers <- rowsum(fc, group) / as.numeric(table(group))
  
  gene_all$cluster <- paste0("C", group)
  gene_all$cor_to_center <- vapply(seq_len(nrow(fc)), function(i)
    suppressWarnings(cor(fc[i, ], centers[group[i], ])), numeric(1))
  
  lf <- reshape(gene_all, idvar = c("tissue", "id"), varying = list(time_levels), v.names = "log2FC", times = time_levels, timevar = "time", direction = "long")
  lf$time <- factor(lf$time, levels = time_levels)
  
  # ======================= 3. GO BP enrichment =======================
  go_res <- data.frame()
  if (run_go) {
    tables <- lapply(tissue_levels, function(tt) {
      genes <- gene_all[gene_all$tissue == tt, , drop = FALSE]
      bg_idx <- contrast_meta$tissue == tt
      universe <- unique(unlist(lapply(ttopList[bg_idx], function(x) clean_gene(x$gene_symbol)), use.names = FALSE))
      universe <- universe[!is.na(universe) & nzchar(universe)]
      
      lapply(unique(genes$cluster), function(cl) {
        members <- unique(genes$gene[genes$cluster == cl])
        members <- intersect(members[!is.na(members) & nzchar(members)], universe)
        if (!length(members)) return(NULL)
        go <- clusterProfiler::enrichGO(
          members, universe = universe,
          OrgDb = org.Mm.eg.db::org.Mm.eg.db, keyType = "SYMBOL", ont = "BP",
          pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2
        )
        if (is.null(go) || !nrow(as.data.frame(go))) return(NULL)
        z <- as.data.frame(clusterProfiler::simplify(go, cutoff = 0.7))
        z$panel <- paste(tt, cl, sep = "-")
        z
      })
    })
    flat_tables <- Filter(Negate(is.null), unlist(tables, recursive = FALSE))
    if (length(flat_tables)) go_res <- do.call(rbind, flat_tables)
  }
  
  # ======================= 4. Save results =======================
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  result <- list(
    genes = gene_all,
    trajectories = split(lf, lf$tissue),
    k = k,
    p_cut = p_cut,
    scale_shape = scale_shape,
    GO = go_res
  )
  
  path <- file.path(out_dir, "time_clusters.rds")
  saveRDS(result, path)
  invisible(result)
}


# main
output_dir <- "results"
out_dir <- file.path(output_dir, "gene", "time_clusters")
se <- readRDS(file.path(output_dir, "gene_se.rds"))
protein_ttop <- extract_ttop(se)
resultList <- run_time_clusters(protein_ttop, out_dir, k = 6)
source("utils.R")
source("visualization.R")
plot_time_clusters(resultList, out_dir)