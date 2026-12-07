test_dtu_block <- function(se, gene_col = "gene_id", block = TRUE,
                           min_if = 0.05, min_count = 10,
                           min_gene_count = 20, min_reps = 2L) {
  stopifnot(
    "counts" %in% SummarizedExperiment::assayNames(se),
    gene_col %in% names(SummarizedExperiment::rowData(se)),
    min_if >= 0, min_if <= 1, min_count > 0,
    min_gene_count > 0, min_reps >= 2
  )
  cd <- as.data.frame(SummarizedExperiment::colData(se))
  if (!"condition" %in% names(cd) || anyNA(cd$condition))
    stop("A complete condition column is required.")
  cd$condition <- droplevels(factor(cd$condition))
  groups <- levels(cd$condition)
  counts <- as.matrix(SummarizedExperiment::assay(se, "counts"))
  if (!is.numeric(counts) || any(!is.finite(counts)) || any(counts < 0))
    stop("Counts must be finite, non-negative numeric values.")
  
  # Match HFD vs Ctrl within each tissue and time point.
  hfd <- grep("_HFD$", groups, value = TRUE)
  ctrl <- sub("_HFD$", "_Ctrl", hfd)
  if (!length(hfd) || !all(ctrl %in% groups))
    stop("Each *_HFD condition must have a matching *_Ctrl condition.")
  tests <- paste0(hfd, "_vs_", ctrl)
  group_idx <- setNames(lapply(groups, function(g) which(cd$condition == g)), groups)
  
  # Validate independent biological replicates and mouse IDs.
  mouse <- NULL
  if (block) {
    if (!"mouse" %in% names(cd) || anyNA(cd$mouse) ||
        any(!nzchar(as.character(cd$mouse))))
      stop("Blocking requires complete, globally unique mouse IDs.")
    mouse <- droplevels(factor(cd$mouse))
    if (!anyDuplicated(mouse))
      stop("No repeated samples per mouse; use block = FALSE.")
    if (any(vapply(group_idx, function(j) anyDuplicated(mouse[j]) > 0L, logical(1))))
      stop("Multiple samples from one mouse within a condition; check technical replicates.")
    n_reps <- vapply(group_idx, function(j) length(unique(mouse[j])), integer(1))
  } else {
    n_reps <- lengths(group_idx)
  }
  if (any(n_reps < min_reps))
    stop("Insufficient replicates: ", paste(names(n_reps)[n_reps < min_reps], collapse = ", "))
  
  # Use safe internal column names for the design and contrasts.
  design <- stats::model.matrix(~ 0 + condition, data = cd)
  colnames(design) <- paste0("group", seq_along(groups))
  if (qr(design)$rank < ncol(design))
    stop("The design matrix is not full rank.")
  if (nrow(design) <= ncol(design) + 1L)
    stop("Insufficient residual degrees of freedom.")
  cm <- matrix(0, ncol(design), length(tests),
               dimnames = list(colnames(design), tests))
  for (i in seq_along(tests)) {
    cm[match(hfd[i], groups), i] <- 1
    cm[match(ctrl[i], groups), i] <- -1
  }
  
  # Set library sizes and normalization factors before filtering.
  lib_size <- if ("librarysize" %in% names(cd)) cd$librarysize else colSums(counts)
  if (!is.numeric(lib_size) || any(!is.finite(lib_size)) || any(lib_size <= 0))
    stop("Library sizes must be finite and positive.")
  y <- edgeR::DGEList(counts = counts, lib.size = lib_size)
  if ("normfactor" %in% names(cd)) {
    nf <- cd$normfactor
    if (!is.numeric(nf) || any(!is.finite(nf)) || any(nf <= 0))
      stop("Normalization factors must be finite and positive.")
    y$samples$norm.factors <- nf / exp(mean(log(nf)))
  } else {
    y <- edgeR::calcNormFactors(y)
  }
  
  # Remove transcripts without valid gene IDs.
  gid <- as.character(SummarizedExperiment::rowData(se)[[gene_col]])
  valid <- !is.na(gid) & nzchar(trimws(gid))
  if (!any(valid)) stop("No valid gene IDs.")
  se <- se[valid, ]
  y <- y[valid, , keep.lib.sizes = TRUE]
  counts <- counts[valid, , drop = FALSE]
  gid <- gid[valid]
  
  # Calculate IF using all transcripts assigned to each gene.
  gene_counts <- rowsum(counts, group = gid, reorder = FALSE)
  gene_tot <- gene_counts[match(gid, rownames(gene_counts)), , drop = FALSE]
  if_mat <- counts / pmax(gene_tot, 1)
  if_mat[gene_tot == 0] <- NA_real_
  
  # Require count and IF support in >= min_reps samples in at least one group.
  supported <- counts >= min_count & gene_tot >= min_gene_count &
    !is.na(if_mat) & if_mat >= min_if
  supported[is.na(supported)] <- FALSE
  keep_tx <- Reduce(`|`, lapply(group_idx, function(j) {
    rowSums(supported[, j, drop = FALSE]) >= min_reps
  }))
  keep <- keep_tx & ave(as.integer(keep_tx), gid, FUN = sum) >= 2L
  if (!any(keep)) stop("No multi-isoform genes remain after filtering.")
  se <- se[keep, ]
  y <- y[keep, , keep.lib.sizes = TRUE]
  gid <- gid[keep]
  if_mat <- if_mat[keep, , drop = FALSE]
  message(sprintf("DTU retained %d transcripts across %d genes",
                  nrow(se), length(unique(gid))))
  
  # Fit voom with optional within-mouse correlation.
  v <- limma::voom(y, design, plot = FALSE)
  rho <- NA_real_
  if (block) {
    rho <- limma::duplicateCorrelation(v, design, block = mouse)$consensus.correlation
    if (!is.finite(rho)) stop("Failed to estimate within-mouse correlation.")
    v <- limma::voom(y, design, block = mouse, correlation = rho, plot = FALSE)
    rho <- limma::duplicateCorrelation(v, design, block = mouse)$consensus.correlation
    if (!is.finite(rho)) stop("Failed to re-estimate within-mouse correlation.")
    fit <- limma::lmFit(v, design, block = mouse, correlation = rho)
  } else {
    fit <- limma::lmFit(v, design)
  }
  fit2 <- limma::contrasts.fit(fit, cm)
  
  # Track row IDs because diffSplice reorders transcripts.
  tx_key <- paste0("tx_", seq_len(nrow(se)))
  fit2$genes <- data.frame(GeneID = gid, TxRowID = tx_key)
  ds <- limma::diffSplice(fit2, geneid = "GeneID", exonid = "TxRowID",
                          robust = TRUE, verbose = FALSE)
  idx <- match(tx_key, ds$genes$TxRowID)
  stopifnot(!anyNA(idx))
  
  safe_mean <- function(x) {
    ans <- rowMeans(x, na.rm = TRUE)
    ans[!is.finite(ans)] <- NA_real_
    ans
  }
  rd <- SummarizedExperiment::rowData(se)
  gene_res_list <- setNames(vector("list", length(tests)), tests)
  
  for (i in seq_along(tests)) {
    tst <- tests[i]
    if_case <- safe_mean(if_mat[, group_idx[[hfd[i]]], drop = FALSE])
    if_ctrl <- safe_mean(if_mat[, group_idx[[ctrl[i]]], drop = FALSE])
    
    # Gene-level Simes tests with BH correction.
    g_tab <- limma::topSplice(ds, coef = i, test = "simes", number = Inf, FDR = 1)
    g_tab$contrast <- tst
    gene_res_list[[tst]] <- g_tab
    gene_fdr <- g_tab$FDR[match(gid, g_tab$GeneID)]
    
    # Transcript-level BH correction across all retained transcripts per contrast.
    tx_pval <- ds$p.value[idx, i]
    tx_fdr <- stats::p.adjust(tx_pval, method = "BH")
    values <- list(
      IF_case = if_case, IF_ctrl = if_ctrl, diff = if_case - if_ctrl,
      logFC_dev = ds$coefficients[idx, i], t = ds$t[idx, i],
      p.val = tx_pval, gene_FDR = gene_fdr, tx_FDR = tx_fdr, p.adj = tx_fdr
    )
    for (nm in names(values)) rd[[paste0(tst, "_", nm)]] <- values[[nm]]
  }
  
  # Preserve Bambu labels and store results.
  id_vec <- if ("TXNAME" %in% names(rd)) {
    as.character(rd$TXNAME)
  } else if (!is.null(rownames(se))) {
    rownames(se)
  } else {
    rep(NA_character_, nrow(se))
  }
  rd$is_bambu <- !is.na(id_vec) & grepl("^Bambu", id_vec)
  SummarizedExperiment::rowData(se) <- rd
  SummarizedExperiment::assay(se, "IF") <- if_mat
  meta <- S4Vectors::metadata(se)
  meta$dtu_gene_summary <- gene_res_list
  meta$within_mouse_correlation <- rho
  meta$dtu_settings <- list(
    block = block, min_if = min_if, min_count = min_count,
    min_gene_count = min_gene_count, min_reps = min_reps,
    transcript_adjustment = "BH across transcripts within each contrast",
    limma_version = as.character(utils::packageVersion("limma"))
  )
  S4Vectors::metadata(se) <- meta
  se
}

out_dir <- "results"
se <- readRDS(file.path(out_dir, "transcript_se.rds"))
se <- test_dtu_block(se)
saveRDS(se, file.path(out_dir, "dtu_se.rds"))

source("utils.R")
ttop_dtu <- extract_ttop(se)

source("visualization.R")
plot_volcano(
  ttop_dtu,
  out_dir = file.path(out_dir, "DTU"),
  fc_cut = 0.1,
  fdr_cut = 0.05,
  label_col = "gene_symbol",
  sublabel_col = "id",
  status_col = "is_bambu",
  xlab = expression(Delta~Isoform~Fraction~(Delta*IF))
)


library(SummarizedExperiment)
library(ggplot2)

plot_dtu_time <- function(
    se, contrasts, select_time = "Day03", gene_col = "gene_symbol",
    fdr_cut = 0.05, dif_cut = 0.10, out_dir = "results/DTU_time",
    per_page = 6L
) {
  stopifnot(
    "IF" %in% assayNames(se),
    "condition" %in% names(colData(se)),
    !is.null(names(contrasts)),
    !anyDuplicated(names(contrasts)),
    select_time %in% names(contrasts),
    per_page >= 1
  )
  rd <- as.data.frame(rowData(se))
  cd <- as.data.frame(colData(se))
  times <- names(contrasts)
  needed <- c(paste0(contrasts, "_diff"), paste0(contrasts, "_p.adj"))
  missing <- setdiff(needed, names(rd))
  if (length(missing))
    stop("Missing result columns: ", paste(missing, collapse = ", "))
  
  # Select early DTU transcripts using both FDR and effect size.
  ref <- contrasts[[select_time]]
  q <- rd[[paste0(ref, "_p.adj")]]
  d <- rd[[paste0(ref, "_diff")]]
  selected <- which(is.finite(q) & is.finite(d) &
                      q < fdr_cut & abs(d) >= dif_cut)
  if (!length(selected)) stop("No transcripts pass the selection thresholds.")
  selected <- selected[order(d[selected], decreasing = TRUE)]
  
  # Create unique transcript labels.
  tx <- if ("TXNAME" %in% names(rd)) {
    as.character(rd$TXNAME)
  } else if (!is.null(rownames(se))) {
    rownames(se)
  } else {
    paste0("tx_", seq_len(nrow(se)))
  }
  bad <- is.na(tx) | !nzchar(tx)
  tx[bad] <- paste0("tx_", which(bad))
  symbol <- if (gene_col %in% names(rd)) {
    as.character(rd[[gene_col]])
  } else {
    rep(NA_character_, nrow(se))
  }
  labels <- tx[selected]
  has_symbol <- !is.na(symbol[selected]) & nzchar(symbol[selected])
  labels[has_symbol] <- paste(
    symbol[selected][has_symbol], labels[has_symbol], sep = " | "
  )
  labels <- make.unique(labels)
  
  # Collect all time points, including non-significant results.
  heat <- do.call(rbind, lapply(seq_along(contrasts), function(i) {
    tst <- contrasts[[i]]
    delta <- rd[[paste0(tst, "_diff")]][selected]
    fdr <- rd[[paste0(tst, "_p.adj")]][selected]
    data.frame(
      transcript = labels, time = times[i],
      delta_IF = delta, FDR = fdr,
      mark = ifelse(is.finite(fdr) & fdr < fdr_cut, "*", "")
    )
  }))
  heat$time <- factor(heat$time, levels = times)
  heat$transcript <- factor(heat$transcript, levels = rev(labels))
  lim <- max(abs(heat$delta_IF[is.finite(heat$delta_IF)]))
  if (!is.finite(lim) || lim == 0) lim <- 0.1
  
  p_heat <- ggplot(heat, aes(time, transcript, fill = delta_IF)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = mark), size = 5) +
    scale_fill_gradient2(
      low = "#3B5790", mid = "white", high = "#E65B45",
      midpoint = 0, limits = c(-lim, lim), na.value = "grey85",
      name = expression(Delta * IF)
    ) +
    labs(
      title = paste0("DTU candidates selected at ", select_time),
      subtitle = "HFD minus Ctrl; no row scaling",
      x = NULL, y = NULL,
      caption = paste0("* Transcript BH FDR < ", fdr_cut,
                       "; grey = missing estimate")
    ) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank())
  
  # Extract sample-level IF; preserve missing values as NA.
  if_mat <- as.matrix(assay(se, "IF"))
  points <- do.call(rbind, lapply(seq_along(contrasts), function(i) {
    pair <- strsplit(contrasts[[i]], "_vs_", fixed = TRUE)[[1]]
    if (length(pair) != 2L)
      stop("Each contrast must have the form HFD_condition_vs_Ctrl_condition.")
    if (!all(pair %in% as.character(cd$condition)))
      stop("Conditions not found for contrast: ", contrasts[[i]])
    
    samples <- which(as.character(cd$condition) %in% pair)
    diet <- ifelse(as.character(cd$condition[samples]) == pair[1], "HFD", "Ctrl")
    mouse <- if ("mouse" %in% names(cd)) {
      as.character(cd$mouse[samples])
    } else {
      colnames(se)[samples]
    }
    data.frame(
      transcript = rep(labels, times = length(samples)),
      time = times[i],
      diet = rep(diet, each = length(selected)),
      mouse = rep(mouse, each = length(selected)),
      IF = as.vector(if_mat[selected, samples, drop = FALSE])
    )
  }))
  points$time <- factor(points$time, levels = times)
  points$diet <- factor(points$diet, levels = c("Ctrl", "HFD"))
  points$transcript <- factor(points$transcript, levels = labels)
  
  # Plot every mouse; lines connect group means, not individual mice.
  pages <- split(labels, ceiling(seq_along(labels) / per_page))
  point_plots <- lapply(pages, function(page_labels) {
    dat <- points[as.character(points$transcript) %in% page_labels, ]
    dat$transcript <- factor(as.character(dat$transcript), levels = page_labels)
    observed <- dat[is.finite(dat$IF), ]
    means <- if (nrow(observed)) {
      aggregate(IF ~ transcript + time + diet, data = observed, FUN = mean)
    } else {
      observed[, c("transcript", "time", "diet", "IF")]
    }
    
    ggplot(dat, aes(time, IF, color = diet)) +
      geom_point(
        aes(shape = diet),
        position = position_jitterdodge(
          jitter.width = 0.12, jitter.height = 0,
          dodge.width = 0.45, seed = 1
        ),
        size = 2, alpha = 0.85, na.rm = TRUE
      ) +
      geom_line(
        data = means, aes(group = diet),
        position = position_dodge(width = 0.45),
        linewidth = 0.5
      ) +
      geom_point(
        data = means, aes(group = diet),
        position = position_dodge(width = 0.45),
        shape = 95, size = 7
      ) +
      facet_wrap(~ transcript, ncol = 2, labeller = label_wrap_gen(width = 38)) +
      scale_color_manual(values = c(Ctrl = "#4676A9", HFD = "#DC6548")) +
      scale_y_continuous(breaks = seq(0, 1, 0.25)) +
      coord_cartesian(ylim = c(0, 1)) +
      labs(
        x = NULL, y = "Isoform fraction",
        color = "Diet", shape = "Diet",
        caption = "Points: individual mice; bars/lines: group means. Missing IF omitted."
      ) +
      theme_bw(base_size = 11) +
      theme(
        legend.position = "top",
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95")
      )
  })
  
  # Export figures and plotting data.
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(out_dir, "delta_IF_heatmap.png"), p_heat,
         width = 9, height = max(4, 0.32 * length(selected) + 2), dpi = 300)
  for (i in seq_along(point_plots)) {
    ggsave(
      file.path(out_dir, sprintf("sample_IF_%02d.png", i)),
      point_plots[[i]], width = 10,
      height = 3 * ceiling(length(pages[[i]]) / 2) + 1, dpi = 300
    )
  }
  write.csv(heat, file.path(out_dir, "delta_IF_data.csv"), row.names = FALSE)
  write.csv(points, file.path(out_dir, "sample_IF_data.csv"), row.names = FALSE)
  print(p_heat)
  for (p in point_plots) print(p)
  invisible(list(heatmap = p_heat, sample_plots = point_plots,
                 heatmap_data = heat, sample_data = points))
}

se <- readRDS("results/dtu_se.rds")

# Inspect available contrast names.
sub("_diff$", "", grep("_diff$", names(rowData(se)), value = TRUE))

# Replace these values with the exact contrast names in your results.
# Names on the left determine the chronological plotting order.
contrasts <- c(
  Day03 = "AT_Day03_HFD_vs_AT_Day03_Ctrl",
  Day07 = "AT_Day07_HFD_vs_AT_Day07_Ctrl",
  Day35 = "AT_Day35_HFD_vs_AT_Day35_Ctrl",
  Day63 = "AT_Day63_HFD_vs_AT_Day63_Ctrl"
)

plots <- plot_dtu_time(
  se, contrasts,
  select_time = "Day03",
  gene_col = "gene_symbol",
  out_dir = "results/DTU_time/AT"
)