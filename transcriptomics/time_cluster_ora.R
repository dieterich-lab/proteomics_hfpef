run_time_clusters <- function(ttopList, out_dir, k=4, p_cut=0.01, scale_shape=FALSE, run_go=TRUE) {
  time_levels <- c("Day 3", "Week 1", "Week 5", "Week 9")
  tissue_levels <- c("LV", "RV", "AT")
  time_map <- setNames(time_levels, c("Day03", "Day07", "Day35", "Day63"))
  parse_contrast <- function(cn) {
    tissue <- sub("_.*$", "", cn)
    time <- sub("^[^_]+_([^_]+)_.*$", "\\1", cn)
    data.frame(
      contrast = cn,
      tissue = factor(tissue, levels = tissue_levels),
      time = factor(unname(time_map[time]), levels = time_levels)
    )
  }
  # ======================= 1. Prepare long table =======================
  long <- do.call(rbind, lapply(names(ttopList), function(nm) {
    x <- ttopList[[nm]]
    stopifnot(all(c("id", "gene_symbol", "diff", "p.val") %in% names(x)))
    g <- sub(";.*", "", as.character(x$gene_symbol))
    data.frame(
      contrast = nm,
      id = as.character(x$id),
      gene = g,
      log2FC = x$diff,
      p.val = x$p.val,
      stringsAsFactors = FALSE
    )
  }))
  long <- merge(long, parse_contrast(names(ttopList)), by = "contrast")
  long <- long[!is.na(long$tissue) & !is.na(long$time),]
  # ======================= 2. Trajectory clustering =======================
  eligible <- unique(long$id[is.finite(long$p.val) & long$p.val < p_cut])
  gene_out <- list()
  for (tt in tissue_levels) {
    dd <- long[long$tissue == tt & long$id %in% eligible &
                 !is.na(long$id) & nzchar(long$id), ]
    if (!nrow(dd)) next
    fc <- tapply(dd$log2FC, list(dd$id, dd$time), mean)
    fc <- fc[rowSums(is.finite(fc)) == length(time_levels), , drop = FALSE]
    if (!nrow(fc)) next
    gene_out[[tt]] <- data.frame(tissue = tt, id = rownames(fc),
                                 gene = dd$gene[match(rownames(fc), dd$id)], fc, check.names = FALSE)
  }
  if (!length(gene_out)) stop("No complete trajectories passed the gene filter.")
  gene_all <- do.call(rbind, gene_out)
  fc <- as.matrix(gene_all[, time_levels])
  mat <- fc
  if (scale_shape) {
    mat <- t(scale(t(fc)))
    mat[!is.finite(mat)] <- 0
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
  lf <- reshape(gene_all, idvar = c("tissue", "id"), varying = list(time_levels), v.names = "log2FC",
                times = time_levels, timevar = "time", direction = "long")
  lf$time <- factor(lf$time, levels = time_levels)
  lf_list <- split(lf, lf$tissue)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  result <- list(genes = gene_all, trajectories = lf_list, k = k,
                 p_cut = p_cut, scale_shape = scale_shape,
                 go = data.frame(), go_status = if (run_go) "pending" else "disabled")
  path <- file.path(out_dir, "time_clusters.rds")
  save_result <- function(x) {
    tmp <- tempfile(tmpdir = out_dir)
    on.exit(unlink(tmp))
    saveRDS(x, tmp)
    if (!file.rename(tmp, path)) stop("Could not save ", path)
  }
  save_result(result)
  write.csv(gene_all, file.path(out_dir, "gene_trajectory_clusters.csv"), row.names = FALSE)
  if (run_go) {
    clean <- function(x) {
      x <- trimws(sub(";.*", "", as.character(x)))
      unique(x[!is.na(x) & nzchar(x)])
    }
    bg <- lapply(ttopList, function(x) {
      stopifnot("gene_symbol" %in% names(x))
      clean(x$gene_symbol)
    })
    tissue_of <- toupper(sub("_.*", "", sub("^HFD_", "", names(ttopList))))
    stopifnot(all(tissue_of %in% tissue_levels))
    tables <- list()
    for (tt in tissue_levels) {
      genes <- gene_all[gene_all$tissue == tt, , drop = FALSE]
      universe <- unique(unlist(bg[tissue_of == tt], use.names = FALSE))
      for (cl in unique(as.character(genes$cluster))) {
        members <- intersect(clean(genes$gene[genes$cluster == cl]), universe)
        if (!length(members)) next
        go <- clusterProfiler::enrichGO(members, universe = universe,
                                        OrgDb = org.Mm.eg.db::org.Mm.eg.db, keyType = "SYMBOL", ont = "BP",
                                        pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
        if (is.null(go) || !nrow(as.data.frame(go))) next
        z <- as.data.frame(clusterProfiler::simplify(go, cutoff = 0.7))
        z$panel <- paste(tt, cl, sep = "-")
        tables[[z$panel[1]]] <- z
      }
    }
    
    result$go <- if (length(tables)) do.call(rbind, tables) else data.frame()
    result$go_status <- "complete"
    save_result(result)
  }
  invisible(path)
}


# Enrich the tissue subsets of the existing shared clusters.
plot_time_clusters <- function(result_file, out_dir = dirname(result_file), top_n = 3L) {
  library(ggplot2)
  r <- readRDS(result_file)
  g <- r$genes
  tissues <- c("LV", "RV", "AT")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!"go" %in% names(r)) stop("This older RDS lacks tissue-specific GO. Use tissue_cluster_plot_data.rds or regenerate time_clusters.rds.")
  go <- r[["go"]]
  if (is.null(go) || !nrow(go)) stop("No tissue-specific GO terms available for this plot.")
  stopifnot(length(top_n) == 1, top_n >= 1)
  panels <- unique(paste(g$tissue, g$cluster, sep = "-"))
  panels <- panels[panels %in% go$panel]
  panels <- panels[order(match(sub("-.*", "", panels), tissues),
                         as.integer(sub(".*-C", "", panels)))]
  go <- go[order(match(go$panel, panels), go$p.adjust, -go$Count), ]
  ids <- unique(unlist(lapply(panels, function(p) head(go$ID[go$panel == p], top_n))))
  go <- go[go$ID %in% ids, ]
  go$row <- match(go$ID, rev(ids))
  go$x <- match(go$panel, panels)
  go$ratio <- vapply(strsplit(as.character(go$GeneRatio), "/", fixed = TRUE),
                     function(x) as.numeric(x[1]) / as.numeric(x[2]), numeric(1))
  d <- do.call(rbind, r$trajectories)
  d$panel <- paste(d$tissue, d$cluster, sep = "-")
  d <- d[d$panel %in% panels, ]
  d$x <- match(d$panel, panels) + seq(-0.36, 0.36, length.out = 4)[as.integer(d$time)]
  bars <- data.frame(x = seq_along(panels), tissue = sub("-.*", "", panels))
  count <- as.integer(table(paste(g$tissue, g$cluster, sep = "-"))[panels])
  total <- as.integer(table(g$tissue)[bars$tissue])
  labs_x <- sprintf("%s\n%d/%d (%.0f%%)", panels, count, total, 100 * count / total)
  xs <- scale_x_continuous(limits = c(0.5, length(panels) + 0.5), expand = c(0, 0))
  base <- theme_classic(base_size = 10)
  spark <- ggplot(d, aes(x, log2FC, group = panel)) + xs +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey70") +
    stat_summary(fun = mean, geom = "line", colour = "#E64B35") +
    stat_summary(fun = mean, geom = "point", colour = "#E64B35", size = 1.6) +
    labs(x = NULL, y = expression(Mean~log[2]~FC), title = "Trajectory patterns and enriched biological processes",
         subtitle = "Time points within each column: Day 3, Week 1, Week 5, Week 9") +
    base + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  terms <- go$Description[match(rev(ids), go$ID)]
  labels_y <- vapply(terms, function(s) paste(strwrap(s, 36), collapse = "\n"), character(1))
  dots <- ggplot(go, aes(x, row, size = ratio, fill = pmax(p.adjust, .Machine$double.xmin))) +
    geom_point(shape = 21, colour = "grey20", stroke = 0.4) +
    scale_fill_gradient(low = "#54278F", high = "#EFEDF5", trans = "log10", name = "BH adjusted P") +
    scale_size_area(max_size = 8, name = "Gene ratio", labels = scales::label_percent()) +
    scale_x_continuous(limits = xs$limits, expand = c(0, 0), breaks = bars$x, labels = labs_x) +
    scale_y_continuous(breaks = seq_along(ids), labels = labels_y, limits = c(0.5, length(ids)+0.5)) +
    labs(x = NULL, y = NULL) + base + theme(axis.text.x = element_text(size = 8))
  banner <- ggplot(bars, aes(x, 1, fill = tissue)) + xs +
    geom_tile(width = 0.99) + geom_text(aes(label = tissue), colour = "white", fontface = "bold") +
    scale_fill_manual(values = c(LV="#E64B35", RV="#4DBBD5", AT="#00A087"), guide = "none") +
    theme_void()
  plots <- lapply(list(spark, dots, banner), ggplotGrob)
  widths <- do.call(grid::unit.pmax, lapply(plots, function(z) z$widths))
  height <- max(5.5, 2.8 + sum(lengths(strsplit(labels_y, "\n"))) * 0.23)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out_dir, "tissue_cluster_GO.pdf")
  pdf(path, width = max(10, 4.8 + length(panels) * 1.05), height = height, useDingbats = FALSE)
  on.exit(dev.off())
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 1,
                                                               heights = grid::unit(c(1.45, height - 1.85, 0.4), "null"))))
  for (i in seq_along(plots)) {
    plots[[i]]$widths <- widths
    grid::pushViewport(grid::viewport(layout.pos.row = i))
    grid::grid.draw(plots[[i]])
    grid::popViewport()
  }
  invisible(path)
}

output_dir <- "results"
out_dir <- file.path(output_dir, "protein", "time_clusters")
se <- readRDS(file.path(output_dir, "protein_se.rds"))
source("utils.R")
protein_ttop <- extract_ttop(se)
result_file <- run_time_clusters(protein_ttop, out_dir, k = 4)
plot_time_clusters(result_file)