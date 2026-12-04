

# volcano plot
plot_volcano <- function(ttopList, output, fc_cut = log2(1.5), fdr_cut = 0.05,
                         n_label = 15, label_col = "gene_symbol",
                         caption = NULL, xlab = expression(log[2]~FC)) {
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  
  # Settings
  cols <- c(Down = "#3C5488", Stable = "grey75", Up = "#E64B35")
  tissue_order <- c("LV", "RV", "AT")
  time_order <- c("Day03", "Day07", "Day35", "Day63")
  time_labels <- setNames(c("Day 3", "Week 1", "Week 5", "Week 9"), time_order)
  
  # Extract differential results
  tests <- names(ttopList)
  stopifnot(length(tests) > 0, !anyDuplicated(tests))
  
  ttopList <- lapply(ttopList, function(d) {
    stopifnot(all(c("diff", "p.adj") %in% names(d)))
    d <- as.data.frame(d)
    if (!"id" %in% names(d)) d$id <- rownames(d)
    d <- d[is.finite(d$diff) & is.finite(d$p.adj) & d$p.adj >= 0 & d$p.adj <= 1, ]
    d$expression <- with(d, ifelse(p.adj < fdr_cut & diff >= fc_cut, "Up", ifelse(p.adj < fdr_cut & diff <= -fc_cut, "Down", "Stable")))
    d$expression <- factor(d$expression, levels = c("Down", "Stable", "Up"))
    d$logp <- -log10(pmax(d$p.adj, .Machine$double.xmin))
    d
  })
  
  # Unified axis limits
  all_ttop <- do.call(rbind, ttopList)
  x_max <- ceiling(max(abs(all_ttop$diff), fc_cut))
  y_max <- ceiling(max(all_ttop$logp, -log10(fdr_cut)))
  x_lim <- c(-x_max, x_max)
  y_lim <- c(0, y_max)
  
  # Plot theme
  theme_nat <- theme_classic(base_size = 7) +
    theme(axis.line = element_line(linewidth = 0.4),
          axis.ticks = element_line(linewidth = 0.4),
          axis.text = element_text(colour = "black", size = 8.5),
          axis.title = element_text(size = 9.5),
          plot.title = element_text(size = 9.5, face = "bold"),
          plot.subtitle = element_text(size = 7.5, colour = "grey30"),
          plot.margin = margin(4, 6, 4, 4),
          legend.position = "bottom", legend.title = element_blank(),
          legend.text = element_text(size = 8),
          legend.key.size = grid::unit(3.5, "mm"))
  
  # Figure caption
  cap_txt <- paste(c(caption, sprintf("Significant: adjusted P < %g and |effect| >= %.3f.", fdr_cut, fc_cut)), collapse = " ")
  cap_wrapped <- paste(strwrap(cap_txt, width = 135), collapse = "\n")
  
  # Single volcano plot
  make_volcano <- function(tst, show_y = TRUE) {
    d <- ttopList[[tst]]
    d_stable <- d[d$expression == "Stable", ]
    d_sig <- d[d$expression != "Stable", ]
    d_lab <- head(d_sig[order(d_sig$p.adj), ], n_label)
    tm <- strsplit(tst, "_")[[1]][2]
    
    ggplot(mapping = aes(x = diff, y = logp, colour = expression)) +
      geom_vline(xintercept = c(-fc_cut, fc_cut), colour = "grey40",
                 linewidth = 0.25, linetype = "dashed") +
      geom_hline(yintercept = -log10(fdr_cut), colour = "grey40",
                 linewidth = 0.25, linetype = "dashed") +
      geom_point(data = d_stable, size = 0.9, alpha = 0.6) +
      geom_point(data = d_sig, size = 1.8, alpha = 0.9) +
      geom_text_repel(data = d_lab, aes(label = .data[[label_col]]), colour = "black",
                      size = 2.5, segment.size = 0.2, segment.colour = "grey50",
                      min.segment.length = 0.1, box.padding = 0.22,
                      max.overlaps = Inf, seed = 1) +
      scale_colour_manual(values = cols, drop = FALSE, labels = c(Down = "Down", Stable = "n.s.", Up = "Up")) +
      guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.2, alpha = 1))) +
      coord_cartesian(xlim = x_lim, ylim = y_lim) +
      labs(title = unname(time_labels[tm]),
           subtitle = sprintf("Up: %d | Down: %d (tested: %d)",
                              sum(d$expression == "Up"), sum(d$expression == "Down"), nrow(d)),
           x = xlab, y = if (show_y) expression(-log[10]~adj.~italic(P)) else NULL) +
      theme_nat
  }
  
  # Assemble plots
  plots <- setNames(lapply(tissue_order, function(tt) {
    plist <- lapply(seq_along(time_order), function(i) {
      tm <- time_order[i]
      tst <- paste0(tt, "_", tm, "_HFD_vs_", tt, "_", tm, "_Ctrl")
      make_volcano(tst, show_y = (i == 1))
    })
    p <- wrap_plots(plist, nrow = 1) +
      plot_layout(guides = "collect") +
      plot_annotation(title = paste0(tt, ": HFD vs. Control across Time Points"),
                      caption = cap_wrapped,
                      theme = theme(plot.title = element_text(size = 11.5, face = "bold"),
                                    plot.caption = element_text(size = 6.5, hjust = 0,
                                                                colour = "grey25", lineheight = 1.1)))
    p & theme(legend.position = "bottom")
  }), tissue_order)
  
  # Export PDF
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  pdf(output, width = 13.5, height = 4.4, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  for (p in plots) print(p)
  invisible(plots)
}

# gsea plot
plot_gsea <- function(gseaList, output, fdr_cut = 0.05,
                      n_pathway = 12, min_contrasts = 2,
                      jaccard_cut = 0.5) {
  library(ggplot2)
  library(dplyr)
  
  tissue_order <- c("LV", "RV", "AT")
  time_order <- c("Day03", "Day07", "Day35", "Day63")
  time_labels <- setNames(
    c("Day 3", "Week 1", "Week 5", "Week 9"),
    time_order
  )
  
  # Combine GSEA results
  d <- bind_rows(lapply(names(gseaList), function(tst) {
    res <- as.data.frame(gseaList[[tst]])
    if (nrow(res) == 0) return(NULL)
    res$contrast <- tst
    res
  }))
  
  if (nrow(d) == 0) stop("No GSEA results.")
  
  # Extract tissue and time
  d$tissue <- sub("_.*$", "", d$contrast)
  d$time <- sub("^[^_]+_([^_]+)_.*$", "\\1", d$contrast)
  
  d$tissue <- factor(d$tissue, levels = tissue_order)
  d$time <- factor(d$time, levels = time_order)
  
  d <- d[!is.na(d$tissue) & !is.na(d$time), ]
  
  # Significant pathways
  sig <- d %>%
    filter(p.adjust < fdr_cut, is.finite(NES))
  
  sig$direction <- ifelse(sig$NES > 0, "Up", "Down")
  
  # Jaccard similarity
  jaccard <- function(a, b) {
    u <- union(a, b)
    if (length(u) == 0) return(0)
    length(intersect(a, b)) / length(u)
  }
  
  # Select non-redundant pathways
  select_pathways <- function(direction) {
    x <- sig[sig$direction == direction, ]
    
    candidates <- x %>%
      group_by(ID, Description) %>%
      summarise(
        n = n_distinct(contrast),
        score = max(abs(NES)),
        genes = list(
          unique(unlist(strsplit(core_enrichment, "/")))
        ),
        .groups = "drop"
      ) %>%
      filter(n >= min_contrasts) %>%
      arrange(desc(n), desc(score))
    
    selected <- character()
    gene_sets <- list()
    
    for (i in seq_len(nrow(candidates))) {
      genes <- candidates$genes[[i]]
      
      redundant <- any(vapply(
        gene_sets,
        function(g) jaccard(g, genes) >= jaccard_cut,
        logical(1)
      ))
      
      if (redundant) next
      
      selected <- c(selected, candidates$ID[i])
      gene_sets[[length(gene_sets) + 1]] <- genes
      
      if (length(selected) >= n_pathway) break
    }
    
    selected
  }
  
  # Select positive and negative pathways
  up <- select_pathways("Up")
  down <- select_pathways("Down")
  selected <- unique(c(up, down))
  
  if (length(selected) == 0) {
    stop("No pathways passed selection.")
  }
  
  # Prepare heatmap
  labels <- setNames(
    d$Description[match(selected, d$ID)],
    selected
  )
  
  h <- d[d$ID %in% selected, ]
  h$pathway <- factor(h$ID, levels = rev(selected))
  
  # Significance stars
  h$stars <- case_when(
    h$p.adjust < 0.001 ~ "***",
    h$p.adjust < 0.01  ~ "**",
    h$p.adjust < 0.05  ~ "*",
    TRUE ~ ""
  )
  
  # Mask non-significant results
  h$NES[!is.finite(h$NES) |
          is.na(h$p.adjust) |
          h$p.adjust >= fdr_cut] <- NA_real_
  
  h$stars[is.na(h$NES)] <- ""
  
  lim <- max(abs(h$NES), na.rm = TRUE)
  
  # Adaptive star colour
  h$star_colour <- ifelse(
    !is.na(h$NES) & abs(h$NES) > 0.65 * lim,
    "white", "black"
  )
  
  # Plot
  p <- ggplot(h, aes(time, pathway, fill = NES)) +
    geom_tile(
      colour = "white",
      linewidth = 0.4
    ) +
    geom_text(
      aes(label = stars),
      colour = "black",
      size = 3,
      fontface = "bold"
    ) +
    facet_grid(. ~ tissue, drop = FALSE) +
    scale_x_discrete(
      labels = time_labels,
      drop = FALSE
    ) +
    scale_y_discrete(
      labels = labels,
      drop = FALSE
    ) +
    scale_fill_gradient2(
      low = "#3C5488",
      mid = "white",
      high = "#E64B35",
      midpoint = 0,
      limits = c(-lim, lim),
      na.value = "white"
    ) +
    labs(
      x = NULL,
      y = NULL,
      fill = "NES",
      title = "GSEA: Biological Process",
      caption = sprintf(
        paste0(
          "Genes ranked by moderated t-statistic. ",
          "BH FDR: * < 0.05, ** < 0.01, *** < 0.001.\n",
          "Pathway selection: FDR < %g; minimum %d contrasts; ",
          "Jaccard < %g."
        ),
        fdr_cut, min_contrasts, jaccard_cut
      )
    ) +
    theme_minimal(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.text.y = element_text(colour = "black", size = 8),
      strip.text = element_text(face = "bold", size = 10),
      plot.title = element_text(face = "bold"),
      plot.caption = element_text(size = 7, hjust = 0)
    )
  
  # Save plot
  dir.create(
    dirname(output),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  ggsave(
    output,
    p,
    width = 12,
    height = max(4, length(selected) * 0.28 + 2)
  )
  
  invisible(p)
}


# WGCNA plot
plot_wgcna <- function(out_dir, plots = c("GO", "ME"), max_terms = 4L, fdr = 0.05, overlap = 0.5) {
  plots <- match.arg(plots, c("GO", "ME", "diet"), several.ok = TRUE)
  r <- readRDS(file.path(out_dir, "module_results.rds"))
  meta <- as.data.frame(r$metadata)
  me <- as.matrix(r$module_eigengenes)
  mods <- sub("^ME", "", colnames(me))
  stopifnot(setequal(rownames(me), rownames(meta)))
  meta <- meta[rownames(me), , drop = FALSE]
  meta$tissue <- factor(meta$tissue, levels = c("LV", "RV", "AT"))
  stopifnot(all(c("time","diet") %in% names(meta)), !anyNA(meta$tissue))
  ord <- order(meta$tissue, meta$time, meta$diet, rownames(meta))
  pal <- grDevices::colorRampPalette(c("#3C5488","white","#E64B35"))(100)
  go <- r$module_GO_enrichment
  old_go <- file.path(out_dir, "module_GO_enrichment.csv")
  if (!"module_GO_enrichment" %in% names(r) && file.exists(old_go))
    go <- read.csv(old_go, stringsAsFactors = FALSE)
  if ("GO" %in% plots) {
    stopifnot(max_terms >= 1, fdr > 0, fdr <= 1, overlap > 0, overlap <= 1)
    groups <- if (NROW(go)) split(go, as.character(go$Cluster)) else list()
    rows <- lapply(groups, function(d) {
      d <- d[is.finite(d$p.adjust) & d$p.adjust <= fdr & is.finite(d$FoldEnrichment), , drop = FALSE]
      d <- d[order(d$p.adjust, -d$Count, d$ID), , drop = FALSE]
      chosen <- integer()
      sets <- list()
      for (i in seq_len(nrow(d))) {
        genes <- unique(strsplit(as.character(d$geneID[i]), "/", fixed = TRUE)[[1]])
        similar <- vapply(sets, function(s) length(intersect(s, genes)) /
                            length(union(s, genes)) >= overlap, logical(1))
        if (any(similar)) next
        chosen <- c(chosen, i)
        sets[[length(sets) + 1L]] <- genes
        if (length(chosen) >= max_terms) break
      }
      d[chosen, , drop = FALSE]
    })
    rows <- Filter(NROW, rows)
    # Two columns of modules; page height follows the actual wrapped labels.
    cols <- c(blue="#486FA0", brown="#946948", green="#38856D", magenta="#A65091",
              red="#BF5859", turquoise="#368D98")
    wrap_term <- function(x) strwrap(as.character(x), width = 46)
    labels <- lapply(rows, function(d) lapply(d$Description, wrap_term))
    module_height <- vapply(labels, function(lines)
      .36 + sum(.16 * lengths(lines) + .18), numeric(1))
    pages <- split(names(rows), ceiling(seq_along(rows) / 6))
    row_heights <- lapply(pages, function(page)
      vapply(split(page, ceiling(seq_along(page) / 2)), function(pair)
        max(module_height[pair]) + .12, numeric(1)))
    height <- max(2.4, .75 + vapply(row_heights, sum, numeric(1)))
    grDevices::pdf(file.path(out_dir, "module_GO_paths.pdf"),
                   width = 9.4, height = height, pointsize = 10, useDingbats = FALSE)
    tryCatch({
      if (!length(rows)) {
        plot.new()
        text(.5, .5, "No GO terms passed the display criteria")
      } else {
        xmax <- max(unlist(lapply(rows, function(d) d$FoldEnrichment)))
        for (page_id in seq_along(pages)) {
          page <- pages[[page_id]]
          par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "sans")
          plot.new()
          plot.window(c(0, 9.4), c(height, 0))
          text(.20, .20, "GO biological processes by module",
               adj = 0, font = 2, cex = 1.42)
          text(.20, .44, "Bar length: fold enrichment     |     n: genes in the term",
               adj = 0, col = "grey30", cex = 1)
          tops <- .66 + c(0, cumsum(row_heights[[page_id]]))
          for (j in seq_along(page)) {
            m <- page[j]
            d <- rows[[m]]
            left <- .20 + ((j - 1) %% 2) * 4.65
            y <- tops[ceiling(j / 2)]
            colour <- if (m %in% names(cols)) cols[[m]] else m
            rect(left, y, left+.09, y+.14, col=colour, border=NA)
            text(left+.16, y+.07, toupper(m), adj=0, font=2, cex=1.05)
            y <- y+.29
            for (i in seq_len(nrow(d))) {
              for (line in labels[[m]][[i]]) {
                text(left, y, line, adj=0, cex=1.02)
                y <- y+.16
              }
              width <- 2.85 * d$FoldEnrichment[i] / xmax
              rect(left, y-.035, left+width, y+.035, col=colour, border=NA)
              text(left+3.00, y, sprintf("%.1fx   n=%d", d$FoldEnrichment[i], d$Count[i]),
                   adj=0, cex=.91, col="grey25")
              y <- y+.18
            }
          }
        }
      }
    }, finally = grDevices::dev.off())
  }
  if ("ME" %in% plots) {
    mat <- t(me[ord,,drop=FALSE])
    rownames(mat) <- mods
    anno <- meta[ord,c("tissue","time","diet"),drop=FALSE]
    anno[] <- lapply(anno,as.factor)
    lim <- max(abs(mat),.01,na.rm=TRUE)
    pheatmap::pheatmap(mat,color=pal,breaks=seq(-lim,lim,length.out=101),
                       cluster_rows=FALSE,cluster_cols=FALSE,annotation_col=anno,
                       gaps_col=head(cumsum(rle(as.character(anno$tissue))$lengths),-1),
                       border_color=NA,fontsize_col=6,angle_col="90",main="Module eigengene by sample",
                       filename=file.path(out_dir,"module_ME_by_sample.pdf"),
                       width=max(12,4+.17*ncol(mat)),height=max(6,3.5+.32*nrow(mat)))
  }
  if ("diet" %in% plots) {
    x <- r$module_contrasts
    if (all(c("tissue","duration") %in% names(x))) {
      g <- unique(x[c("contrast","tissue","duration")])
    } else {
      hfd <- sub("_vs_.*","",x$contrast)
      i <- match(hfd,meta$condition)
      stopifnot(!anyNA(i))
      g <- unique(data.frame(contrast=x$contrast,tissue=meta$tissue[i],duration=meta$time[i]))
    }
    g <- g[order(factor(g$tissue,levels=levels(meta$tissue)),g$duration),]
    eff <- adj <- matrix(NA_real_,length(mods),nrow(g),dimnames=list(mods,g$contrast))
    ij <- cbind(match(x$module,mods),match(x$contrast,g$contrast))
    eff[ij] <- x$effect; adj[ij] <- x$p.adj
    lim <- max(abs(eff),.1,na.rm=TRUE)
    labels <- paste0(mods," (n=",r$module_sizes[mods],")")
    if (NROW(go)) {
      best <- go[order(go$p.adjust),]
      idx <- match(mods,best$Cluster)
      hit <- !is.na(idx)
      labels[hit] <- paste(labels[hit],stringr::str_trunc(best$Description[idx[hit]],42),sep=" | ")
    }
    stars <- ifelse(is.na(adj),"",ifelse(adj<.001,"***",ifelse(adj<.01,"**",ifelse(adj<.05,"*",""))))
    lim <- max(0.5, ceiling(2 * lim) / 2)
    effect_ticks <- c(-lim, -lim / 2, 0, lim / 2, lim)
    effect_labels <- ifelse(
      effect_ticks == 0, "0",
      paste0(ifelse(effect_ticks > 0, "+", ""), format(effect_ticks, trim = TRUE))
    )
    hm <- pheatmap::pheatmap(
      eff,
      color = pal,
      breaks = seq(-lim, lim, length.out = length(pal) + 1L),
      legend_breaks = effect_ticks,
      legend_labels = effect_labels,
      labels_row = labels,
      labels_col = as.character(g$duration),
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      annotation_row = data.frame(Module = mods, row.names = mods),
      annotation_col = data.frame(Tissue = g$tissue, row.names = g$contrast),
      annotation_colors = list(
        Module = setNames(mods, mods),
        Tissue = c(LV = "#4DBBD5", RV = "#00A087", AT = "#EFC000")
      ),
      gaps_col = head(cumsum(rle(as.character(g$tissue))$lengths), -1),
      display_numbers = stars,
      number_color = "black",
      fontsize_number = 11,
      border_color = "white",
      annotation_names_row = FALSE,
      angle_col = "45",
      main = "Diet effect on module eigengenes (HFD vs. control)",
      silent = TRUE
    )
    
    grDevices::pdf(
      file.path(out_dir, "module_diet_effect.pdf"),
      width = 12,
      height = max(4.8, length(mods) * 0.35 + 2.7),
      useDingbats = FALSE
    )
    
    tryCatch({
      grid::grid.newpage()
      layout <- grid::grid.layout(
        nrow = 2,
        heights = grid::unit.c(grid::unit(1, "null"), grid::unit(0.62, "in"))
      )
      grid::pushViewport(grid::viewport(layout = layout))
      
      grid::pushViewport(grid::viewport(layout.pos.row = 1))
      grid::grid.draw(hm$gtable)
      grid::popViewport()
      
      grid::pushViewport(grid::viewport(layout.pos.row = 2))
      grid::grid.text(
        paste(
          "Heatmap color: HFD minus control (SD units). Blue = lower in HFD; white = zero; red = higher in HFD.",
          "BH-adjusted P across modules within each contrast: * < 0.05, ** < 0.01, *** < 0.001. No star = not significant or unavailable.",
          sep = "\n"
        ),
        x = grid::unit(0.18, "in"), y = 0.5,
        just = c("left", "center"),
        gp = grid::gpar(fontsize = 9, lineheight = 1.35)
      )
      grid::popViewport(2)
    }, finally = grDevices::dev.off())
  }
  invisible(NULL)
}
