

# volcano plot
plot_volcano <- function(ttopList, out_dir, 
                         fc_cut = log2(1.5), fdr_cut = 0.05, n_label = 10, 
                         label_col = "gene_symbol", sublabel_col = NULL,
                         status_col = NULL, status_labels = c("Annotated", "Bambu"),
                         caption = NULL, xlab = expression(log[2]~FC)) {
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  
  stopifnot(is.character(out_dir), length(out_dir) == 1L, nzchar(out_dir))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  cols <- c(Down = "#3C5488", Stable = "grey75", Up = "#E64B35")
  tissue_order <- c("LV", "RV", "AT")
  time_order <- c("Day03", "Day07", "Day35", "Day63")
  
  tests <- names(ttopList)
  stopifnot(length(tests) > 0, !anyDuplicated(tests))
  
  use_status <- !is.null(status_col)
  use_sublabel <- !is.null(sublabel_col)
  
  ttopList <- lapply(ttopList, function(d) {
    stopifnot(all(c("diff", "p.adj", label_col) %in% names(d)))
    d <- as.data.frame(d)
    if (!"id" %in% names(d)) d$id <- rownames(d)
    d <- d[is.finite(d$diff) & is.finite(d$p.adj) & d$p.adj >= 0 & d$p.adj <= 1, ]
    d$expression <- with(d, ifelse(p.adj < fdr_cut & diff >= fc_cut, "Up",
                                   ifelse(p.adj < fdr_cut & diff <= -fc_cut, "Down", "Stable")))
    d$expression <- factor(d$expression, levels = c("Down", "Stable", "Up"))
    d$logp <- -log10(pmax(d$p.adj, .Machine$double.xmin))
    
    main_lab <- as.character(d[[label_col]])
    na_idx <- is.na(main_lab) | !nzchar(trimws(main_lab))
    main_lab[na_idx] <- as.character(d$id[na_idx])
    
    if (use_sublabel) {
      stopifnot(sublabel_col %in% names(d))
      sub_lab <- as.character(d[[sublabel_col]])
      has_sub <- !is.na(sub_lab) & nzchar(trimws(sub_lab)) & (sub_lab != main_lab)
      d$.pt_label <- ifelse(has_sub, paste0(main_lab, "\n", sub_lab), main_lab)
    } else {
      d$.pt_label <- main_lab
    }
    
    if (use_status) {
      stopifnot(status_col %in% names(d))
      is_hollow <- as.logical(d[[status_col]])
      is_hollow[is.na(is_hollow)] <- FALSE
      d$.pt_status <- factor(ifelse(is_hollow, status_labels[2], status_labels[1]),
                             levels = status_labels)
      d$.pt_fill <- ifelse(is_hollow, "white", cols[as.character(d$expression)])
    } else {
      d$.pt_status <- factor(status_labels[1], levels = status_labels)
      d$.pt_fill <- cols[as.character(d$expression)]
    }
    d
  })
  
  all_ttop <- do.call(rbind, ttopList)
  x_max <- ceiling(max(abs(all_ttop$diff), fc_cut))
  y_max <- ceiling(max(all_ttop$logp, -log10(fdr_cut)))
  x_lim <- c(-x_max, x_max)
  y_lim <- c(0, y_max)
  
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
  
  cap_txt <- paste(c(caption, sprintf("Significant: adjusted P < %g and |effect| >= %.3f.", fdr_cut, fc_cut)), collapse = " ")
  cap_wrapped <- paste(strwrap(cap_txt, width = 135), collapse = "\n")
  
  make_volcano <- function(tst, show_y = TRUE) {
    d <- ttopList[[tst]]
    d_stable <- d[d$expression == "Stable", ]
    d_sig <- d[d$expression != "Stable", ]
    d_stable_solid <- d_stable[d_stable$.pt_status == status_labels[1], ]
    d_stable_hollow <- d_stable[d_stable$.pt_status == status_labels[2], ]
    d_sig_solid <- d_sig[d_sig$.pt_status == status_labels[1], ]
    d_sig_hollow <- d_sig[d_sig$.pt_status == status_labels[2], ]
    d_lab <- head(d_sig[order(d_sig$p.adj), ], n_label)
    tm <- strsplit(tst, "_")[[1]][2]
    
    p <- ggplot(mapping = aes(x = diff, y = logp)) +
      geom_vline(xintercept = c(-fc_cut, fc_cut), colour = "grey40", linewidth = 0.25, linetype = "dashed") +
      geom_hline(yintercept = -log10(fdr_cut), colour = "grey40", linewidth = 0.25, linetype = "dashed") +
      geom_point(data = d_stable_solid, aes(colour = expression, fill = .pt_fill),
                 shape = 21, size = 0.9, stroke = 0.1, alpha = 0.5) +
      geom_point(data = d_stable_hollow, aes(colour = expression),
                 shape = 21, fill = "white", size = 1.3, stroke = 0.5, alpha = 0.85) +
      geom_point(data = d_sig_solid, aes(colour = expression, fill = .pt_fill),
                 shape = 21, size = 1.8, stroke = 0.2, alpha = 0.9) +
      geom_point(data = d_sig_hollow, aes(colour = expression),
                 shape = 21, fill = "white", size = 2.2, stroke = 0.75, alpha = 0.95) +
      geom_text_repel(data = d_lab, aes(label = .pt_label), colour = "black",
                      size = if (use_sublabel) 2.15 else 2.5, lineheight = 0.88,
                      segment.size = 0.2, segment.colour = "grey50",
                      min.segment.length = 0.1, box.padding = 0.24,
                      max.overlaps = Inf, seed = 1) +
      scale_colour_manual(values = cols, drop = FALSE, labels = c(Down = "Down", Stable = "n.s.", Up = "Up")) +
      scale_fill_identity() +
      scale_discrete_identity(aesthetics = "stroke") +
      guides(colour = guide_legend(nrow = 1, override.aes = list(shape = 21, fill = cols, size = 2.2, alpha = 1))) +
      coord_cartesian(xlim = x_lim, ylim = y_lim) +
      labs(title = tm,
           subtitle = sprintf("Up: %d | Down: %d (tested: %d)",
                              sum(d$expression == "Up"), sum(d$expression == "Down"), nrow(d)),
           x = xlab, y = if (show_y) expression(-log[10]~adj.~italic(P)) else NULL) +
      theme_nat
    
    if (use_status) {
      p <- p +
        geom_point(data = d[0, ], aes(shape = .pt_status), colour = "grey30", fill = "white") +
        scale_shape_manual(
          values = setNames(c(16, 21), status_labels),
          drop = FALSE,
          guide = guide_legend(nrow = 1, override.aes = list(size = 2.2, colour = "grey25", fill = c("grey25", "white"), stroke = 0.6))
        )
    }
    p
  }
  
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
                                    plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey25", lineheight = 1.1)))
    p & theme(legend.position = "bottom")
  }), tissue_order)
  
  pdf(file.path(out_dir, "volcano.pdf"), width = 13.5, height = 4.4, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  for (p in plots) print(p)
  invisible(plots)
}

# gsea plot
plot_gsea <- function(gseaList, output, 
                      fdr_cut = 0.05, n_pathway = 12, min_contrasts = 2,
                      jaccard_cut = 0.5, cluster_method = "complete", dist_method = "euclidean") {
  library(ggplot2)
  library(ggdendro)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  
  tissue_order <- c("LV", "RV", "AT")
  time_order <- c("Day03", "Day07", "Day35", "Day63")
  
  # 1. Combine GSEA results
  d <- bind_rows(lapply(names(gseaList), function(tst) {
    res <- as.data.frame(gseaList[[tst]])
    if (nrow(res) == 0) return(NULL)
    res$contrast <- tst
    res
  }))
  
  if (nrow(d) == 0) stop("No GSEA results.")
  
  # 2. Extract tissue and time
  d$tissue <- sub("_.*$", "", d$contrast)
  d$time <- sub("^[^_]+_([^_]+)_.*$", "\\1", d$contrast)
  
  d$tissue <- factor(d$tissue, levels = tissue_order)
  d$time <- factor(d$time, levels = time_order)
  
  d <- d[!is.na(d$tissue) & !is.na(d$time), ]
  
  # 3. Significant pathways
  sig <- d %>%
    filter(p.adjust < fdr_cut, is.finite(NES))
  
  sig$direction <- ifelse(sig$NES > 0, "Up", "Down")
  
  # Jaccard similarity
  jaccard <- function(a, b) {
    u <- union(a, b)
    if (length(u) == 0) return(0)
    length(intersect(a, b)) / length(u)
  }
  
  # 4. Select non-redundant pathways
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
  
  up <- select_pathways("Up")
  down <- select_pathways("Down")
  selected <- unique(c(up, down))
  
  if (length(selected) == 0) {
    stop("No pathways passed selection.")
  }
  
  # 5. Prepare heatmap data
  h <- d[d$ID %in% selected, ]
  h$NES[!is.finite(h$NES)] <- NA_real_
  
  # 6. Hierarchical clustering
  mat_df <- h %>%
    dplyr::select(ID, tissue, time, NES) %>%
    tidyr::unite("col_id", tissue, time, sep = "_") %>%
    tidyr::pivot_wider(names_from = col_id, values_from = NES, values_fill = 0)
  
  mat <- as.matrix(mat_df[, -1, drop = FALSE])
  rownames(mat) <- mat_df$ID
  
  if (nrow(mat) >= 2) {
    hc <- hclust(dist(mat, method = dist_method), method = cluster_method)
    ordered_ids <- hc$labels[hc$order]
    
    dend_data <- dendro_data(hc, type = "rectangle")
    seg_df <- segment(dend_data)
    max_h <- max(c(seg_df$y, seg_df$yend), na.rm = TRUE)
    if (!is.finite(max_h) || max_h == 0) max_h <- 1
    
    p_dend <- ggplot(seg_df) +
      geom_segment(aes(x = -y, y = x, xend = -yend, yend = xend), linewidth = 0.4) +
      scale_x_continuous(limits = c(-max_h * 1.05, 0), expand = c(0, 0)) +
      scale_y_continuous(limits = c(0.5, nrow(mat) + 0.5), expand = c(0, 0)) +
      theme_void() +
      theme(plot.margin = margin(5, 0, 5, 2))
  } else {
    ordered_ids <- selected
    p_dend <- NULL
  }
  
  labels <- setNames(
    d$Description[match(ordered_ids, d$ID)],
    ordered_ids
  )
  
  h$pathway <- factor(h$ID, levels = ordered_ids)
  
  # Significance stars
  h$stars <- case_when(
    h$p.adjust < 0.001 ~ "***",
    h$p.adjust < 0.01  ~ "**",
    h$p.adjust < 0.05  ~ "*",
    TRUE ~ ""
  )
  h$stars[is.na(h$NES) | is.na(h$p.adjust)] <- ""
  
  lim <- max(abs(h$NES), na.rm = TRUE)
  if (!is.finite(lim) || lim == 0) lim <- 1
  
  # 7. Main Heatmap
  p_main <- ggplot(h, aes(time, pathway, fill = NES)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = stars), colour = "black", size = 3, fontface = "bold") +
    facet_grid(. ~ tissue, drop = FALSE) +
    scale_x_discrete(labels = time_order, drop = FALSE) +
    scale_y_discrete(labels = labels, drop = FALSE, position = "right", expand = c(0, 0)) +
    scale_fill_gradient2(
      low = "#3C5488",
      mid = "white",
      high = "#E64B35",
      midpoint = 0,
      limits = c(-lim, lim),
      na.value = "grey92"
    ) +
    labs(x = NULL, y = NULL, fill = "NES") +
    theme_minimal(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      panel.spacing.x = unit(0.25, "lines"),
      axis.text.x = element_text(colour = "black", angle = 45, hjust = 1),
      axis.text.y = element_text(colour = "black", size = 8, hjust = 0, margin = margin(l = 4)),
      strip.text = element_text(face = "bold", size = 10),
      legend.key.height = unit(0.8, "lines"),
      legend.key.width = unit(0.5, "lines"),
      plot.margin = margin(5, 5, 5, 0)
    )
  
  # 8. Combine with tight widths
  title_text <- "GSEA: Biological Process"
  caption_text <- sprintf(
    paste0(
      "Genes ranked by moderated t-statistic. ",
      "BH FDR: * < 0.05, ** < 0.01, *** < 0.001.\n",
      "Pathway selection: FDR < %g; minimum %d contrasts; ",
      "Jaccard < %g."
    ),
    fdr_cut, min_contrasts, jaccard_cut
  )
  
  if (!is.null(p_dend)) {
    p_final <- (p_dend | p_main) +
      plot_layout(widths = c(0.8, 10)) +
      plot_annotation(
        title = title_text,
        caption = caption_text,
        theme = theme(
          plot.title = element_text(face = "bold", size = 11),
          plot.caption = element_text(size = 7, hjust = 0)
        )
      )
  } else {
    p_final <- p_main +
      labs(title = title_text, caption = caption_text)
  }
  
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  
  # 宽度从 13 降到 9.5，消除多余横向空白
  ggsave(
    output,
    p_final,
    width = 9.5,
    height = max(4, length(selected) * 0.25 + 1.8)
  )
  
  invisible(p_final)
}

# WGCNA plot
plot_wgcna <- function(wgcnaList, out_dir, 
                       plots = c("GO", "ME"), max_terms = 4L, fdr = 0.05, overlap = 0.5) {
  plots <- match.arg(plots, c("GO", "ME", "diet"), several.ok = TRUE)
  meta <- as.data.frame(wgcnaList$metadata)
  me <- as.matrix(wgcnaList$module_eigengenes)
  mods <- sub("^ME", "", colnames(me))
  stopifnot(setequal(rownames(me), rownames(meta)))
  meta <- meta[rownames(me), , drop = FALSE]
  meta$tissue <- factor(meta$tissue, levels = c("LV", "RV", "AT"))
  stopifnot(all(c("time","diet") %in% names(meta)), !anyNA(meta$tissue))
  ord <- order(meta$tissue, meta$time, meta$diet, rownames(meta))
  pal <- grDevices::colorRampPalette(c("#3C5488","white","#E64B35"))(100)
  go <- wgcnaList$module_GO_enrichment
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
    x <- wgcnaList$module_contrasts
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
    labels <- paste0(mods," (n=",wgcnaList$module_sizes[mods],")")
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


# time course clustering
plot_time_clusters <- function(timeClusterList, out_dir, 
                               top_n = 5L, max_bg_lines = 400L) {
  library(ggplot2)
  library(patchwork)
  
  g <- timeClusterList$genes
  tissues <- c("LV", "RV", "AT")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  go <- timeClusterList$GO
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
  
  d <- do.call(rbind, timeClusterList$trajectories)
  d$panel <- paste(d$tissue, d$cluster, sep = "-")
  d <- d[d$panel %in% panels, ]
  d$x <- match(d$panel, panels) + seq(-0.36, 0.36, length.out = 4)[as.integer(d$time)]
  
  bars <- data.frame(x = seq_along(panels), tissue = sub("-.*", "", panels))
  count <- as.integer(table(paste(g$tissue, g$cluster, sep = "-"))[panels])
  total <- as.integer(table(g$tissue)[bars$tissue])
  labs_x <- sprintf("%s\n%d/%d (%.0f%%)", panels, count, total, 100 * count / total)
  
  xs <- scale_x_continuous(limits = c(0.5, length(panels) + 0.5), expand = c(0, 0))
  base <- theme_classic(base_size = 10)
  
  # 1. 顶部 Sparkline 轨迹图（使用 patchwork 后 ylab 会紧贴 y 轴）
  spark <- ggplot(d, aes(x, log2FC, group = panel)) + xs +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey70") +
    stat_summary(fun = mean, geom = "line", colour = "#E64B35", linewidth = 0.8) +
    stat_summary(fun = mean, geom = "point", colour = "#E64B35", size = 1.6) +
    labs(
      x = NULL,
      y = expression(Mean~log[2]~FC),
      title = "Trajectory patterns and enriched biological processes",
      subtitle = "Time points within each column: Day 3, Day 7, Day 35, Day 63"
    ) +
    base +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.y = element_text(margin = margin(r = 4))
    )
  
  # 2. 中间 GO 气泡图
  terms <- go$Description[match(rev(ids), go$ID)]
  labels_y <- vapply(terms, function(s) paste(strwrap(s, 36), collapse = "\n"), character(1))
  dots <- ggplot(go, aes(x, row, size = ratio, fill = pmax(p.adjust, .Machine$double.xmin))) +
    geom_point(shape = 21, colour = "grey20", stroke = 0.4) +
    scale_fill_gradient(low = "#54278F", high = "#EFEDF5", trans = "log10", name = "BH adjusted P") +
    scale_size_area(max_size = 8, name = "Gene ratio", labels = scales::label_percent()) +
    scale_x_continuous(limits = xs$limits, expand = c(0, 0), breaks = bars$x, labels = labs_x) +
    scale_y_continuous(breaks = seq_along(ids), labels = labels_y, limits = c(0.5, length(ids) + 0.5)) +
    labs(x = NULL, y = NULL) +
    base +
    theme(axis.text.x = element_text(size = 8))
  
  # 3. 底部组织色条
  banner <- ggplot(bars, aes(x, 1, fill = tissue)) + xs +
    geom_tile(width = 0.99) +
    geom_text(aes(label = tissue), colour = "white", fontface = "bold") +
    scale_fill_manual(values = c(LV = "#E64B35", RV = "#4DBBD5", AT = "#00A087"), guide = "none") +
    theme_void()
  
  # 拼图并导出 tissue_cluster_GO.pdf
  height <- max(5.5, 2.8 + sum(lengths(strsplit(labels_y, "\n"))) * 0.23)
  combined_go <- (spark / dots / banner) +
    plot_layout(heights = c(1.45, height - 1.85, 0.4))
  
  path_go <- file.path(out_dir, "tissue_cluster_GO.pdf")
  ggsave(
    path_go,
    plot = combined_go,
    width = max(10, 4.8 + length(panels) * 1.05),
    height = height,
    device = grDevices::pdf,
    useDingbats = FALSE
  )
  
  # ======================= 4. 新增：带灰色背景轨迹的聚类分面图 =======================
  d_all <- do.call(rbind, timeClusterList$trajectories)
  d_all$panel <- paste(d_all$tissue, d_all$cluster, sep = "-")
  all_panels <- unique(d_all$panel)
  all_panels <- all_panels[order(match(sub("-.*", "", all_panels), tissues),
                                 as.integer(sub(".*-C", "", all_panels)))]
  
  # 识别特征 ID 列名（自动兼容 gene_id / gene / id / protein 等）
  id_col <- intersect(c("gene_id", "feature_id", "id", "gene", "ProteinGroups", "transcript_id"), names(d_all))[1]
  if (is.na(id_col)) {
    # 如果 trajectories 里没有显式 ID 列，按时间点循环自动重建分组索引
    n_tp <- length(unique(d_all$time))
    d_all$.feat_id <- rep(seq_len(nrow(d_all) / n_tp), each = n_tp)
    id_col <- ".feat_id"
  }
  
  # 生成带基因数量和百分比的分面标题
  cnt_all <- as.integer(table(paste(g$tissue, g$cluster, sep = "-"))[all_panels])
  tot_all <- as.integer(table(g$tissue)[sub("-.*", "", all_panels)])
  facet_labs <- setNames(
    sprintf("%s (n=%d, %.0f%%)", all_panels, cnt_all, 100 * cnt_all / tot_all),
    all_panels
  )
  d_all$panel_label <- factor(facet_labs[d_all$panel], levels = unname(facet_labs))
  
  # 如果单个簇基因太多（如 >400 个），抽样画灰色背景线防止 PDF 体积过大且避免全糊成黑块
  set.seed(42)
  d_bg <- do.call(rbind, lapply(split(d_all, d_all$panel), function(sub_df) {
    feats <- unique(sub_df[[id_col]])
    if (length(feats) > max_bg_lines) {
      keep <- sample(feats, max_bg_lines)
      sub_df <- sub_df[sub_df[[id_col]] %in% keep, , drop = FALSE]
    }
    sub_df
  }))
  
  traj_plot <- ggplot(d_all, aes(x = time, y = log2FC)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey65", linewidth = 0.4) +
    # 灰色背景个体轨迹
    geom_line(
      data = d_bg,
      aes(group = .data[[id_col]]),
      colour = "grey65",
      alpha = 0.22,
      linewidth = 0.3
    ) +
    # 红色均值折线与数据点
    stat_summary(aes(group = 1), fun = mean, geom = "line", colour = "#E64B35", linewidth = 1.1) +
    stat_summary(aes(group = 1), fun = mean, geom = "point", colour = "#E64B35", size = 2.2) +
    facet_wrap(~ panel_label, scales = "free_y", ncol = 4) +
    labs(
      x = "Time point",
      y = expression(log[2]~Fold~Change~(HFD~vs.~Ctrl)),
      title = "Time-course expression clusters by tissue",
      subtitle = "Grey lines: individual features; Red line: cluster mean trajectory"
    ) +
    theme_classic(base_size = 10) +
    theme(
      strip.background = element_rect(fill = "grey94", colour = NA),
      strip.text = element_text(face = "bold", size = 9),
      axis.text.x = element_text(angle = 30, hjust = 1)
    )
  
  n_rows <- ceiling(length(all_panels) / 4)
  path_traj <- file.path(out_dir, "tissue_cluster_trajectories.pdf")
  ggsave(
    path_traj,
    plot = traj_plot,
    width = 11,
    height = max(3.2, n_rows * 2.4 + 1.0),
    device = grDevices::pdf,
    useDingbats = FALSE
  )
  
  invisible(c(go_plot = path_go, traj_plot = path_traj))
}


# ORA plot
plot_ora <- function(oraResults, out_dir,
                     feature_label = "proteins", n_show_tissue = 12L,
                     n_show_bar = 5L, exclude_regex = NULL,
                     bubble_width = 10, bubble_max_size = 7.5) {
  library(ggplot2)
  if (is.character(oraResults) && length(oraResults) == 1L) oraResults <- readRDS(oraResults)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  tissues = c("LV", "RV", "AT")
  times = c("Day03", "Day07", "Day35", "Day63")
  all_res <- oraResults$all_results
  sel <- oraResults$selected_pathways
  padj_cut <- oraResults$params$padj_cut
  n_total <- length(oraResults$ora_list)
  
  parse_contrast <- function(cn) {
    data.frame(
      tissue = factor(sub("_.*$", "", cn), levels = tissues),
      time = factor(sub("^[^_]+_([^_]+)_.*$", "\\1", cn), levels = times),
      stringsAsFactors = FALSE
    )
  }
  
  # ======================= Plot 1: Across-tissue bubble plot =======================
  r <- all_res[is.finite(all_res$p.adjust) & !is.na(all_res$geneID), , drop = FALSE]
  r <- cbind(r, parse_contrast(r$contrast))
  stopifnot(!anyNA(r$tissue), !anyNA(r$time))
  
  r$key <- paste(r$ID, r$direction, sep = "|")
  s <- r[r$p.adjust < padj_cut, , drop = FALSE]
  if (!is.null(exclude_regex)) s <- s[!grepl(exclude_regex, s$Description, ignore.case = TRUE), , drop = FALSE]
  
  path_tissue <- file.path(out_dir, "ORA_tissue_comparison.pdf")
  # Use selected representatives; limit display counts without further redundancy filtering.
  if (nrow(s) > 0) {
    s <- s[order(s$p.adjust, -s$FE, s$key), , drop = FALSE]
    cand <- s[!duplicated(s$key), , drop = FALSE]
    
    up <- cand$key[cand$direction == "Up"]
    down <- cand$key[cand$direction == "Down"]
    
    n <- min(n_show_tissue, length(up) + length(down))
    n_up <- round(n * length(up) / (length(up) + length(down)))
    if (length(up) && length(down) && n >= 2L) n_up <- max(1L, min(n - 1L, n_up))
    
    keep <- c(head(up, n_up), head(down, n - n_up))
    sel_plot <- cand[match(keep, cand$key), , drop = FALSE]
    
    d <- r[r$key %in% keep, , drop = FALSE]
    d$key <- factor(d$key, levels = rev(keep))
    d$status <- ifelse(d$p.adjust < padj_cut, "Significant", "Above cutoff")
    
    row_labels <- setNames(
      paste0(ifelse(sel_plot$direction == "Up", "[UP] ", "[DOWN] "),
             vapply(sel_plot$Description, function(x) paste(strwrap(x, width = 43), collapse = "\n"), character(1))),
      sel_plot$key
    )
    
    color_limits <- c(0, padj_cut)
    size_limits <- c(0, max(d$gene_ratio, na.rm = TRUE))
    # One page: three tissue panels, four time points in each panel.
    # Fixed axes preserve missing tissue/time combinations as blank cells.
    p_tissue <- ggplot(d, aes(x = time, y = key)) +
      geom_point(
        aes(size = gene_ratio,
            fill = ifelse(status == "Significant", p.adjust, NA_real_),
            colour = status),
        shape = 21, stroke = 0.5
      ) +
      facet_grid(cols = vars(tissue), drop = FALSE) +
      # Draw only the two internal separators, at the right panel edges.
      geom_vline(
        data = data.frame(
          tissue = factor(head(tissues, -1L), levels = tissues),
          boundary = length(times) + 0.35
        ),
        aes(xintercept = boundary),
        colour = "grey65", linewidth = 0.45,
        show.legend = FALSE
      ) +
      scale_x_discrete(
        limits = times,
        labels = c(Day03 = "Day 3", Day07 = "Day 7", Day35 = "Day 35", Day63 = "Day 63"),
        drop = FALSE, position = "top",
        expand = expansion(add = 0.35)
      ) +
      scale_y_discrete(limits = rev(keep), labels = row_labels, drop = FALSE) +
      scale_fill_gradient(
        low = "#54278F", high = "#E2D6EF", limits = color_limits,
        breaks = seq(0, padj_cut, length.out = 6),
        labels = function(x) format(x, scientific = FALSE, trim = TRUE),
        na.value = "transparent", name = "BH-adjusted P"
      ) +
      scale_size_area(
        limits = size_limits, max_size = bubble_max_size,
        labels = scales::label_percent(accuracy = 1), name = "Gene ratio"
      ) +
      scale_colour_manual(
        values = c("Significant" = "black", "Above cutoff" = "grey80"),
        guide = "none"
      ) +
      labs(
        title = "GO enrichment across tissues and time points",
        subtitle = paste("HFD versus control | Up/downregulated", feature_label),
        x = NULL, y = NULL,
        caption = sprintf(
          "Filled: BH-adjusted P < %g. Open: BH-adjusted P >= %g.\nBlank: no ORA result. [UP]/[DOWN]: enrichment in up/downregulated feature lists.",
          padj_cut, padj_cut
        )
      ) +
      guides(
        fill = guide_colourbar(order = 1, barwidth = grid::unit(55, "mm"),
                               barheight = grid::unit(3, "mm")),
        size = guide_legend(order = 2, nrow = 1,
                            override.aes = list(fill = "grey70", colour = "black"))
      ) +
      theme_minimal(base_size = 12) +
      theme(
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey91", linewidth = 0.3),
        panel.spacing.x = grid::unit(1, "mm"),
        strip.text.x = element_text(face = "bold", size = 13),
        strip.background = element_rect(fill = "grey95", colour = NA),
        axis.text.x = element_text(colour = "black", size = 10, angle = 0, hjust = 0.5),
        axis.text.y = element_text(colour = "black", size = 11),
        plot.title = element_text(face = "bold"),
        plot.caption = element_text(hjust = 0, size = 10),
        legend.position = "bottom",
        legend.box = "vertical",
        plot.margin = margin(6, 6, 6, 6)
      )
    
    ggsave(
      path_tissue, plot = p_tissue, width = bubble_width,
      height = max(4.5, 2.7 + 0.58 * length(keep)), useDingbats = FALSE
    )
  }
  
  # ======================= Plot 2: Summary barplot =======================
  path_bar <- file.path(out_dir, "ORA_summary_barplot.pdf")
  if (!is.null(sel) && nrow(sel) > 0) {
    d_bar <- sel[order(-sel$n_sig, -sel$max_FE, sel$ID), , drop = FALSE]
    d_bar <- rbind(head(d_bar[d_bar$direction == "Up", ], n_show_bar), head(d_bar[d_bar$direction == "Down", ], n_show_bar))
    
    d_bar$value <- ifelse(d_bar$direction == "Up", d_bar$n_sig, -d_bar$n_sig)
    d_bar$count_label <- sprintf("%d/%d", d_bar$n_sig, n_total)
    d_bar$label_x <- d_bar$value + ifelse(d_bar$value > 0, 0.15, -0.15)
    d_bar$label_hjust <- ifelse(d_bar$value > 0, 0, 1)
    d_bar$path_id <- factor(d_bar$path_id, levels = rev(d_bar$path_id))
    
    path_labels <- setNames(
      vapply(d_bar$Description, function(x) paste(strwrap(x, width = 38), collapse = "\n"), character(1)),
      as.character(d_bar$path_id)
    )
    
    max_n <- max(d_bar$n_sig)
    ticks <- seq(0, max_n, by = max(1L, ceiling(max_n / 4)))
    
    p_bar <- ggplot(d_bar, aes(x = value, y = path_id, fill = direction)) +
      geom_col(width = 0.68, orientation = "y") +
      geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.4) +
      geom_text(aes(x = label_x, label = count_label, hjust = label_hjust), size = 3.2, show.legend = FALSE) +
      scale_y_discrete(labels = path_labels) +
      scale_x_continuous(breaks = sort(unique(c(-ticks, ticks))), labels = abs, limits = c(-max_n - 1.5, max_n + 1.5), expand = expansion(mult = 0.02)) +
      scale_fill_manual(
        values = c(Down = "#3C5488", Up = "#E64B35"),
        breaks = c("Down", "Up"),
        labels = c(paste("Downregulated", feature_label), paste("Upregulated", feature_label)),
        name = NULL
      ) +
      labs(
        title = "Recurrently enriched biological processes",
        subtitle = "High-fat diet versus control",
        x = "Number of contrasts with significant enrichment", y = NULL,
        caption = sprintf("Labels show significant contrasts / all %d contrasts. BH-adjusted P < %g.", n_total, padj_cut)
      ) +
      theme_minimal(base_size = 11) +
      theme(
        legend.position = "top", legend.justification = "left",
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        axis.text.y = element_text(colour = "black"),
        plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0, colour = "grey35")
      )
    
    ggsave(path_bar, plot = p_bar, width = 9, height = max(4, 2.2 + 0.55 * nrow(d_bar)), useDingbats = FALSE)
  }
  
  invisible(c(tissue_plot = path_tissue, bar_plot = path_bar))
}
