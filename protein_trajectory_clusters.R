library(ggplot2)
library(clusterProfiler)
library(org.Mm.eg.db)   # Use org.Mm.eg.db for mouse; switch to org.Hs.eg.db for human
library(stringr)
library(patchwork)

## ======================= settings =======================
output        <- "HFpEF_output"
k_prot        <- 4          # number of protein trajectory clusters per tissue
p_cut_prot    <- 0.05       # raw p < p_cut_prot in at least one time point
scale_shape   <- TRUE       # TRUE: cluster by trajectory shape (row Z-score), plot raw log2FC
run_go        <- TRUE       # TRUE: auto-annotate each cluster with top GO BP term
time_levels   <- c("Day 3", "Week 1", "Week 5", "Week 9")
tissue_levels <- c("LV", "RV", "AT")

out_dir <- file.path(output, "time_clusters")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
load(file.path(output, "ttopList.RData"))   # -> ttopList

parse_contrast <- function(cn) {
  data.frame(contrast = cn,
             tissue = factor(toupper(sub("^HFD_([A-Za-z]+)_.*", "\\1", cn)), levels = tissue_levels),
             time   = factor(gsub("_", " ", sub("^HFD_[A-Za-z]+_((Day|Week)_[0-9]+)_vs.*", "\\1", cn)),
                             levels = time_levels))
}
theme_c <- theme_classic(base_size = 8) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7.5),
        axis.text = element_text(colour = "black"))

## ======================= 1. prepare long table =======================
long <- do.call(rbind, lapply(names(ttopList), function(nm) {
  x <- ttopList[[nm]]
  g <- sub(";.*", "", as.character(x$gene_symbol))
  g[is.na(g) | g == ""] <- as.character(x$ProteinGroups[is.na(g) | g == ""])
  data.frame(contrast = nm, ProteinGroups = x$ProteinGroups, gene = g,
             log2FC = x$diff, p.val = x$p.val, stringsAsFactors = FALSE)
}))
long <- merge(long, parse_contrast(names(ttopList)), by = "contrast")

## ======================= 2. protein trajectory clustering =======================
set.seed(42)
prot_out <- list()
lf_list  <- list()

for (tt in tissue_levels) {
  dd <- long[long$tissue == tt, ]
  fc <- tapply(dd$log2FC, list(dd$ProteinGroups, dd$time), mean)
  pm <- tapply(dd$p.val,  list(dd$ProteinGroups, dd$time), min)
  fc <- fc[, time_levels, drop = FALSE]
  pm <- pm[, time_levels, drop = FALSE]
  
  ok <- complete.cases(fc) & apply(pm, 1, min, na.rm = TRUE) < p_cut_prot
  fc <- fc[ok, , drop = FALSE]
  if (nrow(fc) < 3 * k_prot) {
    message(tt, ": too few proteins (", nrow(fc), ") for clustering")
    next
  }
  
  # Row-wise Z-score scaling to capture trajectory shape; replace NaN (zero variance) with 0
  if (scale_shape) {
    mat_clust <- t(scale(t(fc)))
    mat_clust[is.nan(mat_clust)] <- 0
  } else {
    mat_clust <- fc
  }
  
  km <- kmeans(mat_clust, centers = k_prot, nstart = 50, iter.max = 100)
  
  # Order and label clusters (C1 -> C4) by mean raw log2FC at the final time point (Week 9)
  end_means <- tapply(fc[, ncol(fc)], km$cluster, mean)
  ord <- order(end_means)
  cl_id <- match(km$cluster, ord)
  lab <- paste0(tt, "-C", cl_id)
  
  # Compute Pearson correlation of each protein trajectory with its cluster centroid
  centers_raw <- sapply(seq_len(k_prot), function(i) colMeans(fc[cl_id == i, , drop = FALSE]))
  cor_center <- sapply(seq_len(nrow(fc)), function(r) {
    suppressWarnings(cor(fc[r, ], centers_raw[, cl_id[r]]))
  })
  
  gene_of <- dd$gene[match(rownames(fc), dd$ProteinGroups)]
  prot_out[[tt]] <- data.frame(
    tissue = tt, ProteinGroups = rownames(fc), gene = gene_of,
    cluster = lab, cor_to_center = round(cor_center, 3), fc, check.names = FALSE
  )
  message(tt, ": ", nrow(fc), " proteins, cluster sizes: ", paste(table(lab), collapse = " / "))
  
  lf_list[[tt]] <- data.frame(
    tissue = tt,
    ProteinGroups = rep(rownames(fc), ncol(fc)),
    time = factor(rep(colnames(fc), each = nrow(fc)), levels = time_levels),
    log2FC = as.vector(fc),
    cluster = rep(lab, ncol(fc)),
    stringsAsFactors = FALSE
  )
}

prot_all <- do.call(rbind, prot_out)



## ======================= 3. GO BP enrichment & aligned 3-tier plot =======================
label_map <- setNames(paste0(names(table(prot_all$cluster)), " (n=", as.integer(table(prot_all$cluster)), ")"), names(table(prot_all$cluster)))
tissue_full_names <- c(
  LV = "Left Ventricle (LV)",
  RV = "Right Ventricle (RV)",
  AT = "Adipose Tissue (AT)"
)

if (run_go && nrow(prot_all) > 0) {
  bg_genes <- unique(long$gene)
  bg_genes <- bg_genes[!is.na(bg_genes) & bg_genes != ""]
  gene_lists <- split(prot_all$gene, prot_all$cluster)
  gene_lists <- lapply(gene_lists, function(g) unique(g[!is.na(g) & g != ""]))
  
  ck <- tryCatch({
    compareCluster(geneCluster = gene_lists, fun = "enrichGO", OrgDb = org.Mm.eg.db,
                   keyType = "SYMBOL", ont = "BP", universe = bg_genes,
                   pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
  }, error = function(e) { message("GO enrichment skipped: ", e$message); NULL })
  
  if (!is.null(ck) && nrow(as.data.frame(ck)) > 0) {
    ck_simp <- simplify(ck, cutoff = 0.7, by = "p.adjust", select_fun = min)
    res_go  <- as.data.frame(ck_simp)
    write.csv(res_go, file.path(out_dir, "cluster_GO_enrichment.csv"), row.names = FALSE)
    
    # Append the top enriched GO BP term to trajectory plot facet labels
    top_go <- res_go[!duplicated(res_go$Cluster), c("Cluster", "Description")]
    for (i in seq_len(nrow(top_go))) {
      cid <- as.character(top_go$Cluster[i])
      label_map[cid] <- paste0(label_map[cid], "\n", str_wrap(top_go$Description[i], width = 26))
    }
    
    # --- Build aligned Sparkline (top) + Dotplot (middle) + Tissue Banner (bottom) ---
    p_dot_raw <- dotplot(ck_simp, showCategory = 3)
    
    # Strip the "\n(count)" suffix added by enrichplot so cluster names match cleanly
    p_dot_raw$data$Cluster <- sub("\\n.*", "", as.character(p_dot_raw$data$Cluster))
    raw_clusters <- unique(p_dot_raw$data$Cluster)
    
    # Enforce tissue order (LV -> RV -> AT) so columns of the same tissue stay grouped together
    cl_tissues <- factor(sub("-C[0-9]+$", "", raw_clusters), levels = tissue_levels)
    active_clusters <- raw_clusters[order(cl_tissues, raw_clusters)]
    p_dot_raw$data$Cluster <- factor(p_dot_raw$data$Cluster, levels = active_clusters)
    
    # Format X-axis labels with cluster ID and protein count/proportion (e.g., "LV-C3\n84/265 (32%)")
    tissue_totals  <- table(prot_all$tissue)
    cluster_counts <- table(prot_all$cluster)
    x_labels <- sapply(active_clusters, function(cl) {
      tt   <- sub("-C[0-9]+$", "", cl)
      n_cl <- as.integer(cluster_counts[cl])
      n_tt <- as.integer(tissue_totals[tt])
      pct  <- round(100 * n_cl / n_tt)
      sprintf("%s\n%d/%d (%d%%)", cl, n_cl, n_tt, pct)
    })
    
    # 1) Top tier: Mean trajectory sparklines
    lf_all <- do.call(rbind, lf_list)
    lf_sub <- lf_all[lf_all$cluster %in% active_clusters, ]
    lf_sub$cluster <- factor(lf_sub$cluster, levels = active_clusters)
    
    p_spark <- ggplot(lf_sub, aes(x = time, y = log2FC, group = cluster)) +
      geom_hline(yintercept = 0, colour = "grey65", linetype = "dashed", linewidth = 0.25) +
      stat_summary(fun = mean, geom = "line", colour = "#E64B35", linewidth = 0.85) +
      stat_summary(fun = mean, geom = "point", colour = "#E64B35", size = 1.2) +
      facet_grid(. ~ cluster) +
      labs(title = "Trajectory Patterns & Enriched Biological Processes",
           y = expression(Mean~log[2]~FC), x = NULL) +
      theme_c +
      theme(strip.text = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            panel.spacing = unit(0.25, "lines"),
            plot.margin = margin(t = 5, r = 10, b = 2, l = 5))
    
    # 2) Middle tier: GO enrichment dotplot
    p_dot <- p_dot_raw +
      scale_x_discrete(labels = x_labels) +
      theme_c +
      theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5, lineheight = 0.95, size = 7),
            plot.margin = margin(t = 2, r = 10, b = 2, l = 5)) +
      labs(title = NULL, x = NULL)
    
    # 3) Bottom tier: Clear tissue grouping banner aligned with dotplot columns
    banner_df <- data.frame(
      cluster = factor(active_clusters, levels = active_clusters),
      tissue  = factor(sub("-C[0-9]+$", "", active_clusters), levels = tissue_levels)
    )
    p_tissue <- ggplot(banner_df, aes(x = cluster, y = 1, fill = tissue)) +
      geom_tile(colour = "white", linewidth = 0.8, height = 0.85) +
      geom_text(aes(label = tissue), size = 3, fontface = "bold", colour = "white") +
      scale_fill_manual(values = c(LV = "#E64B35", RV = "#4DBBD5", AT = "#00A087"), guide = "none") +
      scale_x_discrete(expand = expansion(add = 0.5)) +
      theme_void() +
      theme(plot.margin = margin(t = 0, r = 10, b = 6, l = 5))
    
    # Stack all 3 tiers vertically with aligned columns
    p_combined <- p_spark / p_dot / p_tissue +
      plot_layout(heights = c(1.1, 4.8, 0.35))
    
    pdf(file.path(out_dir, "cluster_GO_dotplot.pdf"), width = 10.5, height = 7.8, useDingbats = FALSE)
    print(p_combined)
    dev.off()
  }
}



## ======================= 4. plot trajectories & save CSV =======================
plots <- lapply(names(lf_list), function(tt) {
  lf <- lf_list[[tt]]
  ord_levels <- label_map[paste0(tt, "-C", seq_len(k_prot))]
  lf$facet_lab <- factor(label_map[lf$cluster], levels = ord_levels)
  
  ggplot(lf, aes(time, log2FC, group = ProteinGroups)) +
    geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed", linewidth = 0.3) +
    geom_line(colour = "grey75", alpha = 0.35, linewidth = 0.25) +
    stat_summary(aes(group = facet_lab), fun.data = mean_sdl, fun.args = list(mult = 1),
                 geom = "ribbon", fill = "#E64B35", alpha = 0.15) +
    stat_summary(aes(group = facet_lab), fun = mean, geom = "line", colour = "#E64B35", linewidth = 0.9) +
    stat_summary(aes(group = facet_lab), fun = mean, geom = "point", colour = "#E64B35", size = 1.3) +
    facet_wrap(~ facet_lab, nrow = 1) +
    labs(title = paste0(tt, ": log2FC trajectories (HFD vs. control)"),
         x = NULL, y = expression(log[2]~FC)) +
    theme_c + theme(axis.text.x = element_text(angle = 45, hjust = 1))
})

pdf(file.path(out_dir, "protein_trajectory_clusters.pdf"), width = 8.5, height = 3.2, useDingbats = FALSE)
for (p in plots) print(p)
dev.off()

# Sort output by tissue, cluster ID, and descending correlation with cluster centroid
prot_all <- prot_all[order(factor(prot_all$tissue, levels = tissue_levels), prot_all$cluster, -prot_all$cor_to_center), ]
write.csv(prot_all, file.path(out_dir, "protein_trajectory_clusters.csv"), row.names = FALSE)