## Time-pattern clustering
##  A) pathways: cluster the GSEA NES profiles (12 contrasts) of the selected pathways
##  B) proteins: cluster log2FC trajectories (Day 3 -> Week 9) within each tissue (k-means)
## Input : HFpEF_output/ttopList.RData
##         HFpEF_output/GSEA/GSEA_all_results.csv, GSEA_selected_pathways.csv
##         TIP: set n_paths <- 30 in GSEA_unified.R first, so there are enough pathways to cluster
## Output: HFpEF_output/time_clusters/
##           pathway_NES_clusters.pdf / .csv
##           protein_trajectory_clusters.pdf / .csv

library(ggplot2)

## ======================= settings =======================
output        <- "HFpEF_output"
k_path        <- 3          # number of pathway clusters
k_prot        <- 4          # number of protein trajectory clusters per tissue
p_cut_prot    <- 0.01       # proteins entering the clustering: raw p < p_cut_prot in at least one time point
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
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.text = element_text(colour = "black"))

## ======================= A) pathway clustering =======================
all_res <- read.csv(file.path(output, "GSEA", "GSEA_all_results.csv"))
sel     <- read.csv(file.path(output, "GSEA", "GSEA_selected_pathways.csv"))
d <- all_res[all_res$ID %in% sel$ID, ]
d <- merge(d, parse_contrast(unique(d$contrast)), by = "contrast")
d$col <- paste(d$tissue, d$time)
col_levels <- as.vector(t(outer(tissue_levels, time_levels, paste)))          # RV Day 3, RV Week 1, ... then LV ... AT
col_levels <- c(sapply(tissue_levels, function(t) paste(t, time_levels)))
nes <- tapply(d$NES, list(d$Description, d$col), mean)
nes <- nes[, intersect(col_levels, colnames(nes)), drop = FALSE]
nes[is.na(nes)] <- 0

hc  <- hclust(dist(nes), method = "ward.D2")
cl  <- cutree(hc, k = min(k_path, nrow(nes)))
pc  <- data.frame(pathway = rownames(nes), cluster = paste0("P", cl[rownames(nes)]), nes)
write.csv(pc[hc$order, ], file.path(out_dir, "pathway_NES_clusters.csv"), row.names = FALSE)

pd <- data.frame(Description = factor(d$Description, levels = rev(rownames(nes)[hc$order])),
                 col = factor(d$col, levels = colnames(nes)),
                 NES = d$NES, sig = d$p.adjust < 0.05,
                 cluster = paste0("P", cl[d$Description]))
pdf(file.path(out_dir, "pathway_NES_clusters.pdf"), width = 7.5, height = max(3, 0.22 * nrow(nes) + 1.5), useDingbats = FALSE)
print(ggplot(pd, aes(col, Description, fill = NES)) +
        geom_tile(colour = "white", linewidth = 0.25) +
        geom_point(data = pd[pd$sig, ], shape = 8, size = 0.8, colour = "black", show.legend = FALSE) +
        facet_grid(cluster ~ ., scales = "free_y", space = "free_y") +
        scale_fill_gradient2(low = "#3C5488", mid = "white", high = "#E64B35", midpoint = 0,
                             limits = c(-3, 3), oob = scales::squish) +
        labs(x = NULL, y = NULL, caption = "* adj. P < 0.05. Rows clustered by NES profile (Ward). HFD vs. control.") +
        theme_c + theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(),
                        strip.text.y = element_text(angle = 0)))
dev.off()

## ======================= B) protein trajectory clustering =======================
long <- do.call(rbind, lapply(names(ttopList), function(nm) {
  x <- ttopList[[nm]]
  data.frame(contrast = nm, ProteinGroups = x$ProteinGroups, gene = sub(";.*", "", x$gene_symbol),
             log2FC = x$diff, p.val = x$p.val)
}))
long <- merge(long, parse_contrast(names(ttopList)), by = "contrast")

set.seed(42)
prot_out <- list(); plots <- list()
for (tt in tissue_levels) {
  dd <- long[long$tissue == tt, ]
  fc <- tapply(dd$log2FC, list(dd$ProteinGroups, dd$time), mean)
  pm <- tapply(dd$p.val,  list(dd$ProteinGroups, dd$time), min)
  ok <- complete.cases(fc) & apply(pm, 1, min, na.rm = TRUE) < p_cut_prot
  fc <- fc[ok, , drop = FALSE]
  if (nrow(fc) < 3 * k_prot) { message(tt, ": too few proteins (", nrow(fc), ") for clustering"); next }
  km <- kmeans(fc, centers = k_prot, nstart = 50)
  ord <- order(rank(km$centers[, ncol(km$centers)]))                   # name clusters by their value at the last time point
  lab <- paste0(tt, "-C", match(km$cluster, ord))
  gene_of <- dd$gene[match(rownames(fc), dd$ProteinGroups)]
  prot_out[[tt]] <- data.frame(tissue = tt, ProteinGroups = rownames(fc), gene = gene_of, cluster = lab, fc, check.names = FALSE)
  message(tt, ": ", nrow(fc), " proteins, cluster sizes: ", paste(table(lab), collapse = " / "))
  lf <- data.frame(ProteinGroups = rep(rownames(fc), ncol(fc)),
                   time = factor(rep(colnames(fc), each = nrow(fc)), levels = time_levels),
                   log2FC = as.vector(fc), cluster = rep(lab, ncol(fc)))
  plots[[tt]] <- ggplot(lf, aes(time, log2FC, group = ProteinGroups)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_line(colour = "grey70", alpha = 0.4, linewidth = 0.25) +
    stat_summary(aes(group = cluster), fun = mean, geom = "line", colour = "#E64B35", linewidth = 0.9) +
    facet_wrap(~ cluster, nrow = 1) +
    labs(title = paste0(tt, ": log2FC trajectories (HFD vs. control)"), x = NULL, y = expression(log[2]~FC)) +
    theme_c + theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
pdf(file.path(out_dir, "protein_trajectory_clusters.pdf"), width = 8, height = 3, useDingbats = FALSE)
for (p in plots) print(p)
dev.off()
if (length(prot_out)) {
  prot_all <- do.call(rbind, prot_out)
  write.csv(prot_all, file.path(out_dir, "protein_trajectory_clusters.csv"), row.names = FALSE)
}