library(clusterProfiler)
library(ggplot2)

## ======================= settings =======================
output        <- "HFpEF_output"    # same folder as the main script
species       <- "mouse"           # "mouse" or "human"
ont           <- "BP"              # GO ontology: "BP", "MF" or "CC"
padj_cut      <- 0.05              # significance cutoff (0.25 is sometimes used for exploratory work)
min_gs        <- 10                # gene-set size limits
max_gs        <- 500

## automatic pathway selection for the summary plot (up- and down-regulated pathways are chosen separately)
n_up_paths    <- 12                # pathways higher in HFD to show
n_down_paths  <- 12                # pathways lower in HFD to show
min_contrasts <- 2                 # a pathway must be significant in at least this many contrasts
jaccard_cut   <- 0.5               # drop a pathway if its core genes overlap > this with a higher-ranked one (within the same direction)
exclude_regex <- NULL              # e.g. "keratin|keratinocyte|epiderm|cornif" to drop keratin-driven terms
time_levels   <- c("Day 3", "Week 1", "Week 5", "Week 9")
tissue_levels <- c("LV", "RV", "AT")   # top to bottom

out_dir <- file.path(output, "GSEA")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (species == "mouse") {
  library(org.Mm.eg.db); OrgDb <- org.Mm.eg.db
} else {
  library(org.Hs.eg.db); OrgDb <- org.Hs.eg.db
}

load(file.path(output, "ttopList.RData"))   # -> ttopList

## ======================= GSEA =======================
## ranked list: sign(log2FC) * -log10(P)
make_ranks <- function(res) {
  res <- res[!is.na(res$p.adj), ]
  g <- sub(";.*", "", res$gene_symbol)       # protein group with several genes: keep the first
  d <- data.frame(gene = g, stat = res$t)
  d <- d[!is.na(d$gene) & nzchar(d$gene) & is.finite(d$stat), ]
  d <- d[order(-abs(d$stat)), ]
  d <- d[!duplicated(d$gene), ]              # duplicated gene names: keep the strongest
  sort(setNames(d$stat, d$gene), decreasing = TRUE)
}

gsea_list <- list()
for (nm in names(ttopList)) {
  message("GSEA: ", nm)
  gsea_list[[nm]] <- tryCatch(
    gseGO(geneList = make_ranks(ttopList[[nm]]), OrgDb = OrgDb, keyType = "SYMBOL", ont = ont,
          minGSSize = min_gs, maxGSSize = max_gs,
          pvalueCutoff = 1,
          eps = 0, seed = TRUE, verbose = FALSE),
    error = function(e) { message("  failed: ", conditionMessage(e)); NULL })
}
saveRDS(gsea_list, file.path(out_dir, "gsea_list.rds"))

## ======================= tables =======================
summ <- do.call(rbind, lapply(names(gsea_list), function(nm) {
  x <- gsea_list[[nm]]
  r <- if (is.null(x)) data.frame() else x@result
  data.frame(contrast = nm,
             n_ranked = length(make_ranks(ttopList[[nm]])),
             n_sig = sum(r$p.adjust < padj_cut),
             n_pos = sum(r$p.adjust < padj_cut & r$NES > 0),   # higher in HFD
             n_neg = sum(r$p.adjust < padj_cut & r$NES < 0))   # lower in HFD
}))
print(summ)
write.csv(summ, file.path(out_dir, "GSEA_summary.csv"), row.names = FALSE)

all_res <- do.call(rbind, lapply(names(gsea_list), function(nm) {
  x <- gsea_list[[nm]]
  if (is.null(x) || nrow(x@result) == 0) return(NULL)
  cbind(contrast = nm,
        x@result[, c("ID", "Description", "setSize", "NES", "pvalue", "p.adjust", "core_enrichment")])
}))
write.csv(all_res, file.path(out_dir, "GSEA_all_results.csv"), row.names = FALSE)

## ======================= per-contrast dotplots =======================
graphics.off()
pdf(file.path(out_dir, "GSEA_dotplots.pdf"), width = 7, height = 7, useDingbats = FALSE)
for (nm in summ$contrast[summ$n_sig > 0]) {
  x <- gsea_list[[nm]]
  x@result <- x@result[x@result$p.adjust < padj_cut, ]      # significant sets only
  print(dotplot(x, showCategory = 10, split = ".sign", font.size = 8) +
          facet_grid(. ~ .sign) + ggtitle(gsub("_", " ", nm)))
}
dev.off()

for (nm in summ$contrast[summ$n_sig > 0]) {
  cat("\n==", nm, "==\n")
  r <- gsea_list[[nm]]@result
  print(head(r[r$p.adjust < padj_cut, c("Description", "NES", "setSize", "p.adjust")], 15), row.names = FALSE)
}

## ======================= automatic pathway selection =======================
## 1) candidates: significant in >= min_contrasts contrasts
## 2) direction: "up" if the pathway is significant mostly with NES > 0, "down" if mostly with NES < 0
## 3) within each direction: rank by number of significant contrasts, then by strongest |NES|,
##    remove redundant GO terms (core-gene overlap > jaccard_cut with a higher-ranked term), keep the top n
## 4) rows: up pathways first (strongest at the top), then down pathways (strongest at the bottom)
sig <- all_res[all_res$p.adjust < padj_cut, ]
if (!is.null(exclude_regex)) sig <- sig[!grepl(exclude_regex, sig$Description, ignore.case = TRUE), ]
if (nrow(sig) == 0) stop("No significant gene sets at padj_cut = ", padj_cut)

core <- lapply(split(sig$core_enrichment, sig$ID),
               function(x) unique(unlist(strsplit(x, "/"))))
cand <- do.call(rbind, lapply(split(sig, sig$ID), function(x)
  data.frame(ID = x$ID[1], Description = x$Description[1],
             n_sig = nrow(x), max_abs_NES = max(abs(x$NES)),
             n_up = sum(x$NES > 0), n_down = sum(x$NES < 0), sum_NES = sum(x$NES))))
cand <- cand[cand$n_sig >= min_contrasts, ]
if (nrow(cand) == 0) stop("No pathway is significant in >= ", min_contrasts, " contrasts; lower min_contrasts")
cand$direction <- ifelse(cand$n_up > cand$n_down, "up",
                         ifelse(cand$n_down > cand$n_up, "down",
                                ifelse(cand$sum_NES >= 0, "up", "down")))

jacc <- function(a, b) length(intersect(a, b)) / length(union(a, b))
pick <- function(cd, n) {
  cd <- cd[order(-cd$n_sig, -cd$max_abs_NES), ]
  keep <- character()
  for (id in cd$ID) {
    if (length(keep) == 0 || all(vapply(keep, function(k) jacc(core[[id]], core[[k]]), numeric(1)) < jaccard_cut))
      keep <- c(keep, id)
    if (length(keep) >= n) break
  }
  keep
}
keep_up   <- pick(cand[cand$direction == "up", ],   n_up_paths)
keep_down <- pick(cand[cand$direction == "down", ], n_down_paths)
message("selected pathways: ", length(keep_up), " up, ", length(keep_down), " down")
keep <- c(keep_up, keep_down)

d <- all_res[all_res$ID %in% keep, ]
mean_nes  <- tapply(d$NES, d$ID, mean)
row_order <- c(names(sort(mean_nes[keep_up],   decreasing = TRUE)),
               names(sort(mean_nes[keep_down], decreasing = TRUE)))
sel <- cand[match(row_order, cand$ID), ]
sel$mean_NES <- as.numeric(mean_nes[row_order])
write.csv(sel, file.path(out_dir, "GSEA_selected_pathways.csv"), row.names = FALSE)
print(sel[, c("Description", "direction", "n_sig", "n_up", "n_down", "mean_NES")], row.names = FALSE)

## ======================= summary dotplot =======================
d$tissue <- factor(toupper(sub("^HFD_([A-Za-z]+)_.*", "\\1", d$contrast)), levels = rev(tissue_levels))                      # ggplot y axis runs bottom -> top
d$time   <- sub("^HFD_[A-Za-z]+_((Day|Week)_[0-9]+)_vs.*", "\\1", d$contrast)
d$time   <- factor(gsub("_", " ", d$time), levels = time_levels)
d$Description <- factor(d$Description, levels = sel$Description)     # strips top -> bottom in sel order
d$sig <- d$p.adjust < padj_cut

p <- ggplot(d, aes(time, tissue, fill = NES, size = -log10(p.adjust), alpha = sig)) +
  geom_point(shape = 21, colour = "grey25", stroke = 0.3) +
  facet_grid(Description ~ ., switch = "y", labeller = label_wrap_gen(width = 24)) +
  scale_fill_gradient2(low = "#3C5488", mid = "white", high = "#E64B35", midpoint = 0,
                       limits = c(-3, 3), oob = scales::squish, name = "NES") +
  scale_size_continuous(range = c(1, 5), name = expression(-log[10]~adj.~italic(P))) +
  scale_alpha_manual(values = c(`FALSE` = 0.35, `TRUE` = 1), guide = "none") +
  labs(x = NULL, y = NULL,
       caption = paste0("HFD vs. control. NES > 0 (red): higher in HFD; NES < 0 (blue): lower in HFD.\n",
                        "Faded points: adj. P >= ", padj_cut, ". Pathways significant in >= ", min_contrasts,
                        " contrasts; redundant terms removed.\nGSEA on GO:", ont,
                        ", ranked by limma moderated t-statistic.")) +
  theme_classic(base_size = 7) +
  theme(axis.text = element_text(colour = "black", size = 7),
        axis.line = element_blank(),
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 0, hjust = 1, size = 6.5, face = "bold"),
        panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 0.3),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
        panel.spacing.y = unit(1.5, "pt"),
        plot.caption = element_text(hjust = 0, size = 6),
        plot.caption.position = "plot")

fig_h <- max(3, 0.55 * length(keep) + 1.2)                           # height follows the number of pathways
ggsave(file.path(out_dir, "GSEA_summary_dotplot.pdf"), p, width = 4.8, height = fig_h, useDingbats = FALSE)
print(p)