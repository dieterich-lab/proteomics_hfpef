library(clusterProfiler)
library(ggplot2)
library(stringr)

## ======================= settings =======================
output        <- "HFpEF_output"    # same folder as the main script
species       <- "mouse"           # "mouse" or "human"
ont           <- "BP"              # GO ontology: "BP", "MF" or "CC"
padj_cut      <- 0.05              # significance cutoff
min_gs        <- 10                # gene-set size limits
max_gs        <- 500

## automatic pathway selection for the summary heatmap
n_up_paths    <- 12                # top pathways higher in HFD to show
n_down_paths  <- 12                # top pathways lower in HFD to show
min_contrasts <- 2                 # a pathway must be significant in at least this many contrasts
jaccard_cut   <- 0.5               # drop a pathway if its core genes overlap > this with a higher-ranked one
exclude_regex <- "keratin|keratinocyte|epiderm|cornif|skin"  # set to NULL to keep all terms
only_sig_tile <- TRUE              # TRUE: color significant tiles only (cleaner); FALSE: show all NES values
time_levels   <- c("Day 3", "Week 1", "Week 5", "Week 9")
tissue_levels <- c("LV", "RV", "AT")

out_dir <- file.path(output, "GSEA")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (species == "mouse") {
  library(org.Mm.eg.db); OrgDb <- org.Mm.eg.db
} else {
  library(org.Hs.eg.db); OrgDb <- org.Hs.eg.db
}

load(file.path(output, "ttopList.RData"))   # -> ttopList

## ======================= 1. GSEA computation =======================
make_ranks <- function(res) {
  res <- res[!is.na(res$p.adj), ]
  g <- sub(";.*", "", res$gene_symbol)
  d <- data.frame(gene = g, stat = res$t)
  d <- d[!is.na(d$gene) & nzchar(d$gene) & is.finite(d$stat), ]
  d <- d[order(-abs(d$stat)), ]
  d <- d[!duplicated(d$gene), ]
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

## ======================= 2. save summary tables =======================
summ <- do.call(rbind, lapply(names(gsea_list), function(nm) {
  x <- gsea_list[[nm]]
  r <- if (is.null(x)) data.frame() else x@result
  data.frame(contrast = nm,
             n_ranked = length(make_ranks(ttopList[[nm]])),
             n_sig = sum(r$p.adjust < padj_cut),
             n_pos = sum(r$p.adjust < padj_cut & r$NES > 0),
             n_neg = sum(r$p.adjust < padj_cut & r$NES < 0))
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

## ======================= 3. non-redundant pathway selection =======================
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

## ======================= 4. faceted time-course NES heatmap =======================
d$tissue <- factor(toupper(sub("^HFD_([A-Za-z]+)_.*", "\\1", d$contrast)), levels = tissue_levels)
d$time   <- factor(gsub("_", " ", sub("^HFD_[A-Za-z]+_((Day|Week)_[0-9]+)_vs.*", "\\1", d$contrast)),
                   levels = time_levels)
# Reverse sel$Description so the strongest up-regulated pathways appear at the top of the y-axis
d$Description <- factor(d$Description, levels = rev(sel$Description))

d$sig_label <- ifelse(d$p.adjust < 0.001, "***",
                      ifelse(d$p.adjust < 0.01,  "**",
                             ifelse(d$p.adjust < padj_cut, "*", "")))

# Optionally mask non-significant tiles as NA (white background) to match the previous clean look
d$NES_plot <- if (only_sig_tile) ifelse(d$p.adjust < padj_cut, d$NES, NA_real_) else d$NES

theme_c <- theme_classic(base_size = 8) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 8.5),
        axis.text = element_text(colour = "black"))

p_heatmap <- ggplot(d, aes(x = time, y = Description, fill = NES_plot)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sig_label), size = 2.8, vjust = 0.75, colour = "black") +
  facet_grid(. ~ tissue) +
  scale_fill_gradient2(low = "#3C5488", mid = "white", high = "#E64B35", midpoint = 0,
                       limits = c(-3, 3), oob = scales::squish, na.value = "white",
                       name = "NES\n(HFD vs Ctrl)") +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 44)) +
  labs(title = paste0("GSEA Time-Course Dynamics across Tissues (GO:", ont, ")"),
       subtitle = "* adj. P < 0.05, ** < 0.01, *** < 0.001 (ranked by limma moderated t-statistic)",
       x = NULL, y = NULL) +
  theme_c +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.spacing = unit(0.4, "lines"))

fig_h <- max(4.5, 0.28 * length(keep) + 1.5)
pdf(file.path(out_dir, "GSEA_summary_heatmap.pdf"), width = 9.5, height = fig_h, useDingbats = FALSE)
print(p_heatmap)
dev.off()
print(p_heatmap)