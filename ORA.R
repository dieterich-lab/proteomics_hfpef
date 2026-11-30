library(clusterProfiler)
library(enrichplot)
library(ggplot2)

## ======================= settings =======================
output   <- "HFpEF_output"
species  <- "mouse"
ont      <- "BP"
padj_cut <- 0.05
fc_cut   <- log2(1.5)
min_gs   <- 10
max_gs   <- 500
n_up_paths    <- 12
n_down_paths  <- 12
min_contrasts <- 2
jaccard_cut   <- 0.5
exclude_regex <- NULL
time_levels   <- c("Day 3", "Week 1", "Week 5", "Week 9")
tissue_levels <- c("LV", "RV", "AT")

out_dir <- file.path(output, "ORA")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
if (species == "mouse") {
  library(org.Mm.eg.db)
  OrgDb <- org.Mm.eg.db
} else {
  library(org.Hs.eg.db)
  OrgDb <- org.Hs.eg.db
}
load(file.path(output, "ttopList.RData"))


## ======================= ORA =======================
prepare_genes <- function(res) {
  res <- res[!is.na(res$p.adj), ]
  res$gene <- sub(";.*", "", res$gene_symbol)
  res <- res[!is.na(res$gene) & nzchar(res$gene), ]
  # Keep the strongest protein group per gene
  res <- res[order(res$p.val, -abs(res$diff)), ]
  res <- res[!duplicated(res$gene), ]
  res
}
run_ora <- function(genes, background) {
  if (length(genes) == 0) return(NULL)
  enrichGO(
    gene = genes,
    universe = background,
    OrgDb = OrgDb,
    keyType = "SYMBOL",
    ont = ont,
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    minGSSize = min_gs,
    maxGSSize = max_gs
  )
}
ora_list <- list()
input_summary <- list()
for (nm in names(ttopList)) {
  message("ORA: ", nm)
  res <- prepare_genes(ttopList[[nm]])
  background <- unique(res$gene)
  up <- res$gene[res$p.adj < padj_cut & res$diff >= fc_cut]
  down <- res$gene[res$p.adj < padj_cut & res$diff <= -fc_cut]
  ora_list[[nm]] <- list(Up   = run_ora(up, background), Down = run_ora(down, background))
  input_summary[[nm]] <- data.frame(contrast = nm, n_background = length(background), n_up = length(up), n_down = length(down))
}
saveRDS(ora_list, file.path(out_dir, "ora_list.rds"))
input_summary <- do.call(rbind, input_summary)
print(input_summary)


## ======================= tables =======================
all_res <- do.call(rbind, lapply(names(ora_list), function(nm) {
  do.call(rbind, lapply(c("Up", "Down"), function(direction) {
    x <- ora_list[[nm]][[direction]]
    if (is.null(x) || nrow(x@result) == 0)
      return(NULL)
    cbind(contrast = nm, direction = direction, x@result)
  }))
}))

if (is.null(all_res))
  stop("No ORA results available.")
write.csv(all_res, file.path(out_dir, "ORA_all_results.csv"), row.names = FALSE)
sig <- all_res[!is.na(all_res$p.adjust) & all_res$p.adjust < padj_cut,]
summ <- input_summary
summ$n_up_paths <- sapply(summ$contrast, function(nm) {
  sum(sig$contrast == nm & sig$direction == "Up")
})
summ$n_down_paths <- sapply(summ$contrast, function(nm) {
  sum(sig$contrast == nm & sig$direction == "Down")
})
print(summ)
write.csv(summ, file.path(out_dir, "ORA_summary.csv"), row.names = FALSE)
write.csv(sig, file.path(out_dir, "ORA_significant_results.csv"), row.names = FALSE)



## ======================= per-contrast dotplots =======================
graphics.off()
pdf(file.path(out_dir, "ORA_dotplots.pdf"), width = 7, height = 7, useDingbats = FALSE)
for (nm in names(ora_list)) {
  up <- ora_list[[nm]]$Up
  down <- ora_list[[nm]]$Down
  x <- if (!is.null(up)) up else down
  if (is.null(x)) next
  r <- all_res[
    all_res$contrast == nm &
      !is.na(all_res$p.adjust) &
      all_res$p.adjust < padj_cut, ]
  if (nrow(r) == 0) next
  r$.sign <- factor(r$direction, levels = c("Up", "Down"))
  # Prevent duplicated GO IDs across directions
  r$ID <- paste(r$ID, r$direction, sep = "|")
  x@result <- r
  print(
    enrichplot::dotplot(
      x,
      showCategory = 10,
      split = ".sign",
      font.size = 8
    ) +
      facet_grid(. ~ .sign, drop = FALSE) +
      ggtitle(gsub("_", " ", nm))
  )
}
dev.off()



## ======================= pathway selection =======================
ratio_numeric <- function(x) {
  vapply(strsplit(as.character(x), "/"), function(z) {
    as.numeric(z[1]) / as.numeric(z[2])
  }, numeric(1))
}
all_res$FE <- ratio_numeric(all_res$GeneRatio) / ratio_numeric(all_res$BgRatio)
all_res$score <- ifelse(all_res$direction == "Up", 1, -1) * log2(all_res$FE)
# Keep direction-specific pathways
all_res$path_id <- paste(all_res$ID, all_res$direction, sep = "|")
sig <- all_res[!is.na(all_res$p.adjust) & all_res$p.adjust < padj_cut,]
if (!is.null(exclude_regex)) {
  sig <- sig[!grepl(exclude_regex, sig$Description, ignore.case = TRUE),]
}
if (nrow(sig) == 0)
  stop("No significant ORA pathways.")
core <- lapply(split(sig$geneID, sig$path_id), function(x) unique(unlist(strsplit(x, "/"))))
cand <- do.call(rbind, lapply(split(sig, sig$path_id), function(x) {
  data.frame(
    path_id = x$path_id[1],
    ID = x$ID[1],
    Description = x$Description[1],
    direction = x$direction[1],
    n_sig = length(unique(x$contrast)),
    max_FE = max(x$FE)
  )
}))
cand <- cand[cand$n_sig >= min_contrasts, ]
jacc <- function(a, b) {
  length(intersect(a, b)) / length(union(a, b))
}
pick <- function(cd, n) {
  cd <- cd[order(-cd$n_sig, -cd$max_FE), ]
  keep <- character()
  for (id in cd$path_id) {
    if (length(keep) == 0 || all(vapply(keep, function(k) {
          jacc(core[[id]], core[[k]])
        }, numeric(1)) < jaccard_cut)) {
      keep <- c(keep, id)
    }
    if (length(keep) >= n) break
  }
  keep
}

keep_up <- pick(cand[cand$direction == "Up", ], n_up_paths)
keep_down <- pick(cand[cand$direction == "Down", ], n_down_paths)
keep <- c(keep_up, rev(keep_down))
if (length(keep) == 0)
  stop("No recurrent pathways; lower min_contrasts.")
sel <- cand[match(keep, cand$path_id), ]
write.csv(sel, file.path(out_dir, "ORA_selected_pathways.csv"), row.names = FALSE)


## ======================= summary dotplot =======================
d <- all_res[all_res$path_id %in% keep, ]
d$tissue <- factor(toupper(sub("^HFD_([A-Za-z]+)_.*", "\\1", d$contrast)), levels = rev(tissue_levels))
d$time <- sub("^HFD_[A-Za-z]+_((Day|Week)_[0-9]+)_vs.*", "\\1", d$contrast)
d$time <- factor(gsub("_", " ", d$time), levels = time_levels)
d$pathway <- factor(
  paste0(d$Description, " (", d$direction, ")"),
  levels = unique(paste0(sel$Description, " (", sel$direction, ")"))
)
d$sig <- d$p.adjust < padj_cut
d$logP <- -log10(pmax(d$p.adjust, 1e-300))
p <- ggplot(
  d,
  aes(time, tissue, fill = score, size = logP, alpha = sig)
) +
  geom_point(shape = 21, colour = "grey25", stroke = 0.3) +
  facet_grid(
    pathway ~ .,
    switch = "y",
    labeller = label_wrap_gen(width = 24)
  ) +
  scale_fill_gradient2(
    low = "#3C5488",
    mid = "white",
    high = "#E64B35",
    midpoint = 0,
    name = "Signed log2(FE)"
  ) +
  scale_size_continuous(
    range = c(1, 5),
    name = expression(-log[10]~adj.~italic(P))
  ) +
  scale_alpha_manual(
    values = c(`FALSE` = 0.35, `TRUE` = 1),
    guide = "none"
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  labs(
    x = NULL,
    y = NULL,
    caption = paste0(
      "ORA on GO:", ont, ". HFD vs. control.\n",
      "Up and down proteins tested separately.\n",
      "Background: all eligible genes per contrast.\n",
      "Faded points: adj. P >= ", padj_cut, "."
    )
  ) +
  theme_classic(base_size = 7) +
  theme(
    axis.text = element_text(colour = "black", size = 7),
    axis.line = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(
      angle = 0, hjust = 1, size = 6.5, face = "bold"
    ),
    panel.border = element_rect(
      colour = "grey60", fill = NA, linewidth = 0.3
    ),
    panel.grid.major = element_line(
      colour = "grey92", linewidth = 0.25
    ),
    panel.spacing.y = unit(1.5, "pt"),
    plot.caption = element_text(hjust = 0, size = 6)
  )

fig_h <- max(3, 0.55 * length(keep) + 1.2)
ggsave(
  file.path(out_dir, "ORA_summary_dotplot.pdf"),
  p,
  width = 4.8,
  height = fig_h,
  useDingbats = FALSE
)
print(p)