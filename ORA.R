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
  ora_list[[nm]] <- list(Up = run_ora(up, background), Down = run_ora(down, background))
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



## ======================= ORA comparison across tissues =======================
n_show <- 12L
tissues <- c("LV", "RV", "AT")
times <- c("Day 3", "Week 1", "Week 5", "Week 9")

r <- all_res
r <- r[is.finite(r$p.adjust) & !is.na(r$geneID), , drop = FALSE]

# 从 HFD_at_Day_3_vs_ctrl_at_Day_3 等名称提取组织和时间
lhs <- sub("_vs_.*$", "", r$contrast)
r$tissue <- factor(toupper(sub("^HFD_([^_]+)_.*$", "\\1", lhs)),
                   levels = tissues)
r$time <- factor(gsub("_", " ", sub("^HFD_[^_]+_", "", lhs)),
                 levels = times)

if (anyNA(r$tissue) || anyNA(r$time))
  stop("Some contrast names could not be matched to tissue or time.")

ratio <- function(x) {
  parts <- strsplit(as.character(x), "/", fixed = TRUE)
  vapply(parts, function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
}

r$gene_ratio <- ratio(r$GeneRatio)
r$FE <- r$gene_ratio / ratio(r$BgRatio)
r$key <- paste(r$ID, r$direction, sep = "|")

# 候选条目只需在至少一个对比中显著
s <- r[r$p.adjust < padj_cut, , drop = FALSE]
if (!is.null(exclude_regex))
  s <- s[!grepl(exclude_regex, s$Description, ignore.case = TRUE), , drop = FALSE]
if (!nrow(s)) stop("No significant GO terms.")

# 按最强单次富集排序；同方向内按命中基因的 Jaccard 相似度去冗余
s <- s[order(s$p.adjust, -s$FE, s$key), , drop = FALSE]
cand <- s[!duplicated(s$key), , drop = FALSE]
hits <- lapply(split(s$geneID, s$key), function(x) {
  unique(unlist(strsplit(as.character(x), "/", fixed = TRUE), use.names = FALSE))
})

nonredundant <- function(keys) {
  kept <- character()
  for (key in keys) {
    overlap <- vapply(kept, function(k) {
      length(intersect(hits[[key]], hits[[k]])) /
        length(union(hits[[key]], hits[[k]]))
    }, numeric(1))
    if (all(overlap < jaccard_cut)) kept <- c(kept, key)
  }
  kept
}

up   <- nonredundant(cand$key[cand$direction == "Up"])
down <- nonredundant(cand$key[cand$direction == "Down"])

# 按候选数比例分配；两个方向都有显著结果时，各至少展示一条
n <- min(n_show, length(up) + length(down))
n_up <- round(n * length(up) / (length(up) + length(down)))
if (length(up) && length(down) && n >= 2L)
  n_up <- max(1L, min(n - 1L, n_up))

keep <- c(head(up, n_up), head(down, n - n_up))
sel_plot <- cand[match(keep, cand$key), , drop = FALSE]
message(sprintf("Selected Up %d/%d, Down %d/%d",
                n_up, length(up), n - n_up, length(down)))

# 入选之后，取回三个组织的全部可用结果，包括未显著的结果
d <- r[r$key %in% keep, , drop = FALSE]
d$key <- factor(d$key, levels = rev(keep))
d$status <- ifelse(d$p.adjust < padj_cut, "Significant", "Above cutoff")
d$log_p <- -log10(pmax(d$p.adjust, .Machine$double.xmin))

row_labels <- setNames(
  paste0(ifelse(sel_plot$direction == "Up", "[UP] ", "[DOWN] "),
         vapply(sel_plot$Description, function(x) {
           paste(strwrap(x, width = 43), collapse = "\n")
         }, character(1))),
  sel_plot$key
)

# 只在这里计算一次范围，所有组织、所有页面共用
color_limits <- c(0, max(d$log_p))
size_limits  <- c(0, max(d$gene_ratio))

plot_time <- function(tm) {
  counts <- input_summary
  
  # 与火山图 make_volcano() 使用相同的计数规则
  stopifnot(all(counts$contrast %in% names(ttopList)))
  
  count_proteins <- function(nm, direction) {
    x <- ttopList[[nm]]
    sum(!is.na(x$p.adj) & x$expression == direction, na.rm = TRUE)
  }
  
  # 对所有显著 GO 条目计数，在挑选作图通路之前统计
  count_go <- function(nm, direction) {
    hit <- all_res$contrast == nm &
      all_res$direction == direction &
      !is.na(all_res$p.adjust) &
      all_res$p.adjust < padj_cut
    
    length(unique(all_res$ID[hit]))
  }
  
  counts$protein_up   <- vapply(counts$contrast, count_proteins, integer(1), "Up")
  counts$protein_down <- vapply(counts$contrast, count_proteins, integer(1), "Down")
  counts$go_up        <- vapply(counts$contrast, count_go, integer(1), "Up")
  counts$go_down      <- vapply(counts$contrast, count_go, integer(1), "Down")
  
  # 从 contrast 名称匹配组织和时间，避免按行顺序贴标签
  lhs <- sub("_vs_.*$", "", counts$contrast)
  counts$tissue <- toupper(sub("^HFD_([^_]+)_.*$", "\\1", lhs))
  counts$time <- gsub("_", " ", sub("^HFD_[^_]+_", "", lhs))
  
  tissue_labels <- function(tm) {
    z <- counts[counts$time == tm, , drop = FALSE]
    stopifnot(!anyDuplicated(z$tissue), all(tissues %in% z$tissue))
    z <- z[match(tissues, z$tissue), , drop = FALSE]
    
    setNames(
      sprintf("%s\nUp: %d Down: %d", z$tissue, z$protein_up, z$protein_down),
      z$tissue
    )
  }
  z <- d[d$time == tm, , drop = FALSE]
  
  ggplot(z, aes(x = tissue, y = key)) +
    geom_point(
      aes(
        size = gene_ratio,
        fill = ifelse(status == "Significant", log_p, NA_real_),
        colour = status
      ),
      shape = 21, stroke = 0.6
    ) +
    scale_x_discrete(limits = tissues, labels = tissue_labels(tm), drop = FALSE, position = "top") +
    scale_y_discrete(limits = rev(keep), labels = row_labels, drop = FALSE) +
    scale_fill_gradient(
      low = "#A98BC7", high = "#54278F",
      limits = color_limits,
      na.value = "transparent",
      name = expression(-log[10]("BH-adjusted P"))
    ) +
    scale_size_area(
      limits = size_limits, max_size = 8,
      labels = scales::label_percent(accuracy = 1),
      name = "Gene ratio"
    ) +
    scale_colour_manual(
      values = c("Significant" = "black", "Above cutoff" = "grey80"),
      guide = "none"
    ) +
    labs(
      title = paste("GO enrichment across tissues —", tm),
      subtitle = "below: Number of significant proteins",
      x = NULL, y = NULL,
      caption = sprintf(
        "Filled: BH-adjusted P < %g. Open: BH-adjusted P >= %g. Blank: no ORA result.",
        padj_cut, padj_cut
      )
    ) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey91", linewidth = 0.3),
      axis.text.x = element_text(face = "bold", colour = "black"),
      axis.text.y = element_text(colour = "black"),
      plot.caption = element_text(hjust = 0, size = 8),
      legend.position = "right"
    )
}

pdf(file.path(out_dir, "ORA_tissue_comparison.pdf"),
    width = 9, height = max(4.5, 2.5 + 0.5 * length(keep)),
    useDingbats = FALSE)
tryCatch({
  for (tm in times) print(plot_time(tm))
}, finally = dev.off())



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


## ======================= ORA summary barplot =======================
n_show <- 5
n_total <- length(ora_list)

# 每个方向最多展示 5 条，优先选显著对比数最多的通路
# 对比数相同时，优先选最大富集倍数较高的通路
d <- sel[order(-sel$n_sig, -sel$max_FE, sel$ID), , drop = FALSE]
d <- rbind(
  head(d[d$direction == "Up",   , drop = FALSE], n_show),
  head(d[d$direction == "Down", , drop = FALSE], n_show)
)
stopifnot(nrow(d) > 0, n_total > 0)

# 左右位置表示方向，条长表示显著对比数
d$value <- ifelse(d$direction == "Up", d$n_sig, -d$n_sig)
d$count_label <- sprintf("%d/%d", d$n_sig, n_total)
d$label_x <- d$value + ifelse(d$value > 0, 0.15, -0.15)
d$label_hjust <- ifelse(d$value > 0, 0, 1)

# 用 path_id 区分同一 GO 条目在 Up 和 Down 中的结果
d$path_id <- factor(d$path_id, levels = rev(d$path_id))
path_labels <- setNames(
  vapply(d$Description, function(x) {
    paste(strwrap(x, width = 38), collapse = "\n")
  }, character(1)),
  as.character(d$path_id)
)

max_n <- max(d$n_sig)
tick_step <- max(1L, ceiling(max_n / 4))
ticks <- seq(0, max_n, by = tick_step)

p <- ggplot(d, aes(x = value, y = path_id, fill = direction)) +
  geom_col(width = 0.68, orientation = "y") +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.4) +
  geom_text(
    aes(x = label_x, label = count_label, hjust = label_hjust),
    size = 3.2, show.legend = FALSE
  ) +
  scale_y_discrete(labels = path_labels) +
  scale_x_continuous(
    breaks = sort(unique(c(-ticks, ticks))),
    labels = abs,
    limits = c(-max_n - 1.5, max_n + 1.5),
    expand = expansion(mult = 0.02)
  ) +
  scale_fill_manual(
    values = c(Down = "#3C5488", Up = "#E64B35"),
    breaks = c("Down", "Up"),
    labels = c("Downregulated proteins", "Upregulated proteins"),
    name = NULL
  ) +
  labs(
    title = "Recurrently enriched biological processes",
    subtitle = "High-fat diet versus control",
    x = "Number of contrasts with significant enrichment",
    y = NULL,
    caption = sprintf(
      "Labels show significant contrasts / all %d contrasts. BH-adjusted P < %g.",
      n_total, padj_cut
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "top",
    legend.justification = "left",
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(colour = "black"),
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0, colour = "grey35")
  )

ggsave(
  file.path(out_dir, "ORA_summary_barplot.pdf"),
  plot = p,
  width = 9,
  height = max(4, 2.2 + 0.55 * nrow(d)),
  useDingbats = FALSE
)
print(p)