library("DEP2")
library("readr")
library("vsn")
library("dplyr")
library("tidyr")
library("limma")
library("ggplot2")
library("ggrepel")
library("knitr")
library("tidyverse")
library("biomaRt")
library("ggrepel")
library(patchwork)

wdir = "/beegfs/prj/Dewenter_HFpEF/proteomics/AG_Dietrich"
output = "HFpEF_output"
dir.create(output)
split_by  <- "none"     # Preprocessing split unit (filter/VSN/impute/limma): "tissue" | "duration" | "none"
min_obs <- 1
n_obs <- function(se, cond) rowSums(!is.na(assay(se)[, colData(se)$condition == cond, drop = FALSE]))
fc_cut  <- log2(1.5)
fdr_cut <- 0.05
drop_rep <- NULL       # NULL = keep all samples
batch_method <- "block"  # "batch" | "block" | "none"


test_diff_block <- function(se, tests) {
  cd <- as.data.frame(colData(se))
  mat <- assay(se)
  design <- model.matrix(~ 0 + condition, data = cd)
  colnames(design) <- levels(factor(cd$condition))
  block <- factor(cd$replicate)
  rho <- limma::duplicateCorrelation(mat, design, block = block)$consensus.correlation
  message("Within-mouse correlation: ", rho)
  fit <- limma::lmFit(mat, design, block = block, correlation = rho)
  cm <- limma::makeContrasts(contrasts = gsub("_vs_", "-", tests), levels = design)
  colnames(cm) <- tests
  fit <- limma::eBayes(limma::contrasts.fit(fit, cm))
  for (tst in tests) {
    rowData(se)[[paste0(tst, "_diff")]] <- fit$coefficients[, tst]
    rowData(se)[[paste0(tst, "_p.val")]] <- fit$p.value[, tst]
    rowData(se)[[paste0(tst, "_p.adj")]] <- p.adjust(fit$p.value[, tst], method = "BH")
    rowData(se)[[paste0(tst, "_t.stastic")]] <- fit$t[, tst]
  }
  return(se)
}


## 1.Loading combining data + annotating samples
metadata <- read.delim(file.path(wdir, "Metadata.txt"), check.names = FALSE)
raw_protein_table <- read.delim(file.path(wdir, "PG_OutputTable_raw.txt"), check.names = FALSE)
replaced_samples <- sub("_riso_", "_", grep("_riso_", metadata$sample_name, value = TRUE))
#replaced_samples <- character(0)
metadata <- metadata[!grepl("Pool_", metadata$sample_name, fixed = TRUE) & !metadata$sample_name %in% replaced_samples, ]
#metadata <- metadata[!grepl("Pool_", metadata$sample_name, fixed = TRUE) & !grepl("_riso_", metadata$sample_name, fixed = TRUE),]
protein_annot <- raw_protein_table[, c("ProteinGroups", "Genes")]
stopifnot(all(metadata$sample_name %in% colnames(raw_protein_table)))
df <- raw_protein_table[, metadata$sample_name]
rownames(df) <- raw_protein_table$ProteinGroups
df[] <- lapply(df, function(x) {
  if (is.numeric(x)) {
    x[x == 0 | !is.finite(x)] <- NA
  }
  return(x)
})
stopifnot(identical(colnames(df), metadata$sample_name))

## 2.Setup the experimental design
experimental_design <- data.frame(
  label = metadata$sample_name,
  condition = paste0(metadata$treatment, "_", metadata$tissue, "_", metadata$duration),
  replicate = metadata$sample_number,
  stringsAsFactors = FALSE
)
df$ID <- sapply(strsplit(x = rownames(df), split = ".", fixed = TRUE), "[", 1)
df$name <- rownames(df)

## 3.Generate a SummarizedExperiment object using an experimental design
Int_columns <- which(colnames(df) %in% experimental_design$label)
data_se <- DEP2::make_se(df, Int_columns, experimental_design)
colData(data_se)$treatment <- metadata$treatment
colData(data_se)$tissue <- metadata$tissue
colData(data_se)$duration <- metadata$duration
if (!is.null(drop_rep)) {
  data_se <- data_se[, !colData(data_se)$replicate %in% drop_rep]
}

## 4.Normalize and plot the data and filter
sub_list <- if (split_by == "none") {
  list(all = data_se)
} else {
  groups <- unique(colData(data_se)[[split_by]])
  setNames(lapply(groups, function(g) data_se[, colData(data_se)[[split_by]] == g]), groups)
}

imp_list <- list()
ttopList <- list()
pdf(file = file.path(output, "norm_and_imp.pdf"), width = 8, height = 10)
for (nm in names(sub_list)) {
  #filter
  se_sub <- sub_list[[nm]]
  se_sub <- se_sub[rowSums(!is.na(assay(se_sub))) >= 1, ]
  orig_cond <- colData(se_sub)$condition
  
  # normalize and impute
  norm_sub <- normalize_vsn(se_sub)
  set.seed(42)
  imp_sub <- DEP2::impute(norm_sub, fun = "MinProb", q = 0.01)
  print(plot_imputation(norm_sub, imp_sub))
  sub_info <- as.data.frame(colData(imp_sub))
  if (batch_method == "batch") {
    assay(imp_sub) <- limma::removeBatchEffect(assay(imp_sub), batch = factor(sub_info$replicate), design = model.matrix(~ 0 + condition, data = sub_info))
  }
  imp_list[[nm]] <- imp_sub
  print(plot_normalization(se_sub, norm_sub))
  # test
  g <- expand.grid(tissue = unique(sub_info$tissue), duration = unique(sub_info$duration), stringsAsFactors = FALSE)
  tests <- paste0("HFD_", g$tissue, "_", g$duration, "_vs_ctrl_", g$tissue, "_", g$duration)
  if (batch_method == "block") {
    diff_sub <- test_diff_block(imp_sub, tests)
  } else {
    diff_sub <- DEP2::test_diff(imp_sub, type = "manual", test = tests, fdr.type = "BH")
  }
  ttop_sub <- as.data.frame(rowData(diff_sub))
  ttop_sub$gene_symbol <- protein_annot$Genes[match(ttop_sub$name, protein_annot$ProteinGroups)]
  for (tst in tests) {
    cmp <- strsplit(tst, "_vs_")[[1]]
    raw_p <- ttop_sub[[paste0(tst, "_p.val")]]
    n_case_obs <- n_obs(se_sub, cmp[1])[ttop_sub$name]
    n_ctrl_obs <- n_obs(se_sub, cmp[2])[ttop_sub$name]
    n_case_tot <- sum(sub_info$condition == cmp[1])
    n_ctrl_tot <- sum(sub_info$condition == cmp[2])
    keep <- pmax(n_case_obs, n_ctrl_obs) >= min_obs
    ttop <- data.frame(
      ProteinGroups = ttop_sub$name,
      gene_symbol = ttop_sub$gene_symbol,
      diff = ttop_sub[[paste0(tst, "_diff")]],
      t = ttop_sub[[paste0(tst, "_t.stastic")]],
      p.val = raw_p,
      imputed = (n_case_obs < n_case_tot) | (n_ctrl_obs < n_ctrl_tot),
      p.adj = ifelse(keep, ttop_sub[[paste0(tst, "_p.adj")]], NA_real_),
      n_case_obs = n_case_obs,
      n_ctrl_obs = n_ctrl_obs,
      on_off = keep & (pmin(n_case_obs, n_ctrl_obs) == 0)
    )
    ttop$expression <- ifelse(
      !is.na(ttop$p.adj) & ttop$p.adj < fdr_cut & abs(ttop$diff) >= fc_cut,
      ifelse(ttop$diff > 0, "Up", "Down"),
      "Stable"
    )
    ttop$label <- ifelse(ttop$expression != "Stable", ttop$gene_symbol, NA)
    attr(ttop, "case") <- cmp[1]
    attr(ttop, "control") <- cmp[2]
    attr(ttop, "n_case") <- n_case_tot
    attr(ttop, "n_control") <- n_ctrl_tot
    ttopList[[tst]] <- ttop
  }
}
dev.off()


## 5.quality control and pca
qc_dir <- file.path(output, "QC"); dir.create(qc_dir, showWarnings = FALSE)
graphics.off()
pdf(file.path(qc_dir, "QC_samples.pdf"), width = 7, height = 6.5, useDingbats = FALSE)
pca_plot <- function(m_sub, cd_sub, ttl) {
  pca <- prcomp(t(m_sub), center = TRUE, scale. = FALSE)
  ve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  pc <- cbind(cd_sub, PC1 = pca$x[, 1], PC2 = pca$x[, 2])
  ggplot(pc, aes(PC1, PC2, colour = treatment, shape = tissue)) +
    geom_point(size = 3) +
    geom_point(data = pc[pc$riso, ], shape = 1, size = 5.5, colour = "black", show.legend = FALSE) + # riso sample
    geom_text_repel(aes(label = replicate), size = 3, colour = "black") +
    scale_colour_manual(values = c(ctrl = "#3C5488", HFD = "#E64B35")) +
    labs(title = gsub("_", " ", ttl), x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)")) +
    theme_classic(base_size = 10)
}
qc_tab <- list()
for (nm in names(imp_list)) {
  m  <- assay(imp_list[[nm]])
  cd <- as.data.frame(colData(imp_list[[nm]]))
  cd$riso <- grepl("_riso_", cd$label)
  se_raw <- sub_list[[nm]]
  stopifnot(identical(colnames(se_raw), colnames(imp_list[[nm]])))
  cd$n_detected <- colSums(!is.na(assay(se_raw)))
  # PCA
  durs <- unique(cd$duration)
  durs <- durs[order(grepl("Week", durs), as.numeric(gsub("\\D", "", durs)))]
  plist <- lapply(durs, function(d) {
    idx <- cd$duration == d
    pca_plot(m[, idx, drop = FALSE], cd[idx, ], d)
  })
  print(wrap_plots(plist, ncol = 2) + plot_layout(guides = "collect") + plot_annotation(title = paste("PCA -", nm), subtitle = "circled = re-isolated (riso) samples; numbers = replicate"))
  
  # detected protein number
  cd_bar <- cd
  cd_bar$duration <- factor(cd_bar$duration, levels = durs)
  cd_bar <- cd_bar[order(cd_bar$duration, cd_bar$treatment != "ctrl", cd_bar$replicate), ]
  cd_bar$lab <- paste0(cd_bar$treatment, "-", cd_bar$replicate)
  cd_bar$x <- factor(cd_bar$lab, levels = unique(cd_bar$lab))
  print(ggplot(cd_bar, aes(x, n_detected, fill = treatment)) +
          geom_col(width = 0.75) +
          facet_grid(tissue ~ duration, scales = "free_x", space = "free_x") +
          scale_fill_manual(values = c(ctrl = "#3C5488", HFD = "#E64B35")) +
          labs(title = paste("Detected proteins per sample -", nm), x = NULL, y = "n proteins") +
          theme_classic(base_size = 8) +
          theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
                strip.background = element_blank(),
                strip.text = element_text(face = "bold", size = 9),
                legend.position = "bottom"))
  # detected protein rank
  cd_bar <- cd[order(-cd$n_detected), ]
  cd_bar$x <- factor(cd_bar$label, levels = cd_bar$label)
  x_labs <- setNames(paste0(cd_bar$tissue, "_", cd_bar$duration, "_", cd_bar$treatment, "-", cd_bar$replicate), cd_bar$label)
  print(ggplot(cd_bar, aes(x, n_detected, fill = treatment)) +
          geom_col(width = 0.75) +
          scale_x_discrete(labels = x_labs) +
          scale_fill_manual(values = c(ctrl = "#3C5488", HFD = "#E64B35")) +
          labs(title = paste("Detected proteins per sample -", nm), x = NULL, y = "n proteins") +
          theme_classic(base_size = 8) +
          theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
                legend.position = "bottom"))
  # outlier
  cd$mean_r_in_cond <- sapply(seq_len(ncol(m)), function(i) {
    same <- which(cd$condition == cd$condition[i] & seq_len(ncol(m)) != i)
    mean(cor(m[, i], m[, same]))
  })
  cd$tissue_set <- nm
  qc_tab[[nm]] <- cd[, c("tissue_set", "label", "condition", "riso", "n_detected", "mean_r_in_cond")]
}
dev.off()
qc_all <- do.call(rbind, qc_tab)
head(qc_all[order(qc_all$mean_r_in_cond), ], 10)
write.csv(qc_all, file.path(qc_dir, "sample_QC_table.csv"), row.names = FALSE)


## 6.plot the volcano (4 time points per tissue on one page)
cols    <- c(Down = "#3C5488", Stable = "grey75", Up = "#E64B35")
n_label <- 15
tissue_order <- c("LV", "RV", "AT")
time_order   <- c("Day_3", "Week_1", "Week_5", "Week_9")

theme_nat <- theme_classic(base_size = 7) +
  theme(axis.line = element_line(linewidth = 0.4),
        axis.ticks = element_line(linewidth = 0.4),
        axis.text = element_text(colour = "black", size = 8.5),
        axis.title = element_text(size = 9.5),
        plot.title = element_text(size = 9.5, face = "bold"),
        plot.subtitle = element_text(size = 7.5, colour = "grey30"),
        plot.margin = margin(4, 6, 4, 4),
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 8),
        legend.key.size = unit(3.5, "mm"))

cap_txt <- paste0(
  "Moderated t-test (limma with within-mouse correlation), BH-adjusted P values. ",
  "Significant: adj. P < ", fdr_cut, " and |log2FC| >= log2(1.5). ",
  "Filter: >= ", min_obs, " observed values in at least one group of the contrast; ",
  "global VSN normalization; MinProb imputation (q = 0.01, seed 42). ",
  "Open symbols: proteins containing imputed values in the contrasted groups.")
cap_wrapped <- paste(strwrap(cap_txt, width = 135), collapse = "\n")

all_ttop <- do.call(rbind, lapply(ttopList, function(x) x[, c("diff", "p.adj")]))
y_lim <- c(0, ceiling(max(-log10(all_ttop$p.adj[all_ttop$p.adj > 0]), na.rm = TRUE)))
x_max <- ceiling(max(abs(all_ttop$diff), na.rm = TRUE))
x_lim <- c(-x_max, x_max)

make_volcano <- function(tst, show_y = TRUE) {
  ttop <- ttopList[[tst]]
  ttop <- ttop[!is.na(ttop$p.adj), ]
  ttop$imputed    <- factor(as.character(ttop$imputed), levels = c("FALSE", "TRUE"))
  ttop$expression <- factor(ttop$expression, levels = c("Down", "Stable", "Up"))
  g1 <- sub(";.*", "", ttop$gene_symbol)
  ttop$label <- ifelse(ttop$expression != "Stable" & nzchar(g1), g1, NA)
  
  n_up   <- sum(ttop$expression == "Up",   na.rm = TRUE)
  n_down <- sum(ttop$expression == "Down", na.rm = TRUE)
  n_all  <- nrow(ttop)
  
  d_stable <- ttop[ttop$expression == "Stable", ]
  d_sig    <- ttop[ttop$expression != "Stable", ]
  d_lab    <- d_sig[!is.na(d_sig$label), ]
  d_lab    <- d_lab[order(d_lab$p.adj), ][seq_len(min(n_label, nrow(d_lab))), ]
  
  time_lbl <- gsub("_", " ", sub("^HFD_[A-Za-z]+_((Day|Week)_[0-9]+)_vs.*", "\\1", tst))
  
  ggplot(mapping = aes(x = diff, y = -log10(p.adj), colour = expression, shape = imputed)) +
    geom_vline(xintercept = c(-fc_cut, fc_cut), colour = "grey40", linewidth = 0.25, linetype = "dashed") +
    geom_hline(yintercept = -log10(fdr_cut),     colour = "grey40", linewidth = 0.25, linetype = "dashed") +
    geom_point(data = d_stable, size = 0.9, alpha = 0.6, stroke = 0.35) +
    geom_point(data = d_sig,    size = 1.8, alpha = 0.9, stroke = 0.55) +
    geom_text_repel(data = d_lab, aes(label = label), colour = "black",
                    size = 2.5, segment.size = 0.2, segment.colour = "grey50",
                    min.segment.length = 0.1, box.padding = 0.22,
                    max.overlaps = Inf, seed = 1) +
    scale_colour_manual(values = cols, drop = FALSE,
                        labels = c(Down = "Down", Stable = "n.s.", Up = "Up")) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), drop = FALSE,
                       labels = c(`FALSE` = "Observed", `TRUE` = "Imputed")) +
    guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 16, size = 2.2)),
           shape  = guide_legend(order = 2, nrow = 1, override.aes = list(colour = "black", size = 2.2))) +
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(title    = time_lbl,
         subtitle = sprintf("Up: %d | Down: %d (tested: %d)", n_up, n_down, n_all),
         x        = expression(log[2]~FC),
         y        = if (show_y) expression(-log[10]~adj.~italic(P)) else NULL) +
    theme_nat
}

graphics.off()
pdf(file.path(output, "Volcano_all_comparisons.pdf"), width = 13.5, height = 4.4, useDingbats = FALSE)
for (tt in tissue_order) {
  # Match contrast names case-insensitively (handles "LV", "RV", "at")
  plist <- lapply(seq_along(time_order), function(i) {
    tm <- time_order[i]
    pat <- paste0("^HFD_", tt, "_", tm, "_vs_")
    tst <- grep(pat, names(ttopList), ignore.case = TRUE, value = TRUE)[1]
    stopifnot(!is.na(tst))
    make_volcano(tst, show_y = (i == 1))
  })
  
  page_plot <- wrap_plots(plist, nrow = 1) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title   = paste0(tt, ": HFD vs. Control across Time Points"),
      caption = cap_wrapped,
      theme   = theme(
        plot.title   = element_text(size = 11.5, face = "bold"),
        plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey25", lineheight = 1.1),
        legend.position = "bottom"
      )
    )
  print(page_plot)
}
dev.off()


## 7.Summarize the difference
summ <- do.call(rbind, lapply(names(ttopList), function(n) {
  x <- ttopList[[n]]
  data.frame(contrast = n,
             n_total = nrow(x),
             n_tested = sum(!is.na(x$p.adj)),
             Up = sum(x$expression == "Up"),
             Down = sum(x$expression == "Down"),
             sig_with_imputed = sum(x$expression != "Stable" & x$imputed, na.rm = TRUE))
}))
summ$frac_imputed_in_sig <- round(summ$sig_with_imputed / pmax(summ$Up + summ$Down, 1), 2)
print(summ)
write.csv(summ, file.path(output, "summary_DE_counts.csv"), row.names = FALSE)


saveRDS(imp_list, file.path(output, "data_imp_list.rds"))
save(ttopList, file = file.path(output, "ttopList.RData"))