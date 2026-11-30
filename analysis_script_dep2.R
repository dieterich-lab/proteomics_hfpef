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
min_obs <- 2
do_filter <- TRUE
n_obs <- function(se, cond) rowSums(!is.na(assay(se)[, colData(se)$condition == cond, drop = FALSE]))
fc_cut  <- log2(1.5)
fdr_cut <- 0.05

## ======================= differnence analysis =======================
test_diff_block <- function(se, tests) {
  cd <- as.data.frame(colData(se))
  mat <- assay(se)
  design <- model.matrix(~ 0 + condition, data = cd)
  colnames(design) <- levels(factor(cd$condition))
  block <- factor(cd$replicate)
  rho <- duplicateCorrelation(mat, design, block = block)$consensus.correlation
  print(rho)
  fit <- lmFit(mat, design, block = block, correlation = rho)
  cm <- makeContrasts(contrasts = gsub("_vs_", "-", tests), levels = design)
  colnames(cm) <- tests
  fit <- eBayes(contrasts.fit(fit, cm))
  for (tst in tests) {
    rowData(se)[[paste0(tst, "_diff")]] <- fit$coefficients[, tst]
    rowData(se)[[paste0(tst, "_p.val")]] <- fit$p.value[, tst]
    rowData(se)[[paste0(tst, "_t")]] <- fit$t[, tst]
  }
  return(se)
}


## 1.Loading combining data + annotating samples
metadata <- read.delim(file.path(wdir, "Metadata.txt"), check.names = FALSE)
raw_protein_table <- read.delim(file.path(wdir, "PG_OutputTable_raw.txt"), check.names = FALSE)
replaced_samples <- sub("_riso_", "_", grep("_riso_", metadata$sample_name, value = TRUE))
#replaced_samples <- character(0)
metadata <- metadata[!grepl("Pool_", metadata$sample_name, fixed = TRUE) & !metadata$sample_name %in% replaced_samples, ]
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
  label     = metadata$sample_name,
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
  se_sub <- se_sub[rowSums(!is.na(assay(se_sub))) > 0, ]
  orig_cond <- colData(se_sub)$condition
  
  # normalize and impute
  norm_sub <- normalize_vsn(se_sub)
  set.seed(42)
  imp_sub <- DEP2::impute(norm_sub, fun = "MinProb", q = 0.01)
  print(plot_imputation(norm_sub, imp_sub))
  sub_info <- as.data.frame(colData(imp_sub))
  #assay(imp_sub) <- limma::removeBatchEffect(
  #  assay(imp_sub),
  #  batch = factor(sub_info$replicate),
  #  design = model.matrix(~ 0 + condition, data = sub_info)
  #)
  imp_list[[nm]] <- imp_sub
  print(plot_normalization(se_sub, norm_sub))
  # test
  g <- expand.grid(tissue = unique(sub_info$tissue), duration = unique(sub_info$duration), stringsAsFactors = FALSE)
  tests <- paste0("HFD_", g$tissue, "_", g$duration, "_vs_ctrl_", g$tissue, "_", g$duration)
  #diff_sub <- DEP2::test_diff(imp_sub, type = "manual", test = tests, fdr.type = "BH")
  diff_sub <- test_diff_block(imp_sub, tests)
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
      t = ttop_sub[[paste0(tst, "_t")]],
      p.val = raw_p,
      imputed = (n_case_obs < n_case_tot) | (n_ctrl_obs < n_ctrl_tot),
      p.adj = p.adjust(ifelse(keep, raw_p, NA_real_), method = "BH"),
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
  print(wrap_plots(plist, ncol = 2) +
          plot_layout(guides = "collect") +
          plot_annotation(title = paste("PCA -", nm), subtitle = "circled = re-isolated (riso) samples; numbers = replicate"))
  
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
          labs(title = paste("Detected proteins per sample -", nm),
               x = NULL, y = "n proteins") +
          theme_classic(base_size = 8) +
          theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
                strip.background = element_blank(),
                strip.text = element_text(face = "bold", size = 9),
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


## 6.plot the volcano
cols    <- c(Down = "#3C5488", Stable = "grey75", Up = "#E64B35")
n_label <- 15
fig_w   <- 4.2
fig_h   <- 5.0
theme_nat <- theme_classic(base_size = 7) +
  theme(axis.line = element_line(linewidth = 0.4),
        axis.ticks = element_line(linewidth = 0.4),
        axis.text = element_text(colour = "black", size = 9),
        axis.title = element_text(size = 10),
        plot.title = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 8, colour = "grey30"),
        plot.caption = element_text(size = 6, hjust = 0, colour = "grey20", lineheight = 1.1),
        plot.title.position = "plot",
        plot.caption.position = "plot",
        plot.margin = margin(6, 8, 6, 6),
        legend.position = "bottom",
        legend.box = "vertical",
        legend.box.just = "left",
        legend.title = element_blank(),
        legend.text = element_text(size = 8),
        legend.key.size = unit(3.5, "mm"),
        legend.spacing.y = unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-2, 0, 0, 0))

cap_txt <- paste0(
  "Moderated t-test (limma with within-mouse correlation), BH-adjusted P values. ",
  "Significant: adj. P < ", fdr_cut, " and |log2FC| >= log2(1.5). ",
  "Filter: >= ", min_obs, " observed values in at least one group of the contrast; ",
  "global VSN normalization; MinProb imputation (q = 0.01, seed 42). ",
  "Open symbols: proteins containing imputed values in the contrasted groups.")
cap_wrapped <- paste(strwrap(cap_txt, width = 75), collapse = "\n")

all_ttop <- do.call(rbind, lapply(ttopList, function(x) x[, c("diff", "p.adj")]))
y_lim <- c(0, ceiling(max(-log10(all_ttop$p.adj[all_ttop$p.adj > 0]), na.rm = TRUE)))
x_max <- ceiling(max(abs(all_ttop$diff), na.rm = TRUE))
x_lim <- c(-x_max, x_max)

graphics.off()
pdf(file.path(output, "Volcano_all_comparisons.pdf"),
    width = fig_w, height = fig_h, useDingbats = FALSE)
for (tst in names(ttopList)) {
  ttop <- ttopList[[tst]]
  ttop <- ttop[!is.na(ttop$p.adj), ]
  ttop$imputed    <- factor(as.character(ttop$imputed), levels = c("FALSE", "TRUE"))
  ttop$expression <- factor(ttop$expression, levels = c("Down", "Stable", "Up"))
  g1 <- sub(";.*", "", ttop$gene_symbol)
  ttop$label <- ifelse(ttop$expression != "Stable" & nzchar(g1), g1, NA)
  n_up <- sum(ttop$expression == "Up",   na.rm = TRUE)
  n_down <- sum(ttop$expression == "Down", na.rm = TRUE)
  n_all <- nrow(ttop)
  d_stable <- ttop[ttop$expression == "Stable", ]
  d_sig <- ttop[ttop$expression != "Stable", ]
  d_lab <- d_sig[!is.na(d_sig$label), ]
  d_lab <- d_lab[order(d_lab$p.adj), ][seq_len(min(n_label, nrow(d_lab))), ]
  p <- ggplot(mapping = aes(x = diff, y = -log10(p.adj), colour = expression, shape = imputed)) +
    geom_vline(xintercept = c(-fc_cut, fc_cut), colour = "grey40", linewidth = 0.25, linetype = "dashed") +
    geom_hline(yintercept = -log10(fdr_cut),     colour = "grey40", linewidth = 0.25, linetype = "dashed") +
    geom_point(data = d_stable, size = 1.0, alpha = 0.6, stroke = 0.4) +
    geom_point(data = d_sig,    size = 2.0, alpha = 0.9, stroke = 0.6) +
    geom_text_repel(data = d_lab, aes(label = label), colour = "black",
                    size = 2.8, segment.size = 0.2, segment.colour = "grey50",
                    min.segment.length = 0.1, box.padding = 0.25,
                    max.overlaps = Inf, seed = 1) +
    scale_colour_manual(values = cols, drop = FALSE,
                        labels = c(Down = paste0("Down (n=", n_down, ")"),
                                   Stable = paste0("n.s. (n=", n_all - n_up - n_down, ")"),
                                   Up = paste0("Up (n=", n_up, ")"))) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), drop = FALSE,
                       labels = c(`FALSE` = "Observed", `TRUE` = "Imputed")) +
    guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 16, size = 2)),
           shape  = guide_legend(order = 2, nrow = 1, override.aes = list(colour = "black", size = 2))) +
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(title    = gsub("_", " ", tst),
         subtitle = paste0("n = ", attr(ttopList[[tst]], "n_case"), " vs ", attr(ttopList[[tst]], "n_control"), " per group; ", n_all, " proteins tested"),
         caption  = cap_wrapped,
         x = expression(log[2]~FC),
         y = expression(-log[10]~adj.~italic(P))) + theme_nat
  print(p)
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




## ===== RV volcano plots (all 4 time points) with sample X13_RV excluded =====
drop_label <- "X13_RV"
chk_dir <- file.path(output, "X13_check"); dir.create(chk_dir, showWarnings = FALSE)

## 1. Remove the sample and rerun the RV pipeline (same steps as the main script)
se_rv   <- sub_list[["all"]]
se_drop <- se_rv[, colData(se_rv)$label != drop_label]

filt <- filter_se(se_drop, thr = thr_val)           # filter
norm <- normalize_vsn(filt)                         # VSN normalization within RV
set.seed(42)
imp  <- DEP2::impute(norm, fun = "MinProb", q = 0.01)   # MinProb imputation

info  <- as.data.frame(colData(imp))
g     <- expand.grid(tissue = unique(info$tissue), duration = unique(info$duration),
                     stringsAsFactors = FALSE)
# order time points: Day 3, Week 1, Week 5, Week 9
g     <- g[order(grepl("Week", g$duration), as.numeric(gsub("\\D", "", g$duration))), ]
tests <- paste0("HFD_", g$tissue, "_", g$duration, "_vs_ctrl_", g$tissue, "_", g$duration)

dif <- DEP2::test_diff(imp, type = "manual", test = tests, fdr.type = "BH")
tt  <- as.data.frame(rowData(dif))
tt$gene_symbol <- protein_annot$Genes[match(tt$name, protein_annot$ProteinGroups)]

## 2. Collect results for each time point
ttop_drop <- list()
for (tst in tests) {
  p <- tt[[paste0(tst, "_p.val")]]
  d <- data.frame(ProteinGroups = tt$name, gene_symbol = tt$gene_symbol,
                  diff = tt[[paste0(tst, "_diff")]], p.val = p,
                  p.adj = p.adjust(p, method = "BH"), imputed = tt$imputed)
  d$expression <- ifelse(d$p.adj < fdr_cut & abs(d$diff) >= fc_cut,
                         ifelse(d$diff > 0, "Up", "Down"), "Stable")
  cmp <- strsplit(tst, "_vs_")[[1]]
  attr(d, "n_case")    <- sum(info$condition == cmp[1])
  attr(d, "n_control") <- sum(info$condition == cmp[2])
  ttop_drop[[tst]] <- d
}

## 3. Common axis limits and caption
all_d <- do.call(rbind, lapply(ttop_drop, function(x) x[, c("diff", "p.adj")]))
y_lim <- c(0, ceiling(max(-log10(all_d$p.adj[all_d$p.adj > 0]), na.rm = TRUE)))
x_max <- ceiling(max(abs(all_d$diff), na.rm = TRUE))
x_lim <- c(-x_max, x_max)

cap_txt <- paste0(
  "Sample ", drop_label, " excluded. ",
  "Moderated t-test (limma via DEP2, manual contrasts), BH-adjusted P values. ",
  "Significant: adj. P < ", fdr_cut, " and |log2FC| >= log2(1.5). ",
  "Filter: <= ", thr_val, " missing value per condition in at least one condition; ",
  "VSN normalization within tissue; MinProb imputation (q = 0.01, seed 42). ",
  "Open symbols: proteins containing imputed values.")
cap_wrapped <- paste(strwrap(cap_txt, width = 75), collapse = "\n")

## 4. Volcano plot function
volcano_one <- function(ttop, title) {
  ttop$imputed    <- factor(as.character(ttop$imputed), levels = c("FALSE", "TRUE"))
  ttop$expression <- factor(ttop$expression, levels = c("Down", "Stable", "Up"))
  g1 <- sub(";.*", "", ttop$gene_symbol)            # first gene name of a protein group
  ttop$label <- ifelse(ttop$expression != "Stable" & nzchar(g1), g1, NA)
  n_up   <- sum(ttop$expression == "Up",   na.rm = TRUE)
  n_down <- sum(ttop$expression == "Down", na.rm = TRUE)
  n_all  <- nrow(ttop)
  d_stable <- ttop[ttop$expression == "Stable", ]
  d_sig    <- ttop[ttop$expression != "Stable", ]
  d_lab    <- d_sig[!is.na(d_sig$label), ]
  d_lab    <- d_lab[order(d_lab$p.adj), ][seq_len(min(n_label, nrow(d_lab))), ]  # label top hits
  ggplot(mapping = aes(x = diff, y = -log10(p.adj), colour = expression, shape = imputed)) +
    geom_vline(xintercept = c(-fc_cut, fc_cut), colour = "grey40", linewidth = 0.25, linetype = "dashed") +
    geom_hline(yintercept = -log10(fdr_cut),     colour = "grey40", linewidth = 0.25, linetype = "dashed") +
    geom_point(data = d_stable, size = 1.0, alpha = 0.6, stroke = 0.4) +
    geom_point(data = d_sig,    size = 2.0, alpha = 0.9, stroke = 0.6) +
    geom_text_repel(data = d_lab, aes(label = label), colour = "black", size = 2.8,
                    segment.size = 0.2, segment.colour = "grey50", min.segment.length = 0.1,
                    box.padding = 0.25, max.overlaps = Inf, seed = 1) +
    scale_colour_manual(values = cols, drop = FALSE,
                        labels = c(Down   = paste0("Down (n=", n_down, ")"),
                                   Stable = paste0("n.s. (n=", n_all - n_up - n_down, ")"),
                                   Up     = paste0("Up (n=", n_up, ")"))) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), drop = FALSE,
                       labels = c(`FALSE` = "Observed", `TRUE` = "Imputed")) +
    guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 16, size = 2)),
           shape  = guide_legend(order = 2, nrow = 1, override.aes = list(colour = "black", size = 2))) +
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(title    = title,
         subtitle = paste0("n = ", attr(ttop, "n_case"), " vs ", attr(ttop, "n_control"),
                           " per group; ", n_all, " proteins tested"),
         caption  = cap_wrapped,
         x = expression(log[2]~FC),
         y = expression(-log[10]~adj.~italic(P))) +
    theme_nat
}

## 5. Draw one page per time point and save
graphics.off()
pdf(file.path(chk_dir, "Volcano_RV_without_X13.pdf"),
    width = fig_w, height = fig_h, useDingbats = FALSE)
for (tst in tests) {
  print(volcano_one(ttop_drop[[tst]], paste(gsub("_", " ", tst), "(X13_RV excluded)")))
}
dev.off()

## 6. Summary table and saved results
summ_drop <- do.call(rbind, lapply(names(ttop_drop), function(n) {
  x <- ttop_drop[[n]]
  data.frame(contrast = n, n_tested = nrow(x),
             Up = sum(x$expression == "Up"), Down = sum(x$expression == "Down"),
             sig_with_imputed = sum(x$expression != "Stable" & x$imputed, na.rm = TRUE))
}))
print(summ_drop)
write.csv(summ_drop, file.path(chk_dir, "summary_RV_without_X13.csv"), row.names = FALSE)
save(ttop_drop, file = file.path(chk_dir, "ttop_RV_without_X13.RData"))