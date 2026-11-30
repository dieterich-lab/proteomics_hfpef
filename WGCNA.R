library(WGCNA)
library(SummarizedExperiment)
library(dynamicTreeCut)
library(limma)
library(pheatmap)

## ======================= Settings =======================

output <- "HFpEF_output"

method <- "WGCNA"       # "WGCNA" or "hclust"

min_module_size <- 30
deep_split <- 2
merge_cut <- 0.25
soft_power <- NULL
padj_cut <- 0.05

tissue_levels <- c("LV", "RV", "AT")
time_levels <- c("Day 3", "Week 1", "Week 5", "Week 9")
diet_levels <- c("ctrl", "HFD")

output <- normalizePath(output, mustWork = TRUE)

out_dir <- file.path(output, method)
qc_dir <- file.path(out_dir, "QC")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(42)
allowWGCNAThreads()

heat_colors <- colorRampPalette(
  c("#3C5488", "white", "#E64B35")
)(100)

## ======================= Load data =======================

input_file <- file.path(output, "data_imp_list.rds")

message("Input: ", input_file)
message("Output: ", out_dir)

imp_list <- readRDS(input_file)

se <- imp_list[["all"]]

datExpr <- t(assay(se))
meta <- as.data.frame(colData(se))

# Remove invalid samples and proteins
gsg <- goodSamplesGenes(datExpr, verbose = 3)

datExpr <- datExpr[
  gsg$goodSamples,
  gsg$goodGenes,
  drop = FALSE
]

meta <- meta[gsg$goodSamples, , drop = FALSE]

# Standardize metadata
meta$tissue <- factor(
  toupper(meta$tissue),
  levels = tissue_levels
)

meta$duration <- factor(
  gsub("_", " ", meta$duration),
  levels = time_levels
)

meta$treatment <- factor(
  meta$treatment,
  levels = diet_levels
)

meta$mouse_id <- factor(meta$replicate)

stopifnot(
  !anyNA(meta$tissue),
  !anyNA(meta$duration),
  !anyNA(meta$treatment),
  !anyNA(meta$mouse_id)
)

# Define experimental conditions
meta$condition <- paste(
  meta$tissue,
  gsub(" ", "", meta$duration),
  meta$treatment,
  sep = "_"
)

# Order samples by tissue, time and diet
sample_order <- with(
  meta,
  order(tissue, duration, treatment, mouse_id)
)

datExpr <- datExpr[sample_order, , drop = FALSE]
meta <- meta[sample_order, , drop = FALSE]

message("Samples: ", nrow(datExpr))
message("Proteins: ", ncol(datExpr))


## ======================= Clustering =======================

if (method == "WGCNA") {
  
  # Select soft-thresholding power
  powers <- c(1:10, seq(12, 30, 2))
  
  sft <- pickSoftThreshold(
    datExpr,
    powerVector = powers,
    networkType = "signed",
    RsquaredCut = 0.8,
    verbose = 3
  )
  
  pdf(
    file.path(qc_dir, "soft_threshold.pdf"),
    width = 9,
    height = 4.5
  )
  
  par(mfrow = c(1, 2))
  
  signed_r2 <- -sign(sft$fitIndices[, 3]) *
    sft$fitIndices[, 2]
  
  plot(
    powers,
    signed_r2,
    type = "b",
    pch = 19,
    xlab = "Soft threshold power",
    ylab = "Signed scale-free topology R2"
  )
  
  abline(h = 0.8, col = "red", lty = 2)
  
  plot(
    powers,
    sft$fitIndices[, 5],
    type = "b",
    pch = 19,
    xlab = "Soft threshold power",
    ylab = "Mean connectivity"
  )
  
  dev.off()
  
  if (is.null(soft_power)) {
    soft_power <- sft$powerEstimate
  }
  
  if (is.na(soft_power)) {
    soft_power <- 6
    warning("Automatic power selection failed. Using power 6.")
  }
  
  message("Soft threshold power: ", soft_power)
  
  # Construct signed adjacency and TOM
  adj <- adjacency(
    datExpr,
    power = soft_power,
    type = "signed"
  )
  
  TOM <- TOMsimilarity(
    adj,
    TOMType = "signed"
  )
  
  diss <- 1 - TOM
  
  rm(adj, TOM)
  gc()
  
} else if (method == "hclust") {
  
  # Direct correlation-based clustering
  diss <- 1 - cor(datExpr)
  
} else {
  
  stop("Unknown clustering method.")
  
}

diag(diss) <- 0

# Hierarchical clustering
hc <- hclust(
  as.dist(diss),
  method = "average"
)

# Detect modules using dynamic tree cut
clusters <- cutreeDynamic(
  dendro = hc,
  distM = diss,
  deepSplit = deep_split,
  minClusterSize = min_module_size,
  pamRespectsDendro = FALSE
)

module_colors <- labels2colors(clusters)

rm(diss)
gc()

# Merge modules with similar eigengenes
if (length(setdiff(unique(module_colors), "grey")) > 1) {
  
  merged <- mergeCloseModules(
    datExpr,
    module_colors,
    cutHeight = merge_cut,
    verbose = 3
  )
  
  module_colors <- merged$colors
}

names(module_colors) <- colnames(datExpr)

print(table(module_colors))

# Save clustering dendrogram
pdf(
  file.path(qc_dir, "dendrogram.pdf"),
  width = 12,
  height = 5
)

plotDendroAndColors(
  hc,
  module_colors,
  "Modules",
  dendroLabels = FALSE,
  hang = 0.03
)

dev.off()


## ======================= Module eigengenes =======================

# Calculate the first principal component of each module
ME <- moduleEigengenes(
  datExpr,
  colors = module_colors,
  excludeGrey = TRUE,
  align = "along average"
)$eigengenes

ME <- orderMEs(ME)

if (ncol(ME) == 0) {
  stop("No valid modules identified.")
}

# Standardize eigengenes for comparable effect sizes
ME <- as.data.frame(scale(ME))

module_order <- sub("^ME", "", colnames(ME))

module_sizes <- table(module_colors)

module_labels <- setNames(
  paste0(
    module_order,
    " (n=",
    module_sizes[module_order],
    ")"
  ),
  module_order
)

message("Number of modules: ", ncol(ME))

# Save module membership
module_table <- data.frame(
  ProteinGroups = colnames(datExpr),
  module = module_colors,
  stringsAsFactors = FALSE
)

# Calculate correlation with the assigned module eigengene
module_table$kME <- vapply(
  seq_len(nrow(module_table)),
  function(i) {
    
    nm <- paste0("ME", module_table$module[i])
    
    if (!nm %in% colnames(ME)) {
      return(NA_real_)
    }
    
    cor(datExpr[, i], ME[[nm]])
  },
  numeric(1)
)

write.csv(
  module_table,
  file.path(out_dir, "module_members.csv"),
  row.names = FALSE
)


## ======================= Statistical model =======================

# Fit a full factorial model with mouse-level blocking
ME_mat <- t(as.matrix(ME))

design <- model.matrix(
  ~ tissue * treatment * duration,
  data = meta,
  contrasts.arg = list(
    tissue = contr.sum,
    treatment = contr.sum,
    duration = contr.sum
  )
)

stopifnot(qr(design)$rank == ncol(design))

corfit <- duplicateCorrelation(
  ME_mat,
  design,
  block = meta$mouse_id
)

rho <- corfit$consensus.correlation

if (!is.finite(rho)) {
  stop("Failed to estimate within-mouse correlation.")
}

message("Within-mouse correlation: ", rho)

fit <- lmFit(
  ME_mat,
  design,
  block = meta$mouse_id,
  correlation = rho
)

fit_global <- eBayes(fit)


## ======================= Global association =======================

# Test each main effect and interaction
term_names <- attr(
  terms(~ tissue * treatment * duration),
  "term.labels"
)

global_res <- do.call(
  rbind,
  lapply(seq_along(term_names), function(i) {
    
    idx <- which(
      attr(design, "assign") == i
    )
    
    tab <- topTable(
      fit_global,
      coef = idx,
      number = Inf,
      sort.by = "none"
    )
    
    data.frame(
      module = sub("^ME", "", rownames(tab)),
      term = term_names[i],
      p.val = tab$P.Value,
      p.adj = tab$adj.P.Val
    )
  })
)

write.csv(
  global_res,
  file.path(out_dir, "module_association.csv"),
  row.names = FALSE
)


## ======================= Diet contrasts =======================

# Define the 12 tissue-specific and time-specific comparisons
grid <- expand.grid(
  duration = time_levels,
  tissue = tissue_levels,
  stringsAsFactors = FALSE
)

grid$contrast <- paste(
  grid$tissue,
  gsub(" ", "", grid$duration),
  sep = "_"
)

# Construct prediction design matrices
make_design <- function(diet) {
  
  newdata <- data.frame(
    tissue = factor(
      grid$tissue,
      levels = tissue_levels
    ),
    duration = factor(
      grid$duration,
      levels = time_levels
    ),
    treatment = factor(
      rep(diet, nrow(grid)),
      levels = diet_levels
    )
  )
  
  model.matrix(
    ~ tissue * treatment * duration,
    data = newdata,
    contrasts.arg = attr(design, "contrasts")
  )
}

design_hfd <- make_design("HFD")
design_ctrl <- make_design("ctrl")

# HFD minus control
contrast_mat <- t(design_hfd - design_ctrl)

stopifnot(
  identical(rownames(contrast_mat), colnames(design))
)

colnames(contrast_mat) <- grid$contrast

# Test contrasts using the same fitted model
fit2 <- contrasts.fit(fit, contrast_mat)
fit2 <- eBayes(fit2)

module_res <- do.call(
  rbind,
  lapply(seq_len(nrow(grid)), function(i) {
    
    data.frame(
      module = sub("^ME", "", rownames(ME_mat)),
      tissue = grid$tissue[i],
      duration = grid$duration[i],
      contrast = grid$contrast[i],
      effect = fit2$coefficients[, i],
      t = fit2$t[, i],
      p.val = fit2$p.value[, i],
      p.adj = p.adjust(
        fit2$p.value[, i],
        method = "BH"
      )
    )
  })
)

write.csv(
  module_res,
  file.path(out_dir, "module_contrasts.csv"),
  row.names = FALSE
)


## ======================= Plot settings =======================

# Use identical module order across all figures
module_annotation_colors <- setNames(
  module_order,
  module_order
)

module_annotation_colors <- c(
  module_annotation_colors,
  grey = "grey70"
)

annotation_colors <- list(
  Module = module_annotation_colors,
  Tissue = c(
    LV = "#4DBBD5",
    RV = "#00A087",
    AT = "#EFC000"
  ),
  Diet = c(
    ctrl = "#3C5488",
    HFD = "#E64B35"
  ),
  Time = setNames(
    c("#E8E8E8", "#BDBDBD", "#969696", "#525252"),
    time_levels
  )
)

# Define the 24 experimental conditions
groups <- unique(meta$condition)

group_meta <- meta[
  match(groups, meta$condition),
  ,
  drop = FALSE
]

anno_col <- data.frame(
  Tissue = group_meta$tissue,
  Time = group_meta$duration,
  Diet = group_meta$treatment,
  row.names = groups
)

# Calculate condition means for plotting only
group_mean <- function(x) {
  
  result <- sapply(
    groups,
    function(g) {
      rowMeans(
        x[, meta$condition == g, drop = FALSE]
      )
    }
  )
  
  colnames(result) <- groups
  
  result
}

# Standardize protein expression across all samples
protein_z <- t(scale(datExpr))

stopifnot(all(is.finite(protein_z)))

# Average biological replicates after standardization
protein_mean <- group_mean(protein_z)

# Use the same color range for expression heatmaps
expr_breaks <- seq(
  -2.5, 2.5,
  length.out = length(heat_colors) + 1
)

# Define tissue boundaries
col_gaps <- head(
  cumsum(rle(as.character(group_meta$tissue))$lengths),
  -1
)

# Define short condition labels
condition_labels <- paste(
  group_meta$duration,
  group_meta$treatment,
  sep = "\n"
)

# Generate significance labels
sig_labels <- function(p) {
  
  ifelse(
    is.na(p), "",
    ifelse(
      p < 0.001, "***",
      ifelse(
        p < 0.01, "**",
        ifelse(p < 0.05, "*", "")
      )
    )
  )
}


## ======================= Figure 1: Protein heatmap =======================

# Preserve dendrogram order within each module
all_module_order <- c(
  module_order,
  setdiff(unique(module_colors), module_order)
)

ord <- hc$order

ord <- ord[
  order(
    match(module_colors[ord], all_module_order)
  )
]

protein_plot <- protein_mean[
  ord,
  ,
  drop = FALSE
]

anno_row <- data.frame(
  Module = module_colors[ord],
  row.names = rownames(protein_plot)
)

row_gaps <- head(
  cumsum(rle(module_colors[ord])$lengths),
  -1
)

pheatmap(
  protein_plot,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = FALSE,
  show_colnames = TRUE,
  labels_col = condition_labels,
  annotation_row = anno_row,
  annotation_col = anno_col,
  annotation_colors = annotation_colors,
  annotation_names_row = FALSE,
  gaps_row = row_gaps,
  gaps_col = col_gaps,
  color = heat_colors,
  breaks = expr_breaks,
  border_color = NA,
  fontsize = 9,
  fontsize_col = 8,
  angle_col = "90",
  main = "Protein co-expression modules (row Z-score)",
  filename = file.path(
    out_dir,
    "01_protein_heatmap.pdf"
  ),
  width = 11,
  height = 12
)


## ======================= Figure 2: Module heatmap =======================

# Average standardized eigengenes by condition
ME_mean <- group_mean(ME_mat)

rownames(ME_mean) <- sub(
  "^ME", "", rownames(ME_mean)
)

ME_mean <- ME_mean[
  module_order,
  ,
  drop = FALSE
]

anno_module <- data.frame(
  Module = module_order,
  row.names = module_order
)

pheatmap(
  ME_mean,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  labels_row = unname(module_labels[module_order]),
  labels_col = condition_labels,
  annotation_row = anno_module,
  annotation_col = anno_col,
  annotation_colors = annotation_colors,
  annotation_names_row = FALSE,
  gaps_col = col_gaps,
  color = heat_colors,
  breaks = expr_breaks,
  border_color = "white",
  fontsize = 9,
  fontsize_col = 8,
  angle_col = "90",
  main = "Module eigengene expression (Z-score)",
  filename = file.path(
    out_dir,
    "02_module_heatmap.pdf"
  ),
  width = 11,
  height = max(4.5, ncol(ME) * 0.3 + 2.5)
)


## ======================= Figure 3: Diet effect heatmap =======================

# Convert contrast results to module-by-contrast matrices
effect_mat <- matrix(
  NA_real_,
  nrow = length(module_order),
  ncol = nrow(grid),
  dimnames = list(
    module_order,
    grid$contrast
  )
)

fdr_mat <- effect_mat

for (i in seq_len(nrow(module_res))) {
  
  nm <- module_res$module[i]
  ct <- module_res$contrast[i]
  
  effect_mat[nm, ct] <- module_res$effect[i]
  fdr_mat[nm, ct] <- module_res$p.adj[i]
}

# Use symmetric limits around zero
effect_limit <- max(
  abs(effect_mat),
  na.rm = TRUE
)

effect_limit <- max(effect_limit, 0.1)

effect_breaks <- seq(
  -effect_limit,
  effect_limit,
  length.out = length(heat_colors) + 1
)

anno_contrast <- data.frame(
  Tissue = factor(
    grid$tissue,
    levels = tissue_levels
  ),
  row.names = grid$contrast
)

pheatmap(
  effect_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  labels_row = unname(module_labels[module_order]),
  labels_col = grid$duration,
  annotation_row = anno_module,
  annotation_col = anno_contrast,
  annotation_colors = annotation_colors,
  annotation_names_row = FALSE,
  gaps_col = c(4, 8),
  color = heat_colors,
  breaks = effect_breaks,
  display_numbers = sig_labels(fdr_mat),
  number_color = "black",
  fontsize_number = 10,
  border_color = "white",
  fontsize = 10,
  angle_col = "45",
  main = "Diet effect: HFD - Control (standardized ME)",
  filename = file.path(
    out_dir,
    "03_module_diet_effect.pdf"
  ),
  width = 9,
  height = max(4, ncol(ME) * 0.3 + 2)
)


## ======================= Figure 4: Global association =======================

# Construct module-by-model-term FDR matrix
assoc_mat <- matrix(
  NA_real_,
  nrow = length(module_order),
  ncol = length(term_names),
  dimnames = list(
    module_order,
    term_names
  )
)

for (i in seq_len(nrow(global_res))) {
  
  assoc_mat[
    global_res$module[i],
    global_res$term[i]
  ] <- global_res$p.adj[i]
}

# Transform FDR for visualization
assoc_score <- -log10(
  pmax(assoc_mat, 1e-300)
)

# Cap extreme values to improve visual contrast
assoc_score <- pmin(assoc_score, 10)

term_labels <- c(
  tissue = "Tissue",
  treatment = "Diet",
  duration = "Time",
  "tissue:treatment" = "Tissue x Diet",
  "tissue:duration" = "Tissue x Time",
  "treatment:duration" = "Diet x Time",
  "tissue:treatment:duration" = "Tissue x Diet x Time"
)

pheatmap(
  assoc_score,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  labels_row = unname(module_labels[module_order]),
  labels_col = unname(term_labels[term_names]),
  annotation_row = anno_module,
  annotation_colors = annotation_colors,
  annotation_names_row = FALSE,
  color = colorRampPalette(
    c("white", "#F4A582", "#B2182B")
  )(100),
  breaks = seq(0, 10, length.out = 101),
  legend_breaks = c(0, 2, 4, 6, 8, 10),
  legend_labels = c("0", "2", "4", "6", "8", "10+"),
  display_numbers = sig_labels(assoc_mat),
  number_color = "black",
  fontsize_number = 10,
  border_color = "white",
  fontsize = 10,
  angle_col = "45",
  main = "Module association (-log10 FDR)",
  filename = file.path(
    out_dir,
    "04_module_association.pdf"
  ),
  width = 8,
  height = max(4, ncol(ME) * 0.3 + 2)
)


## ======================= Save results =======================

saveRDS(
  list(
    method = method,
    soft_power = soft_power,
    metadata = meta,
    module_members = module_table,
    module_colors = module_colors,
    module_eigengenes = ME,
    module_sizes = module_sizes,
    module_contrasts = module_res,
    module_association = global_res,
    protein_group_means = protein_mean,
    module_group_means = ME_mean,
    within_mouse_correlation = rho,
    dendrogram = hc
  ),
  file.path(out_dir, "module_results.rds")
)

message("Analysis completed.")
message("Results saved to: ", out_dir)