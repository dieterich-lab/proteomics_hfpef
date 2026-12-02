library(WGCNA)
library(SummarizedExperiment)
library(dynamicTreeCut)
library(limma)
library(pheatmap)
library(clusterProfiler)
library(stringr)

## ======================= Settings =======================
output          <- "HFpEF_output"
species         <- "mouse"           # "mouse" or "human"
method          <- "WGCNA"           # "WGCNA" or "hclust"
min_module_size <- 30
deep_split      <- 2
merge_cut       <- 0.25
soft_power      <- NULL
run_go          <- TRUE              # TRUE: run GO BP enrichment and annotate module labels
exclude_regex   <- "keratin|keratinocyte|epiderm|cornif|skin" # set NULL to keep all terms
tissue_levels   <- c("LV", "RV", "AT")
time_levels     <- c("Day 3", "Week 1", "Week 5", "Week 9")
diet_levels     <- c("ctrl", "HFD")

if (species == "mouse") {
  library(org.Mm.eg.db); OrgDb <- org.Mm.eg.db
} else {
  library(org.Hs.eg.db); OrgDb <- org.Hs.eg.db
}

output  <- normalizePath(output, mustWork = TRUE)
out_dir <- file.path(output, method)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(42)
allowWGCNAThreads()
heat_colors <- colorRampPalette(c("#3C5488", "white", "#E64B35"))(100)


## ======================= 1. Load & standardize data =======================
input_file <- file.path(output, "data_imp_list.rds")
message("Input: ", input_file)
message("Output: ", out_dir)
imp_list <- readRDS(input_file)
se       <- imp_list[["all"]]
datExpr  <- t(assay(se))
meta     <- as.data.frame(colData(se))

# Filter invalid samples and proteins
gsg     <- goodSamplesGenes(datExpr, verbose = 0)
datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
meta    <- meta[gsg$goodSamples, , drop = FALSE]

# Standardize experimental metadata
meta$tissue    <- factor(toupper(meta$tissue), levels = tissue_levels)
meta$duration  <- factor(gsub("_", " ", meta$duration), levels = time_levels)
meta$treatment <- factor(meta$treatment, levels = diet_levels)
meta$mouse_id  <- factor(meta$replicate)
stopifnot(
  !anyNA(meta$tissue),
  !anyNA(meta$duration),
  !anyNA(meta$treatment),
  !anyNA(meta$mouse_id)
)

# Order samples consistently by tissue, duration, diet, and mouse ID
sample_order <- with(meta, order(tissue, duration, treatment, mouse_id))
datExpr <- datExpr[sample_order, , drop = FALSE]
meta    <- meta[sample_order, , drop = FALSE]
message("Samples: ", nrow(datExpr), " | Proteins: ", ncol(datExpr))


## ======================= 2. Co-expression module detection =======================
if (method == "WGCNA") {
  powers <- c(1:10, seq(12, 30, 2))
  sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed",
                           RsquaredCut = 0.8, verbose = 0)
  if (is.null(soft_power)) soft_power <- sft$powerEstimate
  if (is.na(soft_power)) {
    soft_power <- 6
    warning("Automatic power selection failed. Falling back to power = 6.")
  }
  message("Soft threshold power: ", soft_power)
  
  adj  <- adjacency(datExpr, power = soft_power, type = "signed")
  TOM  <- TOMsimilarity(adj, TOMType = "signed")
  diss <- 1 - TOM
  rm(adj, TOM); gc()
} else if (method == "hclust") {
  diss <- 1 - cor(datExpr)
} else {
  stop("Unknown clustering method.")
}
diag(diss) <- 0

# Hierarchical clustering and dynamic tree cutting
hc <- hclust(as.dist(diss), method = "average")
clusters <- cutreeDynamic(
  dendro = hc,
  distM = diss,
  deepSplit = deep_split,
  minClusterSize = min_module_size,
  pamRespectsDendro = FALSE
)
module_colors <- labels2colors(clusters)
rm(diss); gc()

# Merge modules with highly correlated eigengenes
if (length(setdiff(unique(module_colors), "grey")) > 1) {
  merged <- mergeCloseModules(datExpr, module_colors, cutHeight = merge_cut, verbose = 0)
  module_colors <- merged$colors
}
names(module_colors) <- colnames(datExpr)
print(table(module_colors))


## ======================= 3. Module eigengenes & membership =======================
ME <- moduleEigengenes(datExpr, colors = module_colors, excludeGrey = TRUE,
                       align = "along average")$eigengenes
ME <- orderMEs(ME)
if (ncol(ME) == 0) stop("No valid co-expression modules identified.")

# Standardize eigengenes (mean = 0, SD = 1) for comparable effect sizes across modules
ME <- as.data.frame(scale(ME))
module_order <- sub("^ME", "", colnames(ME))
module_sizes <- table(module_colors)
message("Number of modules: ", ncol(ME))

# Map ProteinGroups to Gene Symbols from ttopList.RData (rowData(se) only contains DEP2 IDs)
load(file.path(output, "ttopList.RData"))
annot_df <- ttopList[[1]][, c("ProteinGroups", "gene_symbol")]
raw_genes <- sub(";.*", "", as.character(annot_df$gene_symbol[match(colnames(datExpr), annot_df$ProteinGroups)]))
raw_genes[is.na(raw_genes) | !nzchar(raw_genes)] <- colnames(datExpr)[is.na(raw_genes) | !nzchar(raw_genes)]

# Save module membership and kME (intramodular connectivity)
module_table <- data.frame(
  ProteinGroups = colnames(datExpr),
  gene          = raw_genes,
  module        = module_colors,
  stringsAsFactors = FALSE
)
module_table$kME <- vapply(seq_len(nrow(module_table)), function(i) {
  nm <- paste0("ME", module_table$module[i])
  if (!nm %in% colnames(ME)) return(NA_real_)
  cor(datExpr[, i], ME[[nm]])
}, numeric(1))

module_table <- module_table[order(module_table$module, -module_table$kME), ]
write.csv(module_table, file.path(out_dir, "module_members.csv"), row.names = FALSE)


## ======================= 4. Functional annotation (ORA GO:BP) =======================
module_labels <- setNames(
  paste0(module_order, " (n=", module_sizes[module_order], ")"),
  module_order
)

if (run_go) {
  bg_genes <- unique(module_table$gene)
  bg_genes <- bg_genes[!is.na(bg_genes) & nzchar(bg_genes)]
  
  valid_mod <- module_table[module_table$module %in% module_order, ]
  gene_lists <- split(valid_mod$gene, valid_mod$module)
  gene_lists <- lapply(gene_lists, function(g) unique(g[!is.na(g) & nzchar(g)]))
  
  ck <- tryCatch({
    compareCluster(
      geneCluster   = gene_lists,
      fun           = "enrichGO",
      OrgDb         = OrgDb,
      keyType       = "SYMBOL",
      ont           = "BP",
      universe      = bg_genes,
      pAdjustMethod = "BH",
      pvalueCutoff  = 0.05,
      qvalueCutoff  = 0.2
    )
  }, error = function(e) { message("GO enrichment skipped: ", e$message); NULL })
  
  if (!is.null(ck) && nrow(as.data.frame(ck)) > 0) {
    ck_simp <- simplify(ck, cutoff = 0.7, by = "p.adjust", select_fun = min)
    res_go  <- as.data.frame(ck_simp)
    if (!is.null(exclude_regex)) {
      res_go <- res_go[!grepl(exclude_regex, res_go$Description, ignore.case = TRUE), ]
    }
    write.csv(res_go, file.path(out_dir, "module_GO_enrichment.csv"), row.names = FALSE)
    
    # Append the top enriched GO BP term to each module row label for the heatmap
    if (nrow(res_go) > 0) {
      top_go <- res_go[!duplicated(res_go$Cluster), c("Cluster", "Description")]
      for (i in seq_len(nrow(top_go))) {
        mod_id <- as.character(top_go$Cluster[i])
        term_short <- str_trunc(top_go$Description[i], width = 42)
        module_labels[mod_id] <- paste0(module_labels[mod_id], " | ", term_short)
      }
    }
    message("GO enrichment completed: saved module_GO_enrichment.csv")
  }
}


## ======================= 5. Mixed-effects linear model & diet contrasts =======================
ME_mat <- t(as.matrix(ME))
design <- model.matrix(~ tissue * treatment * duration, data = meta,
                       contrasts.arg = list(
                         tissue    = contr.sum,
                         treatment = contr.sum,
                         duration  = contr.sum
                       )
)
stopifnot(qr(design)$rank == ncol(design))

# Account for repeated measurements across tissues within the same mouse
corfit <- duplicateCorrelation(ME_mat, design, block = meta$mouse_id)
rho <- corfit$consensus.correlation
if (!is.finite(rho)) stop("Failed to estimate within-mouse correlation.")
message("Within-mouse correlation: ", round(rho, 3))
fit <- lmFit(ME_mat, design, block = meta$mouse_id, correlation = rho)

# Define the 12 tissue x time diet contrasts (HFD vs. Control)
grid <- expand.grid(duration = time_levels, tissue = tissue_levels, stringsAsFactors = FALSE)
grid$contrast <- paste(grid$tissue, gsub(" ", "", grid$duration), sep = "_")

make_design <- function(diet) {
  newdata <- data.frame(
    tissue    = factor(grid$tissue, levels = tissue_levels),
    duration  = factor(grid$duration, levels = time_levels),
    treatment = factor(rep(diet, nrow(grid)), levels = diet_levels)
  )
  model.matrix(~ tissue * treatment * duration, data = newdata,
               contrasts.arg = attr(design, "contrasts"))
}

contrast_mat <- t(make_design("HFD") - make_design("ctrl"))
stopifnot(identical(rownames(contrast_mat), colnames(design)))
colnames(contrast_mat) <- grid$contrast

fit2 <- eBayes(contrasts.fit(fit, contrast_mat))

module_res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  data.frame(
    module   = sub("^ME", "", rownames(ME_mat)),
    tissue   = grid$tissue[i],
    duration = grid$duration[i],
    contrast = grid$contrast[i],
    effect   = fit2$coefficients[, i],
    t        = fit2$t[, i],
    p.val    = fit2$p.value[, i],
    p.adj    = p.adjust(fit2$p.value[, i], method = "BH"),
    stringsAsFactors = FALSE
  )
}))
write.csv(module_res, file.path(out_dir, "module_contrasts.csv"), row.names = FALSE)


## ======================= 6. Diet effect heatmap (with GO annotations) =======================
effect_mat <- matrix(NA_real_, nrow = length(module_order), ncol = nrow(grid),
                     dimnames = list(module_order, grid$contrast))
fdr_mat <- effect_mat

for (i in seq_len(nrow(module_res))) {
  effect_mat[module_res$module[i], module_res$contrast[i]] <- module_res$effect[i]
  fdr_mat[module_res$module[i], module_res$contrast[i]]    <- module_res$p.adj[i]
}

effect_limit  <- max(max(abs(effect_mat), na.rm = TRUE), 0.1)
effect_breaks <- seq(-effect_limit, effect_limit, length.out = length(heat_colors) + 1)

anno_module <- data.frame(Module = module_order, row.names = module_order)
anno_contrast <- data.frame(Tissue = factor(grid$tissue, levels = tissue_levels),
                            row.names = grid$contrast)
annotation_colors <- list(
  Module = setNames(module_order, module_order),
  Tissue = c(LV = "#4DBBD5", RV = "#00A087", AT = "#EFC000")
)

sig_labels <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01,  "**",
                       ifelse(p < 0.05,  "*", ""))))
}

pheatmap(
  effect_mat,
  cluster_rows         = FALSE,
  cluster_cols         = FALSE,
  labels_row           = unname(module_labels[module_order]),
  labels_col           = grid$duration,
  annotation_row       = anno_module,
  annotation_col       = anno_contrast,
  annotation_colors    = annotation_colors,
  annotation_names_row = FALSE,
  gaps_col             = c(4, 8),
  color                = heat_colors,
  breaks               = effect_breaks,
  display_numbers      = sig_labels(fdr_mat),
  number_color         = "black",
  fontsize_number      = 10,
  border_color         = "white",
  fontsize             = 9.5,
  angle_col            = "45",
  main                 = "Diet Effect: HFD vs. Control (Standardized Module Eigengene)",
  filename             = file.path(out_dir, "module_diet_effect.pdf"),
  width                = 11.5,
  height               = max(4.2, ncol(ME) * 0.35 + 2)
)


## ======================= 7. Save results =======================
saveRDS(
  list(
    method                   = method,
    soft_power               = soft_power,
    metadata                 = meta,
    module_members           = module_table,
    module_colors            = module_colors,
    module_eigengenes        = ME,
    module_sizes             = module_sizes,
    module_contrasts         = module_res,
    within_mouse_correlation = rho
  ),
  file.path(out_dir, "module_results.rds")
)
message("WGCNA and functional annotation completed.")