
test_wgcna_modules <- function(me_mat, meta, tests, block = FALSE) {
  stopifnot(identical(colnames(me_mat), rownames(meta)))
  cd <- droplevels(meta)
  design <- stats::model.matrix(~ 0 + condition, data = cd)
  colnames(design) <- levels(cd$condition)
  cm <- limma::makeContrasts(contrasts = gsub("_vs_", "-", tests), levels = design)
  colnames(cm) <- tests
  if (block) {
    mouse <- factor(cd$mouse)
    rho <- limma::duplicateCorrelation(me_mat, design, block = mouse)$consensus.correlation
    fit <- limma::lmFit(me_mat, design, block = mouse, correlation = rho)
  } else {
    fit <- limma::lmFit(me_mat, design)
  }
  
  fit <- limma::eBayes(limma::contrasts.fit(fit, cm), robust = TRUE)
  do.call(rbind, lapply(tests, function(tst) {
    data.frame(
      contrast = tst,
      module = sub("^ME", "", rownames(me_mat)),
      effect = fit$coefficients[, tst],
      p.val = fit$p.value[, tst],
      p.adj = stats::p.adjust(fit$p.value[, tst], method = "BH"),
      stringsAsFactors = FALSE
    )
  }))
}

run_wgcna <- function(
    se, out_dir, assay_name = "logcpm", min_module_size = 30, deep_split = 4, merge_cut = 0.25, soft_power = NULL, 
    use_block = FALSE, run_go = TRUE, exclude_regex = "keratin|keratinocyte|epiderm|cornif|skin") {
  
  library(WGCNA)
  library(SummarizedExperiment)
  library(edgeR)
  library(limma)
  library(pheatmap)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(stringr)
  stopifnot(assay_name %in% assayNames(se))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  set.seed(42)
  allowWGCNAThreads()
  heat_colors <- colorRampPalette(c("#3C5488", "white", "#E64B35"))(100)
  
  # ======================= 1. Prepare data =======================
  rd <- as.data.frame(rowData(se))
  meta <- as.data.frame(colData(se))
  expr <- assay(se, assay_name)
  datExpr <- t(as.matrix(expr))
  gsg <- WGCNA::goodSamplesGenes(datExpr, verbose = 0)
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
  meta <- meta[gsg$goodSamples, , drop = FALSE]
  sample_order <- with(meta, order(tissue, time, diet))
  datExpr <- datExpr[sample_order, , drop = FALSE]
  meta <- meta[sample_order, , drop = FALSE]
  message("Samples: ", nrow(datExpr), " | Genes: ", ncol(datExpr))
  
  datExpr_raw <- datExpr
  if (length(unique(meta$tissue)) > 1) {
    design_keep <- stats::model.matrix(~ time * diet, data = meta)
    datExpr_net <- t(limma::removeBatchEffect(
      t(datExpr_raw),
      batch = meta$tissue,
      design = design_keep
    ))
  } else {
    datExpr_net <- datExpr_raw
  }
  
  # ======================= 2. Module detection =======================
  if (is.null(soft_power)) {
    powers <- c(1:10, seq(12, 30, 2))
    sft <- pickSoftThreshold(
      datExpr_net,
      powerVector = powers,
      networkType = "signed",
      RsquaredCut = 0.8,
      verbose = 0
    )
    soft_power <- sft$powerEstimate
  }
  
  if (!is.finite(soft_power)) {
    soft_power <- 6
    warning("Automatic power selection failed; using power = 6.")
  }
  
  message("Soft threshold power: ", soft_power)
  
  net <- blockwiseModules(
    datExpr_net,
    power = soft_power,
    networkType = "signed",
    TOMType = "signed",
    minModuleSize = min_module_size,
    deepSplit = deep_split,
    mergeCutHeight = merge_cut,
    pamRespectsDendro = FALSE,
    numericLabels = FALSE,
    maxBlockSize = 20000,
    saveTOMs = FALSE,
    randomSeed = 42,
    verbose = 2
  )

  
  module_colors <- net$colors
  names(module_colors) <- colnames(datExpr)
  
  print(table(module_colors))
  
  # ======================= 3. Module eigengenes =======================
  ME <- moduleEigengenes(datExpr_raw, colors = module_colors, excludeGrey = TRUE, align = "along average")$eigengenes
  ME <- orderMEs(ME)
  if (ncol(ME) == 0) {
    stop("No valid co-expression modules identified.")
  }
  ME <- as.data.frame(scale(ME))
  module_order <- sub("^ME", "", colnames(ME))
  module_sizes <- table(module_colors)
  message("Number of modules: ", ncol(ME))
  # Gene annotation
  idx <- match(colnames(datExpr), rownames(se))
  stopifnot(!anyNA(idx))
  gene_ids <- rownames(se)[idx]
  if ("gene_symbol" %in% names(rd)) {
    raw_genes <- sub(";.*", "", as.character(rd$gene_symbol[idx]))
  } else {
    raw_genes <- AnnotationDbi::mapIds(
      org.Mm.eg.db,
      keys = sub("\\.[0-9]+$", "", gene_ids),
      column = "SYMBOL",
      keytype = "ENSEMBL",
      multiVals = "first"
    )
    raw_genes <- unname(raw_genes)
  }
  
  # Module membership
  module_table <- data.frame(
    gene_id = gene_ids,
    gene = raw_genes,
    module = module_colors,
    stringsAsFactors = FALSE
  )
  # Correlation with module eigengene
  module_table$kME <- vapply(
    seq_len(nrow(module_table)),
    function(i) {
      nm <- paste0("ME", module_table$module[i])
      if (!nm %in% colnames(ME)) {
        return(NA_real_)
      }
      cor(datExpr_raw[, i], ME[[nm]])
    },
    numeric(1)
  )
  
  module_table <- module_table[order(module_table$module, -module_table$kME),]
  write.csv(module_table, file.path(out_dir, "module_members.csv"), row.names = FALSE)
  # ======================= 4. GO BP enrichment =======================
  module_labels <- setNames(paste0(module_order, " (n=", module_sizes[module_order], ")"), module_order)
  res_go <- NULL
  if (run_go) {
    # All genes included in the network
    bg_genes <- unique(module_table$gene)
    bg_genes <- bg_genes[!is.na(bg_genes) & nzchar(bg_genes)]
    valid_mod <- module_table[module_table$module %in% module_order,]
    gene_lists <- split(valid_mod$gene, valid_mod$module)
    gene_lists <- lapply(gene_lists, function(g) {
      unique(g[!is.na(g) & nzchar(g)])
    })
    gene_lists <- gene_lists[lengths(gene_lists) > 0]
    ck <- tryCatch({
      compareCluster(
        geneCluster = gene_lists,
        fun = "enrichGO",
        OrgDb = org.Mm.eg.db,
        keyType = "SYMBOL",
        ont = "BP",
        universe = bg_genes,
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2
      )
      
    }, error = function(e) {
      message("GO enrichment skipped: ", e$message)
      NULL
    })
    
    if (!is.null(ck) && nrow(as.data.frame(ck)) > 0) {
      ck_simp <- clusterProfiler::simplify(ck, cutoff = 0.7, by = "p.adjust", select_fun = min)
      res_go <- as.data.frame(ck_simp)
      if (!is.null(exclude_regex)) {
        res_go <- res_go[!grepl(exclude_regex, res_go$Description, ignore.case = TRUE),]
      }
      res_go <- res_go[order(res_go$Cluster, res_go$p.adjust),]
      write.csv(res_go, file.path(out_dir, "module_GO_enrichment.csv"), row.names = FALSE)
      # Annotate modules with top GO term
      if (nrow(res_go) > 0) {
        top_go <- res_go[!duplicated(res_go$Cluster), c("Cluster", "Description")]
        for (i in seq_len(nrow(top_go))) {
          mod_id <- as.character(top_go$Cluster[i])
          term_short <- str_trunc(top_go$Description[i], width = 42)
          module_labels[mod_id] <- paste0(module_labels[mod_id], " | ", term_short)
        }
      }
      
      message("GO enrichment completed.")
    }
  }
  
  # ======================= 5. Module differential analysis =======================
  ME_mat <- t(as.matrix(ME))
  hfd <- grep("_HFD$", unique(as.character(meta$condition)), value = TRUE)
  ctrl <- sub("_HFD$", "_Ctrl", hfd)
  tests <- paste0(hfd, "_vs_", ctrl)
  module_res <- test_wgcna_modules(ME_mat, meta, tests, use_block)
  write.csv(module_res, file.path(out_dir, "module_contrasts.csv"), row.names = FALSE)
  
  # ======================= 6. Save results =======================
  results <- list(
    method = "WGCNA",
    soft_power = soft_power,
    use_block = use_block,
    metadata = meta,
    module_members = module_table,
    module_colors = module_colors,
    module_eigengenes = ME,
    module_labels = module_labels,
    module_sizes = module_sizes,
    module_contrasts = module_res,
    module_GO_enrichment = res_go
  )
  saveRDS(results, file.path(out_dir, "module_results.rds"))
  message("WGCNA and functional annotation completed.")
  invisible(results)
}


output_dir <- "results"
se <- readRDS(file.path(output_dir, "protein_se.rds"))
wgcna_res <- run_wgcna(se, file.path(output_dir, "protein/WGCNA"), assay_name = "vsn", use_block = TRUE, deep_split = 2)
source("visualization.R")
plot_wgcna(wgcna_res, file.path(output_dir, "protein/WGCNA"), plots = c("diet", "GO", "ME"))
