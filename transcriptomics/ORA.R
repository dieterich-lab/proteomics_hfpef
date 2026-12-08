run_ora_analysis <- function(
    ttopList,
    out_dir,
    species = "mouse",
    ont = "BP",
    padj_cut = 0.05,
    fc_cut = log2(1.5),
    min_gs = 10,
    max_gs = 500,
    n_up_paths = 12,
    n_down_paths = 12,
    min_contrasts = 2,
    simplify_cut = 0.5,
    exclude_regex = NULL
) {
  # n_up_paths, n_down_paths, min_contrasts, jaccard_cut and exclude_regex
  # are retained for call compatibility; they no longer filter analysis results.
  library(clusterProfiler)
  OrgDb <- if (species == "mouse") {
    library(org.Mm.eg.db); org.Mm.eg.db
  } else {
    library(org.Hs.eg.db); org.Hs.eg.db
  }
  
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  prepare_genes <- function(res) {
    res <- as.data.frame(res)
    stopifnot(all(c("gene_symbol", "diff", "p.val", "p.adj") %in% names(res)))
    res <- res[!is.na(res$p.adj), , drop = FALSE]
    res$gene <- trimws(sub(";.*", "", as.character(res$gene_symbol)))
    res <- res[!is.na(res$gene) & nzchar(res$gene), , drop = FALSE]
    res <- res[order(res$p.val, -abs(res$diff)), , drop = FALSE]
    res[!duplicated(res$gene), , drop = FALSE]
  }
  
  run_single_ora <- function(genes, background) {
    if (!length(genes)) return(NULL)
    go <- enrichGO(
      gene = genes, universe = background, OrgDb = OrgDb, keyType = "SYMBOL",
      ont = ont, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
      minGSSize = min_gs, maxGSSize = max_gs
    )
    if (is.null(go) || !nrow(as.data.frame(go))) return(go)
    res <- go@result[is.finite(go@result$p.adjust) & go@result$p.adjust < 0.5, , drop = FALSE]
    if (nrow(res) < 2L) {
      go@result <- res
      return(go)
    }
    res <- res[order(res$p.adjust), , drop = FALSE]
    gsets <- strsplit(as.character(res$geneID), "/", fixed = TRUE)
    lens <- lengths(gsets)
    keep <- rep(TRUE, length(gsets))
    for (i in seq_len(length(gsets) - 1L)) {
      if (!keep[i]) next
      for (j in (i + 1L):length(gsets)) {
        if (!keep[j] || (min(lens[i], lens[j]) / max(lens[i], lens[j]) <= simplify_cut)) next
        inter <- length(intersect(gsets[[i]], gsets[[j]]))
        if (inter > 0L && (inter / (lens[i] + lens[j] - inter)) > simplify_cut) keep[j] <- FALSE
      }
    }
    go@result <- res[keep, , drop = FALSE]
    go
  }
  
  ratio_numeric <- function(x) {
    vapply(strsplit(as.character(x), "/", fixed = TRUE), function(z) {
      as.numeric(z[1]) / as.numeric(z[2])
    }, numeric(1))
  }
  
  ora_list <- list()
  input_summary <- list()
  
  for (nm in names(ttopList)) {
    message("ORA: ", nm)
    raw_df <- as.data.frame(ttopList[[nm]])
    res <- prepare_genes(raw_df)
    background <- unique(res$gene)
    up <- res$gene[res$p.adj < padj_cut & res$diff >= fc_cut]
    down <- res$gene[res$p.adj < padj_cut & res$diff <= -fc_cut]
    
    feat_up <- sum(!is.na(raw_df$p.adj) & raw_df$p.adj < padj_cut & raw_df$diff >= fc_cut)
    feat_down <- sum(!is.na(raw_df$p.adj) & raw_df$p.adj < padj_cut & raw_df$diff <= -fc_cut)
    
    ora_list[[nm]] <- list(
      Up = run_single_ora(up, background),
      Down = run_single_ora(down, background)
    )
    input_summary[[nm]] <- data.frame(
      contrast = nm, n_background = length(background),
      n_up = length(up), n_down = length(down),
      feat_up = feat_up, feat_down = feat_down,
      stringsAsFactors = FALSE
    )
  }
  input_summary <- do.call(rbind, input_summary)
  
  all_res <- do.call(rbind, lapply(names(ora_list), function(nm) {
    do.call(rbind, lapply(c("Up", "Down"), function(direction) {
      x <- ora_list[[nm]][[direction]]
      if (is.null(x) || !nrow(x@result)) return(NULL)
      cbind(contrast = nm, direction = direction, x@result, stringsAsFactors = FALSE)
    }))
  }))
  if (is.null(all_res) || !nrow(all_res)) stop("No ORA results available.")
  
  all_res$gene_ratio <- ratio_numeric(all_res$GeneRatio)
  all_res$FE <- all_res$gene_ratio / ratio_numeric(all_res$BgRatio)
  all_res$score <- ifelse(all_res$direction == "Up", 1, -1) * log2(all_res$FE)
  all_res$path_id <- paste(all_res$ID, all_res$direction, sep = "|")
  
  sig <- all_res[!is.na(all_res$p.adjust) & all_res$p.adjust < padj_cut, , drop = FALSE]
  
  summ <- input_summary
  summ$n_up_paths <- vapply(summ$contrast, function(nm) sum(sig$contrast == nm & sig$direction == "Up"), integer(1))
  summ$n_down_paths <- vapply(summ$contrast, function(nm) sum(sig$contrast == nm & sig$direction == "Down"), integer(1))
  
  write.csv(all_res, file.path(out_dir, "ORA_all_results.csv"), row.names = FALSE)
  write.csv(summ, file.path(out_dir, "ORA_summary.csv"), row.names = FALSE)
  write.csv(sig, file.path(out_dir, "ORA_significant_results.csv"), row.names = FALSE)
  
  ora_results <- list(
    ora_list = ora_list, all_results = all_res, significant_results = sig,
    summary = summ,
    params = list(species = species, ont = ont, padj_cut = padj_cut, fc_cut = fc_cut, simplify_cutoff = 0.7)
  )
  
  rds_path <- file.path(out_dir, "ora_results.rds")
  tmp <- tempfile(tmpdir = out_dir)
  on.exit(unlink(tmp))
  saveRDS(ora_results, tmp)
  if (!file.rename(tmp, rds_path)) stop("Could not save ", rds_path)
  invisible(ora_results)
}



# main
output_dir <- "results"
se <- readRDS(file.path(output_dir, "transcript_se.rds"))
source("utils.R")
ttopList <- extract_ttop(se)
res <- run_ora_analysis(ttopList, file.path(output_dir, "transcript/ORA"))
source("visualization.R")
plot_ora(res, file.path(output_dir, "transcript/ORA"))