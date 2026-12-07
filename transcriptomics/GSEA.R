run_gsea <- function(ttopList, output_dir, gene_col = "gene_symbol",
                     keyType = "SYMBOL", minGSSize = 10, maxGSSize = 500) {
  library(clusterProfiler)
  library(org.Mm.eg.db)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Generate ranked gene list
  make_ranks <- function(res) {
    stopifnot(all(c(gene_col, "t") %in% names(res)))
    gene <- trimws(sub(";.*$", "", as.character(res[[gene_col]])))
    if (keyType == "ENSEMBL") gene <- sub("\\.[0-9]+$", "", gene)
    d <- data.frame(gene = gene, stat = res$t)
    d <- d[!is.na(d$gene) & nzchar(d$gene) & is.finite(d$stat), ]
    d <- d[order(abs(d$stat), decreasing = TRUE), ]
    d <- d[!duplicated(d$gene), ]
    sort(setNames(d$stat, d$gene), decreasing = TRUE)
  }
  
  # GSEA for each comparison
  gseaList <- setNames(lapply(names(ttopList), function(tst) {
    message("GSEA: ", tst)
    ranks <- make_ranks(ttopList[[tst]])
    if (length(ranks) < minGSSize) return(NULL)
    set.seed(42)
    gseGO(geneList = ranks, OrgDb = org.Mm.eg.db,
          keyType = keyType, ont = "BP",
          minGSSize = minGSSize, maxGSSize = maxGSSize,
          pvalueCutoff = 1, pAdjustMethod = "BH",
          eps = 0, seed = TRUE, verbose = FALSE)
  }), names(ttopList))
  
  # Combine results
  summary <- do.call(rbind, lapply(names(gseaList), function(tst) {
    d <- as.data.frame(gseaList[[tst]])
    if (nrow(d) == 0) return(NULL)
    data.frame(contrast = tst, d)
  }))
  
  saveRDS(gseaList, file.path(output_dir, "gseaList.rds"))
  write.csv(summary, file.path(output_dir, "GSEA_summary.csv"), row.names = FALSE)
  invisible(gseaList)
}


source("utils.R")
output_dir <- "results"
se <- readRDS(file.path(output_dir, "protein_se.rds"))
ttopList <- extract_ttop(se)
gseaList <- run_gsea(ttopList, file.path(output_dir, "protein/GSEA"))
gseaList <- readRDS(file.path(output_dir, "protein/GSEA/gseaList.rds"))
source("visualization.R")
plot_gsea(gseaList, file.path(output_dir, "protein/GSEA/heatmap.pdf"))


