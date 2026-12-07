library(SummarizedExperiment)
library(edgeR)
library(limma)
library(data.table)
source("utils.R")
# setting variables
output_dir <- "results"


#function list
prepare_rna <- function(se) {
  counts <- assay(se, "counts")
  cd <- as.data.frame(colData(se))
  stopifnot(
    "condition" %in% names(cd),
    !anyNA(cd$condition),
    identical(colnames(counts), rownames(cd))
  )
  condition <- droplevels(factor(cd$condition))
  y <- edgeR::DGEList(counts = counts)
  keep <- edgeR::filterByExpr(y, group = condition)
  if (!any(keep)) stop("No features passed filterByExpr().")
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  se <- se[keep, ]
  colData(se)$condition <- condition
  colData(se)$librarysize <- y$samples$lib.size
  colData(se)$normfactor <- y$samples$norm.factors
  message("Retained ", nrow(se), " / ", length(keep), " features")
  se
}

test_diff_block <- function(se, tests, block = TRUE) {
  cd <- droplevels(as.data.frame(SummarizedExperiment::colData(se)))
  design <- stats::model.matrix(~ 0 + condition, data = cd)
  colnames(design) <- levels(cd$condition)
  # Construct contrasts
  stopifnot(all(unlist(strsplit(tests, "_vs_")) %in% colnames(design)))
  cm <- limma::makeContrasts(contrasts = gsub("_vs_", "-", tests), levels = design)
  colnames(cm) <- tests
  # Restore normalized DGEList
  y <- edgeR::DGEList(
    counts = SummarizedExperiment::assay(se, "counts"),
    lib.size = cd$librarysize,
    norm.factors = cd$normfactor
  )
  # Voom
  v <- limma::voom(y, design, plot = FALSE)
  # Fit model
  if (block) {
    mouse <- factor(cd$mouse)
    rho <- limma::duplicateCorrelation(v, design, block = mouse)$consensus.correlation
    v <- limma::voom(y, design, block = mouse, correlation = rho, plot = FALSE)
    rho <- limma::duplicateCorrelation(v, design, block = mouse)$consensus.correlation
    message("Within-mouse correlation: ", rho)
    fit <- limma::lmFit(v, design, block = mouse, correlation = rho)
  } else {
    rho <- NA_real_
    message("Without within-mouse correlation")
    fit <- limma::lmFit(v, design)
  }
  # Differential analysis
  fit <- limma::eBayes(limma::contrasts.fit(fit, cm), robust = TRUE)
  for (tst in tests) {
    SummarizedExperiment::rowData(se)[[paste0(tst, "_diff")]] <- fit$coefficients[, tst]
    SummarizedExperiment::rowData(se)[[paste0(tst, "_p.val")]] <- fit$p.value[, tst]
    SummarizedExperiment::rowData(se)[[paste0(tst, "_p.adj")]] <- stats::p.adjust(fit$p.value[, tst], method = "BH")
    SummarizedExperiment::rowData(se)[[paste0(tst, "_t")]] <- fit$t[, tst]
  }
  rd <- SummarizedExperiment::rowData(se)
  id_vec <- rownames(se)
  SummarizedExperiment::rowData(se)$is_bambu <- grepl("^Bambu", as.character(id_vec))
  SummarizedExperiment::assays(se)[["logcpm"]] <- v$E
  S4Vectors::metadata(se)$within_mouse_correlation <- rho
  S4Vectors::metadata(se)$block <- block
  return(se)
}



# ================================ main ================================

library(org.Mm.eg.db)
# read data
dir.create(file.path(output_dir, "gene"), recursive = TRUE, showWarnings = FALSE)
se <- readRDS(file.path(output_dir, "gene_se.rds"))
rowData(se)$gene_symbol <- AnnotationDbi::mapIds(
  org.Mm.eg.db,
  keys = sub("\\.[0-9]+$", "", rowData(se)$gene_id),
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
sub_info <- as.data.frame(colData(se))
hfd <- grep("_HFD$", levels(sub_info$condition), value = TRUE)
ctrl <- sub("_HFD$", "_Ctrl", hfd)
tests <- paste0(hfd, "_vs_", ctrl)
# Differential analysis
se <- prepare_rna(se)   
se <- test_diff_block(se, tests)
saveRDS(se, file.path(output_dir, "gene_se.rds"))
source("visualization.R")
se <- readRDS(file.path(output_dir, "gene_se.rds"))
ttopList <- extract_ttop(se)
plot_volcano(ttopList, file.path(output_dir, "gene")) 

# read data
dir.create(file.path(output_dir, "transcript"), recursive = TRUE, showWarnings = FALSE)
se <- readRDS(file.path(output_dir, "transcript_se.rds"))
rowData(se)$gene_symbol <- AnnotationDbi::mapIds(
  org.Mm.eg.db,
  keys = sub("\\.[0-9]+$", "", rowData(se)$gene_id),
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
sub_info <- as.data.frame(colData(se))
hfd <- grep("_HFD$", levels(sub_info$condition), value = TRUE)
ctrl <- sub("_HFD$", "_Ctrl", hfd)
tests <- paste0(hfd, "_vs_", ctrl)
# Differential analysis
se <- prepare_rna(se)   
se <- test_diff_block(se, tests)
saveRDS(se, file.path(output_dir, "transcript_se.rds"))
source("visualization.R")
se <- readRDS(file.path(output_dir, "transcript_se.rds"))
ttopList <- extract_ttop(se)
plot_volcano(ttopList, file.path(output_dir, "transcript"), 
             sublabel_col = "transcript_id", status_col = "is_bambu", status_labels = c("Annotated", "Bambu")) 