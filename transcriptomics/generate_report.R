# Run on the SummarizedExperiment returned by test_dtu_block().
export_dtu_summary <- function(se, file = "results/DTU/DTU_summary.md",
                               fdr_cut = 0.05, dif_cut = 0.10) {
  stopifnot(length(fdr_cut) == 1L, is.finite(fdr_cut),
            fdr_cut > 0, fdr_cut <= 1,
            length(dif_cut) == 1L, is.finite(dif_cut),
            dif_cut >= 0, dif_cut <= 1)
  genes <- S4Vectors::metadata(se)$dtu_gene_summary
  rd <- SummarizedExperiment::rowData(se)
  if (!length(genes) || is.null(names(genes)))
    stop("Missing named dtu_gene_summary; run test_dtu_block() first.")
  escape <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("|", "&#124;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub("[\r\n]+", " ", x)
  }
  rows <- vapply(seq_along(genes), function(i) {
    contrast <- names(genes)[i]
    g <- genes[[i]]
    columns <- paste0(contrast, c("_tx_FDR", "_diff"))
    if (!"FDR" %in% names(g) || !all(columns %in% names(rd)))
      stop("Missing result fields for: ", contrast)
    tx_fdr <- rd[[columns[1]]]
    delta_if <- rd[[columns[2]]]
    gene_sig <- sum(is.finite(g$FDR) & g$FDR < fdr_cut)
    candidate <- sum(is.finite(tx_fdr) & tx_fdr < fdr_cut &
                       is.finite(delta_if) & abs(delta_if) >= dif_cut)
    paste0("| ", escape(contrast), " | ", nrow(g), " | ", gene_sig,
           " | ", candidate, " |")
  }, character(1))
  lines <- c("# DTU Summary", "",
             "| Comparison | Genes tested | Significant DTU genes | Candidate transcripts |",
             "| --- | ---: | ---: | ---: |", rows, "",
             "Genes tested: genes retained after filtering and included in the DTU analysis.", "",
             sprintf("Significant DTU genes: gene-level FDR < %g.", fdr_cut), "",
             sprintf("Candidate transcripts: transcript-level FDR < %g and absolute delta IF >= %g (%g percentage points).", fdr_cut, dif_cut, 100 * dif_cut), "",
             "Delta IF = mean IF in HFD minus mean IF in Ctrl. FDR is adjusted separately within each comparison at the gene and transcript levels. Candidate transcripts are not additionally restricted to significant genes.")
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(enc2utf8(lines), file, useBytes = TRUE)
  message("Markdown summary saved to: ", normalizePath(file))
  invisible(file)
}


# Protein results must use the same fields and log2 fold-change scale.
export_diff_summary <- function(se, file = "results/DE_summary.md",
                                feature_type = c("gene", "transcript", "protein"),
                                tests = NULL, fdr_cut = 0.05, lfc_cut = 1) {
  feature_type <- match.arg(feature_type)
  stopifnot(length(fdr_cut) == 1L, is.finite(fdr_cut), fdr_cut > 0,
            fdr_cut <= 1, length(lfc_cut) == 1L, is.finite(lfc_cut), lfc_cut >= 0)
  rd <- SummarizedExperiment::rowData(se)
  if (is.null(tests)) {
    tests <- sub("_p.adj$", "", grep("_p\\.adj$", names(rd), value = TRUE))
  }
  if (!length(tests) || anyNA(tests) || anyDuplicated(tests))
    stop("Provide unique comparison names or annotated differential results.")
  # DTU also stores _diff, but it means delta IF rather than log2FC.
  if (!is.null(S4Vectors::metadata(se)$dtu_gene_summary))
    stop("This object contains DTU results. Use the DTU summary function instead.")
  escape <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("|", "&#124;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub("[\r\n]+", " ", x)
  }
  summary <- do.call(rbind, lapply(tests, function(tst) {
    fields <- paste0(tst, c("_diff", "_p.adj"))
    if (!all(fields %in% names(rd))) stop("Missing result columns: ", tst)
    lfc <- rd[[fields[1]]]; fdr <- rd[[fields[2]]]
    if (!is.numeric(lfc) || !is.numeric(fdr)) stop("Non-numeric results: ", tst)
    valid <- is.finite(lfc) & is.finite(fdr) & fdr >= 0 & fdr <= 1
    sig <- valid & fdr < fdr_cut & abs(lfc) >= lfc_cut & lfc != 0
    data.frame(Comparison = tst, Tested = sum(valid), Significant = sum(sig),
               Upregulated = sum(sig & lfc > 0, na.rm = TRUE),
               Downregulated = sum(sig & lfc < 0, na.rm = TRUE),
               Unavailable = sum(!valid), stringsAsFactors = FALSE)
  }))
  plural <- switch(feature_type, gene = "genes", transcript = "transcripts", protein = "proteins")
  rows <- vapply(seq_len(nrow(summary)), function(i) {
    paste0("| ", paste(c(escape(summary$Comparison[i]),
                         as.character(unlist(summary[i, -1], use.names = FALSE))),
                       collapse = " | "), " |")
  }, character(1))
  lines <- c(paste0("# Differential ", if (feature_type == "protein") "Abundance" else "Expression", " Summary"), "",
             paste0("Feature type: ", plural, "."), "",
             paste0("| Comparison | Tested ", plural, " | Significant | Upregulated | Downregulated | Unavailable |"),
             "| --- | ---: | ---: | ---: | ---: | ---: |", rows, "",
             sprintf("Significance criteria: FDR < %g and |log2FC| >= %g. Zero log2FC is excluded.", fdr_cut, lfc_cut), "",
             "For A_vs_B, upregulated means higher in A than B; downregulated means lower in A than B.", "",
             "Tested counts rows with finite log2FC and valid FDR in the supplied result object. Unavailable counts retained rows without usable results. Rows removed before analysis are not counted.", "",
             "Counts are feature rows; identifiers are not deduplicated. For protein groups, each row counts as one protein group rather than one individual protein.", "",
             "FDR values are read from the existing result columns without recalculation. For test_diff_block(), BH adjustment is performed separately within each comparison.")
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(enc2utf8(lines), file, useBytes = TRUE)
  message("Markdown summary saved to: ", normalizePath(file))
  invisible(summary)
}


se <- readRDS("results/dtu_se.rds")
export_dtu_summary(se)
se <- readRDS("results/transcript_se.rds")
export_diff_summary(se, file = "results/transcript/DE_summary.md",feature_type = "transcript")