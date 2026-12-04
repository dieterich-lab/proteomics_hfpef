extract_ttop <- function(se) {
  rd <- as.data.frame(SummarizedExperiment::rowData(se))
  tests <- sub("_diff$", "", grep("_diff$", names(rd), value = TRUE))
  stopifnot(length(tests) > 0)
  anno <- rd[, !vapply(names(rd), function(x) any(startsWith(x, paste0(tests, "_"))), logical(1)), drop = FALSE]
  anno$id <- if ("ProteinGroups" %in% names(anno)) {
    as.character(anno$ProteinGroups)
  } else {
    rownames(se)
  }
  setNames(lapply(tests, function(tst) {
    prefix <- paste0(tst, "_")
    d <- rd[, startsWith(names(rd), prefix), drop = FALSE]
    names(d) <- substring(names(d), nchar(prefix) + 1)
    cbind(anno[, !names(anno) %in% names(d), drop = FALSE], d)
  }), tests)
}