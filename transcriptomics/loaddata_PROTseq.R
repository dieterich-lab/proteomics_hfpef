library(SummarizedExperiment)

# setting variables
wdir = "/beegfs/prj/Dewenter_HFpEF/proteomics/AG_Dietrich"
output_dir <- "results"

load_protein <- function(wdir, drop_rep = NULL) {
  metadata <- read.delim(file.path(wdir, "Metadata.txt"), check.names = FALSE)
  raw_protein_table <- read.delim(file.path(wdir, "PG_OutputTable_raw.txt"), check.names = FALSE)
  metadata <- metadata[!grepl("Pool_", metadata$sample_name, fixed=TRUE), , drop=FALSE]
  day_map <- c(Day_3="Day03", Week_1="Day07", Week_5="Day35", Week_9="Day63")
  stopifnot(!anyDuplicated(metadata$sample_name))
  metadata$riso <- grepl("_riso_", metadata$sample_name, fixed=TRUE)
  original <- sub("_riso_", "_", metadata$sample_name[metadata$riso], fixed=TRUE)
  for (j in which(metadata$riso)) {
    k <- match(sub("_riso_", "_", metadata$sample_name[j], fixed=TRUE), metadata$sample_name)
    if (is.na(k)) next
    for (field in c("sample_number", "tissue", "treatment"))
      if (!identical(metadata[[field]][j], metadata[[field]][k]))
        stop("Conflicting ", field, " for ", metadata$sample_name[j])
    d <- metadata$duration[j]
    if ((is.na(d) || d %in% c("", "Week_")) && metadata$duration[k] %in% names(day_map))
      metadata$duration[j] <- metadata$duration[k]
    if (!identical(metadata$duration[j], metadata$duration[k]))
      stop("Conflicting duration for ", metadata$sample_name[j])
  }
  metadata <- metadata[!metadata$sample_name %in% original & !metadata$sample_number %in% drop_rep, , drop=FALSE]
  metadata$time <- factor(unname(day_map[metadata$duration]), levels=unname(day_map))
  metadata$diet <- factor(toupper(metadata$treatment), levels=c("CTRL","HFD"), labels=c("Ctrl","HFD"))
  metadata$tissue <- factor(toupper(metadata$tissue), levels=c("LV","RV","AT"))
  stopifnot(!anyNA(metadata[c("sample_number","tissue","time","diet")]),
            !anyDuplicated(metadata[c("sample_number","tissue")]))
  metadata$mouse <- factor(sprintf("%02d", as.integer(as.character(metadata$sample_number))))
  stopifnot(!anyDuplicated(unique(metadata[c("mouse","time","diet")])$mouse))
  metadata$condition <- factor(paste(metadata$tissue,metadata$time,metadata$diet,sep="_"))
  protein_annot <- raw_protein_table[, c("ProteinGroups", "Genes")]
  stopifnot(all(metadata$sample_name %in% colnames(raw_protein_table)))
  df <- raw_protein_table[, metadata$sample_name, drop = FALSE]
  rownames(df) <- raw_protein_table$ProteinGroups
  df[] <- lapply(df, function(x) {
    if (is.numeric(x)) {
      x[x == 0 | !is.finite(x)] <- NA
    }
    return(x)
  })
  stopifnot(identical(colnames(df), metadata$sample_name))
  experimental_design <- data.frame(
    label = metadata$sample_name,
    condition = as.character(metadata$condition),
    replicate = metadata$sample_number,
    stringsAsFactors = FALSE
  )
  df$ID <- sapply(strsplit(x = rownames(df), split = ".", fixed = TRUE), "[", 1)
  df$name <- rownames(df)
  Int_columns <- which(colnames(df) %in% experimental_design$label)
  data_se <- DEP2::make_se(df, Int_columns, experimental_design)
  cd <- colData(data_se)
  key_se <- paste(cd$condition, cd$replicate, sep = "|")
  key_meta <- paste(metadata$condition, metadata$sample_number, sep = "|")
  stopifnot(!anyDuplicated(key_se), !anyDuplicated(key_meta))
  m <- match(key_se, key_meta)
  if (anyNA(m)) {
    stop("make_se can not match sample：", paste(key_se[is.na(m)], collapse = ", "))
  }
  stopifnot(length(m) == nrow(metadata))
  meta_aligned <- metadata[m, , drop = FALSE]
  for (field in c("mouse", "tissue", "time", "diet", "condition", "treatment", "duration", "riso")) {
    cd[[field]] <- meta_aligned[[field]]
  }
  cd$label <- meta_aligned$sample_name
  colData(data_se) <- cd
  colnames(data_se) <- meta_aligned$sample_name
  idx <- match(rowData(data_se)$name, protein_annot$ProteinGroups)
  stopifnot(!anyNA(idx))
  rowData(data_se)$ProteinGroups <- protein_annot$ProteinGroups[idx]
  rowData(data_se)$gene_symbol <- protein_annot$Genes[idx]
  data_se
}



dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
data_se <- load_protein(wdir)
saveRDS(data_se, file.path(output_dir, "protein_se.rds"))
