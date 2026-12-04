library(data.table)
library(SummarizedExperiment)
library(MultiAssayExperiment)
library(edgeR)



# setting variables
data_dir <- "/prj/Dewenter_HFpEF/mRNA/Dorado_v200/finalbams"
output_dir <- "results"

# load data
load_data <- function(data_dir) {
  gene <- fread(file.path(data_dir, "NanoporeRNASeq_counts_gene.txt"))
  tx <- fread(file.path(data_dir, "NanoporeRNASeq_counts_transcript.txt"))
  # Gene expression matrix
  gene_counts <- as.matrix(gene[, -1, with = FALSE])
  rownames(gene_counts) <- gene$GENEID
  # Transcript expression matrix
  tx_counts <- as.matrix(tx[, -c(1, 2), with = FALSE])
  rownames(tx_counts) <- tx$TXNAME
  # Check sample consistency
  stopifnot(identical(colnames(gene_counts), colnames(tx_counts)))
  # Sample metadata
  samples <- colnames(gene_counts)
  metadata <- as.data.frame(tstrsplit(samples, "_", fixed = TRUE))
  colnames(metadata) <- c("mouse", "tissue", "time", "diet", "uname1", "uname2")
  metadata$label <- samples
  metadata$tissue <- toupper(metadata$tissue)
  metadata$tissue <- factor(metadata$tissue, levels = c("LV", "RV", "AT"))
  metadata$time <- factor(metadata$time, levels = c("Day03", "Day07", "Day35", "Day63"))
  metadata$diet <- factor(metadata$diet, levels = c("Ctrl", "HFD"))
  metadata$mouse <- factor(metadata$mouse)
  metadata$condition <- with(metadata, interaction(tissue, time, diet, sep = "_", drop = TRUE))
  rownames(metadata) <- samples
  metadata <- S4Vectors::DataFrame(metadata)
  
  # Gene container
  gene_se <- SummarizedExperiment(
    assays = list(counts = gene_counts),
    rowData = S4Vectors::DataFrame(
      gene_id = gene$GENEID,
      row.names = gene$GENEID
    ),
    colData = metadata
  )
  
  # Transcript container
  tx_se <- SummarizedExperiment(
    assays = list(counts = tx_counts),
    rowData = S4Vectors::DataFrame(
      transcript_id = tx$TXNAME,
      gene_id = tx$GENEID,
      row.names = tx$TXNAME
    ),
    colData = metadata
  )
  
  # Unified container
  MultiAssayExperiment(
    experiments = ExperimentList(
      gene = gene_se,
      transcript = tx_se
    ),
    colData = metadata
  )
} 



dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
mae <- load_data(data_dir)
se_gene <- mae[["gene"]]
se_transcript <- mae[["transcript"]]
saveRDS(se_gene, file.path(output_dir, "gene_se.rds"))
saveRDS(se_transcript, file.path(output_dir, "transcript_se.rds"))


