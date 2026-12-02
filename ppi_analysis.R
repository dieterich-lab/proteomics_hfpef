library(BioNet)
library(STRINGdb)
library(igraph)
library(readr)
library(dplyr)

set.seed(42)

## ======================= safe FastHeinz =======================
mst_safe <- function(graph, weights = NULL, ...) {
  if (igraph::ecount(graph) == 0) return(graph)          # single node / no edges: tree is the graph itself
  if (is.null(weights)) weights <- igraph::E(graph)$weight
  igraph::mst(graph, weights = weights, ...)
}

runFastHeinz_safe <- BioNet::runFastHeinz
environment(runFastHeinz_safe) <- list2env(
  list(minimum.spanning.tree = mst_safe),
  parent = environment(BioNet::runFastHeinz))

## ======================= settings =======================
output          <- "HFpEF_output"    # same folder as the main script
species_id      <- 10090             # 10090 = mouse, 9606 = human
string_ver      <- "12.0"
score_cut       <- 700               # STRING combined_score threshold (700 = high confidence)
scoring_method <- "bum"  # "bum" | "pval" | "padj"
bum_fdr_cut <- 0.1
pval_cut <- 0.05
padj_cut <- 0.05
ppi_backend <- "caprinim"            # "string" | "caprinim"
caprinim_file <- "./protein_interactions_major_isoform.csv.gz"
out_dir <- file.path(output, "PPI_BioNet")
graphml_dir <- file.path(out_dir, "graphml")
dir.create(graphml_dir, showWarnings = FALSE, recursive = TRUE)


## ======================= string ppi =======================
load_string_ppi <- function(genes, species = 10090, score_cut = 700, cache_dir = "./STRING_cache") {
  dir.create(cache_dir, showWarnings = FALSE, recursive = FALSE) 
  db <- STRINGdb$new(version = "12.0", species = species, score_threshold = score_cut, input_directory = cache_dir)
  mapping <- db$map(data.frame(gene = genes), "gene", removeUnmappedRows = TRUE)
  g <- db$get_subnetwork(unique(mapping$STRING_id))
  edges <- igraph::as_data_frame(g, what = "edges")
  # STRING ID -> Gene symbol
  id2gene <- setNames(mapping$gene, mapping$STRING_id)
  edges <- data.frame(from = unname(id2gene[edges$from]), to = unname(id2gene[edges$to]), confidence = edges$combined_score / 1000, source = "STRING")
  edges <- edges[edges$from != edges$to, ]
  g <- igraph::graph_from_data_frame(edges, directed = FALSE)
  g <- igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE, edge.attr.comb = list(
    confidence = "max",
    source = "first",
    "ignore"))
  E(g)$weight <- 1
  g
}

## ======================= CAPRINIM ppi =======================
load_caprinim_ppi <- function(file_csv_gz, genes, tiers = c("Tier-1", "Tier-2")) {
  dat <- read_csv(file_csv_gz)
  if (!is.null(tiers))  {
    dat <- dat[dat$tier %in% tiers, ]
  }
  score_cols <- c("pred_prob_esm2", "pred_prob_esmc", "pred_prob_esm3")
  edges <- data.frame(from = trimws(dat$gene1), to = trimws(dat$gene2), confidence = rowMeans(dat[, score_cols], na.rm = TRUE), source = "CAPRINIM")
  edges <- edges[edges$from %in% genes & edges$to %in% genes, ]
  edges <- edges[edges$from != edges$to, ]
  g <- igraph::graph_from_data_frame(edges, directed = FALSE)
  g <- igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE, edge.attr.comb = list(
    confidence = "max",
    source = "first",
    "ignore"))
  E(g)$weight <- 1
  g
}

## ======================= prepare gene table =======================
prepare_gene_stats <- function(res) {
  res %>%
  filter(scoring_method != "padj" | !is.na(p.adj), is.finite(p.val), p.val >= 0, p.val <= 1) %>%
  mutate(gene_symbol = trimws(gene_symbol)) %>%
  filter(!is.na(gene_symbol), nzchar(gene_symbol), !grepl(";", gene_symbol, fixed = TRUE)) %>%
  arrange(p.val) %>%
  group_by(gene_symbol) %>%
  summarize(
    n_proteins = n(), 
    ProteinGroups = paste(unique(ProteinGroups), collapse = ";"),
    p.val = first(p.val),
    p.adj = first(p.adj),
    diff = first(diff),
    imputed = first(imputed),
    .groups = "drop"
  )
}


## ======================= node scoring =======================
calculate_node_scores <- function(network, stats, method = c("bum", "pval", "padj"), cutoff = 0.05) {
  method <- match.arg(method)
  stopifnot(is.finite(cutoff), cutoff > 0, cutoff < 1)
  genes <- V(network)$name
  idx <- match(genes, stats$gene_symbol)
  pvals <- setNames(stats$p.val[idx], genes)
  padj  <- setNames(stats$p.adj[idx], genes)
  pvals <- pmax(pvals, 1e-300)
  padj  <- pmax(padj, 1e-300)
  bum <- NULL
  scores <- switch(
    method,
    bum = {
      bum <- fitBumModel(pvals, plot = FALSE, starts = 10)
      sc <- scoreNodes(network = network, fb = bum, fdr = cutoff)
      na_padj <- is.na(padj)
      sc[na_padj] <- pmin(sc[na_padj], -1) 
      sc
    },
    pval = {log10(cutoff) - log10(pvals)},
    padj = {log10(cutoff) - log10(padj)}
  )
  if (any(!is.finite(scores))) {
    stop("Non-finite node scores detected")
  }
  cat("Scoring method:", method, "\n")
  cat("Scoring cutoff:", cutoff, "\n")
  cat("Positive nodes:", sum(scores > 0), "\n")
  cat("Negative nodes:", sum(scores < 0), "\n")
  cat("Zero-score nodes:", sum(scores == 0), "\n")
  cat("Maximum score:", max(scores), "\n")
  list(scores = scores, bum = bum, method = method, cutoff = cutoff)
}


## ======================= BioNet module analysis =======================
run_bionet <- function(network, stats, method = "bum", cutoff = 0.05) {
  genes <- intersect(V(network)$name, stats$gene_symbol)
  g <- induced_subgraph(network, vids = genes)
  if (vcount(g) < 10 || ecount(g) == 0) {
    message("Insufficient PPI nodes or edges")
    return(NULL)
  }
  comp <- components(g)
  g <- induced_subgraph(g, which(comp$membership == which.max(comp$csize)))
  if (vcount(g) < 10) {
    message("Largest connected component too small")
    return(NULL)
  }
  scoring <- calculate_node_scores(network = g, stats = stats, method = method, cutoff = cutoff)
  scores <- scoring$scores
  if (!any(scores > 0, na.rm = TRUE)) {
    message("No positive node scores")
    return(NULL)
  }
  mod <- runFastHeinz_safe(network = g, scores = scores)
  if (is.null(mod) || vcount(mod) == 0) {
    message("FastHeinz returned an empty module")
    return(NULL)
  }
  idx <- match(V(mod)$name, stats$gene_symbol)
  V(mod)$gene_symbol <- V(mod)$name
  V(mod)$score <- unname(scores[V(mod)$name])
  V(mod)$log2FC <- stats$diff[idx]
  V(mod)$pval <- stats$p.val[idx]
  V(mod)$padj <- stats$p.adj[idx]
  V(mod)$imputed <- stats$imputed[idx]
  V(mod)$n_proteins <- stats$n_proteins[idx]
  V(mod)$ProteinGroups <- stats$ProteinGroups[idx]
  mod <- set_graph_attr(mod, "scoring_method", method)
  mod <- set_graph_attr(mod, "scoring_cutoff", cutoff)
  list(
    module = mod,
    bum = scoring$bum,
    scores = scores,
    scoring_method = method,
    scoring_cutoff = cutoff,
    n_background = vcount(g),
    n_background_edges = ecount(g)
  )
}


## ======================= main code =======================
load(file.path(output, "ttopList.RData"))   # -> ttopList
gene_stats_list <- lapply(ttopList, prepare_gene_stats)
all_genes <- unique(unlist(lapply(gene_stats_list, function(x) x$gene_symbol)))
bg_ppi <- switch(
  ppi_backend,
  string = load_string_ppi(
    genes = all_genes,
    species = species_id,
    score_cut = score_cut
  ),
  caprinim = load_caprinim_ppi(
    file_csv_gz = caprinim_file,
    genes = all_genes,
    tiers = c("Tier-1", "Tier-2", "Tier-3")
  ),
  stop("Unknown PPI backend")
)
cat("PPI backend:", ppi_backend, "\n")
cat("Nodes:", vcount(bg_ppi), "\n")
cat("Edges:", ecount(bg_ppi), "\n")
cat(sprintf("Network coverage: %d / %d (%.2f%%)\n", vcount(bg_ppi), length(all_genes), 100 * vcount(bg_ppi) / length(all_genes)))
scoring_cutoff <- switch(scoring_method, bum = bum_fdr_cut, pval = pval_cut, padj = padj_cut, stop("Unknown scoring method"))
bionet_list <- lapply(names(gene_stats_list), function(nm) {
  cat("\nRunning:", nm, "\n")
  tryCatch(
    run_bionet(network = bg_ppi, stats = gene_stats_list[[nm]], method = scoring_method, cutoff = scoring_cutoff),
    error = function(e) {
      message(nm, ": ", conditionMessage(e))
      NULL
    }
  )
})
names(bionet_list) <- names(gene_stats_list)


## ======================= export and visualization =======================
summary_tables <- list()
module_tables <- list()
pdf(file.path(out_dir, "BioNet_module_plots.pdf"), width = 12, height = 10, pointsize = 11)
for (nm in names(bionet_list)) {
  res <- bionet_list[[nm]]
  if (is.null(res)) {
    summary_tables[[nm]] <- data.frame(
      contrast = nm,
      backend = ppi_backend,
      status = "no_module_or_failed",
      n_nodes = NA_integer_,
      n_edges = NA_integer_,
      total_score = NA_real_
    )
    next
  }
  
  mod <- res$module
  fc <- V(mod)$log2FC
  sc <- V(mod)$score
  
  # Summary table
  summary_tables[[nm]] <- data.frame(
    contrast = nm,
    backend = ppi_backend,
    status = "success",
    n_background = res$n_background,
    n_nodes = vcount(mod),
    n_edges = ecount(mod),
    total_score = sum(sc)
  )
  
  # Module node table
  module_tables[[nm]] <- data.frame(
    contrast = nm,
    backend = ppi_backend,
    gene_symbol = V(mod)$name,
    ProteinGroups = V(mod)$ProteinGroups,
    n_proteins = V(mod)$n_proteins,
    node_score = sc,
    negative_score = sc < 0,
    log2FC = fc,
    p.val = V(mod)$pval,
    p.adj = V(mod)$padj,
    degree = degree(mod),
    imputed = V(mod)$imputed
  )
  
  # Export network
  write_graph(mod, file.path(graphml_dir, paste0(nm, ".graphml")), format = "graphml")
  # Plot network
  # Node color: continuous log2FC
  fc_limit <- 2
  pal <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(201)
  fc_clip <- pmax(-fc_limit, pmin(fc_limit, fc))
  col_idx <- round((fc_clip + fc_limit) / (2 * fc_limit) * 200) + 1
  vertex_col <- rep("grey75", length(fc))
  valid <- is.finite(fc)
  vertex_col[valid] <- pal[col_idx[valid]]
  vertex_size <- 6 + 14 * sqrt(abs(sc) / max(abs(sc), 1e-8))
  vertex_shape <- ifelse(sc < 0, "square", "circle")
  edge_col <- adjustcolor("grey55", alpha.f = 0.45)
  vertex_label <- V(mod)$name
  if (vcount(mod) > 60) {
    top_idx <- head(order(sc, decreasing = TRUE), 30)
    vertex_label[-top_idx] <- NA
  }
  net_layout <- if (vcount(mod) > 1) {
    layout_with_fr(mod, niter = 2000)
  } else {
    matrix(c(0, 0), nrow = 1)
  }
  par(mar = c(5, 2, 5, 2))
  plot(
    mod,
    layout = net_layout,
    rescale = TRUE,
    vertex.color = vertex_col,
    vertex.shape = vertex_shape,
    vertex.size = vertex_size,
    vertex.frame.color = "grey35",
    vertex.frame.width = 0.6,
    vertex.label = vertex_label,
    vertex.label.cex = 0.75,
    vertex.label.color = "grey15",
    vertex.label.family = "sans",
    vertex.label.dist = 0.8,
    edge.color = edge_col,
    edge.width = 0.8,
    main = nm,
    cex.main = 1.4
  )
  backend_info <- if (ppi_backend == "string") {
    paste0("STRING v", string_ver, " | Score >= ", score_cut)
  } else {
    "CAPRINIM | Tier-1 + Tier-2 + Tier-3"
  }
  
  mtext(
    paste0(backend_info, " | BioNet FDR = ", scoring_cutoff),
    side = 3,
    line = 0.5,
    cex = 0.85,
    col = "grey35"
  )
  mtext(
    sprintf(
      paste0("Nodes: %d | Edges: %d | ", "Positive: %d | Negative: %d | ", "Total score: %.2f"),
      vcount(mod),
      ecount(mod),
      sum(sc > 0),
      sum(sc < 0),
      sum(sc)
    ),
    side = 1,
    line = 2,
    cex = 0.8,
    col = "grey35"
  )
  legend(
    "topleft",
    title = "log2FC",
    legend = c("<= -2", "-1", "0", "+1", ">= +2", "NA"),
    fill = c(pal[1], pal[51], pal[101], pal[151], pal[201], "grey75"),
    border = "grey60",
    bty = "n",
    cex = 0.8
  )
  legend(
    "topright",
    title = "BioNet score",
    legend = c("Non-negative score", "Negative score", "PPI interaction"),
    pch = c(21, 22, NA),
    pt.bg = "grey80",
    pt.cex = 1.4,
    lty = c(NA, NA, 1),
    col = c("grey35", "grey35", "grey55"),
    bty = "n",
    cex = 0.8
  )
  mtext("Node size: absolute BioNet score", side = 1, line = 3.2, cex = 0.75, col = "grey45")
}
dev.off()
write_csv(bind_rows(summary_tables), file.path(out_dir, "BioNet_summary.csv"))
write_csv(bind_rows(module_tables), file.path(out_dir, "BioNet_all_modules.csv"))
saveRDS(bionet_list, file.path(out_dir, "bionet_modules.rds"))
