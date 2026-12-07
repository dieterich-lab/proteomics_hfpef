library(SummarizedExperiment)
library(DEP2)
library(limma)

source("utils.R")

prepare_protein <- function(se) {
  input <- se[rowSums(!is.na(assay(se))) > 0, ]
  norm <- DEP2::normalize_vsn(input)
  set.seed(42)
  imp <- DEP2::impute(norm, fun="MinProb", q=0.01)
  stopifnot(identical(
    dimnames(input), dimnames(imp)), 
    identical(dimnames(norm), dimnames(imp)), 
    all(is.finite(assay(imp))))
  assays(imp) <- S4Vectors::SimpleList(
    vsn=assay(imp), 
    vsn_observed=assay(norm), 
    counts=assay(input))
  imp
}

protein_tests <- function(se) {
  groups <- unique(as.character(colData(se)$condition))
  hfd <- grep("_HFD$", groups, value=TRUE)
  ctrl <- sub("_HFD$", "_Ctrl", hfd)
  stopifnot(length(hfd) > 0L, all(ctrl %in% groups))
  paste0(hfd, "_vs_", ctrl)
}

test_protein <- function(se, tests=protein_tests(se), block=TRUE, min_obs=1) {
  cd <- droplevels(as.data.frame(colData(se)))
  design <- model.matrix(~0 + condition, cd)
  colnames(design) <- levels(cd$condition)
  pairs <- strsplit(tests, "_vs_", fixed=TRUE)
  stopifnot(all(lengths(pairs)==2), all(unlist(pairs) %in% colnames(design)))
  cm <- limma::makeContrasts(contrasts=sub("_vs_","-",tests), levels=design)
  colnames(cm) <- tests
  mat <- assay(se, "vsn")
  rho <- NA_real_
  if (block) {
    rho <- limma::duplicateCorrelation(mat, design, block=cd$mouse)$consensus.correlation
    fit <- limma::lmFit(mat,design,block=cd$mouse,correlation=rho)
  } else {
    fit <- limma::lmFit(mat,design)
  }
  fit <- limma::eBayes(limma::contrasts.fit(fit,cm))
  obs <- !is.na(assay(se,"counts"))
  for (i in seq_along(tests)) {
    case <- cd$condition == pairs[[i]][1]
    ctrl <- cd$condition == pairs[[i]][2]
    nc <- rowSums(obs[,case,drop=FALSE])
    nt <- rowSums(obs[,ctrl,drop=FALSE])
    keep <- pmax(nc,nt) >= min_obs
    p <- fit$p.value[,i]
    adj <- p.adjust(p, "BH")
    adj[!keep] <- NA_real_
    values <- list(diff=fit$coefficients[,i], p.val=p, p.adj=adj, t=fit$t[,i],
                   n_case_obs=nc, n_ctrl_obs=nt, imputed=nc<sum(case) | nt<sum(ctrl),
                   on_off=keep & pmin(nc,nt)==0)
    for (field in names(values)) rowData(se)[[paste0(tests[i],"_",field)]] <- values[[field]]
  }
  metadata(se)$tests <- tests
  metadata(se)$block <- block
  metadata(se)$within_mouse_correlation <- rho
  se
}


# ============== main =======================

output_dir = "results"
min_obs = 1
block = TRUE

se <- readRDS(file.path(output_dir, "protein_se.rds"))
if ("vsn" %in% assayNames(se)) stop("Expected the SE saved directly by load_protein().")
tests <- protein_tests(se)
stopifnot(length(tests)==12L)
se <- prepare_protein(se)
se <- test_protein(se, tests, block=block, min_obs=min_obs)
ttopList <- extract_ttop(se)
out <- file.path(output_dir, "protein")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
saveRDS(se, file.path(output_dir, "protein_se.rds"))

se <- readRDS(file.path(output_dir, "protein_se.rds"))
ttopList <- extract_ttop(se)
source("visualization.R")
plot_volcano(ttopList, out, status_col = "imputed", status_labels = c("Annotated", "Bambu")) 
