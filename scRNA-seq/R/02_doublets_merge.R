source("R/00_common.R")
suppressPackageStartupMessages({
  library(scDblFinder)
  library(BiocParallel)
})
x <- readRDS(objfile("01_input"))
x <- lapply(x, function(z) subset(z, subset = nCount_RNA >= 500 & nFeature_RNA >= 200))
# Capture-level scoring; mitochondrial QC is applied AFTER doublet detection.
summary <- list()
for (capture in unique(samples$pooled_library)) {
  ids <- samples$patient[samples$pooled_library == capture]
  counts <- do.call(cbind, lapply(x[ids], function(z) LayerData(z, assay = "RNA", layer = "counts")))
  stopifnot(!anyDuplicated(colnames(counts)))
  set.seed(1234)
  sce <- scDblFinder(counts, clusters = FALSE, dbr.sd = 1, BPPARAM = SerialParam(RNGseed = 1234))
  for (p in ids) {
    j <- match(Cells(x[[p]]), colnames(sce))
    stopifnot(!anyNA(j))
    x[[p]]$scDblFinder.class <- as.character(sce$scDblFinder.class[j])
    x[[p]]$scDblFinder.score <- as.numeric(sce$scDblFinder.score[j])
    x[[p]]$doublet_capture <- capture
    m <- x[[p]][[]]
    summary[[p]] <- data.frame(patient = p, capture = capture, input_cells = nrow(m), singlet = sum(m$scDblFinder.class ==
      "singlet"), doublet = sum(m$scDblFinder.class == "doublet"), singlet_and_mt_pass = sum(m$scDblFinder.class ==
      "singlet" & m$percent.mt <= 5))
  }
  rm(counts, sce)
  gc()
}
wt(do.call(rbind, summary), "02_doublet_summary")
md <- do.call(rbind, lapply(x, function(z) {
  m <- z[[]]
  m$cell_id <- rownames(m)
  m
}))
wt(md, "02_doublet_cell_metadata")
x <- lapply(x, function(z) subset(z, subset = percent.mt <= 5 & scDblFinder.class == "singlet"))
qc <- data.frame(patient = names(x), n_cells = vapply(x, ncol, numeric(1)), n_genes = vapply(x,
  nrow, numeric(1)))
wt(qc, "02_final_qc_summary")
expected <- read.csv("validation/reference/05_final_qc_summary.csv")
stopifnot(identical(qc$n_cells, as.numeric(expected$n_cells[match(qc$patient, expected$patient)])))
merged <- merge(x = x[[1]], y = x[-1], merge.data = FALSE, project = "RIF_flora_5samples")
merged$flora_group <- factor(merged$flora_group, levels = c("normal", "abnormal"))
stopifnot(ncol(merged) == 44495, nrow(merged) == 18129, length(Layers(merged[["RNA"]], search = "^counts")) ==
  5)
ref <- read.csv("data/annotation/expected_cell_assignments.csv", colClasses = "character")
stopifnot(setequal(Cells(merged), ref$cell_id))
saveRDS(merged, objfile("02_merged_counts"))
session("02")
