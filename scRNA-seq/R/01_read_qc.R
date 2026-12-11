source("R/00_common.R")
objects <- list()
qc <- list()
for (i in seq_len(nrow(samples))) {
  p <- samples$patient[i]
  ct <- Read10X(file.path("data/raw", p), gene.column = 2, unique.features = TRUE)
  stopifnot(inherits(ct, "sparseMatrix"))
  x <- CreateSeuratObject(ct, project = p, min.cells = 0, min.features = 0)
  x <- RenameCells(x, add.cell.id = p)
  x$patient <- p
  x$flora_group <- samples$flora_group[i]
  x$pooled_library <- samples$pooled_library[i]
  x[["percent.mt"]] <- PercentageFeatureSet(x, pattern = "^MT-")
  stopifnot(nrow(x) == 18129L)
  objects[[p]] <- x
  qc[[p]] <- data.frame(patient = p, n_cells = ncol(x), n_genes = nrow(x), median_counts = median(x$nCount_RNA),
    median_features = median(x$nFeature_RNA), median_percent_mt = median(x$percent.mt))
  rm(ct, x)
  gc()
}
for (x in objects) stopifnot(identical(rownames(x), rownames(objects[[1]])))
saveRDS(objects, objfile("01_input"))
wt(do.call(rbind, qc), "01_qc_before_filtering")
session("01")
