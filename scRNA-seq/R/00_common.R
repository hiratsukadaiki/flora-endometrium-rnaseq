# Run from the scRNA-seq directory. All paths are relative to this project.
library_override <- Sys.getenv("FLORA_R_LIBRARY")
if (nzchar(library_override)) {
  .libPaths(c(normalizePath(library_override, mustWork = TRUE), .libPaths()))
} else if (dir.exists("renv/library")) {
  if (!requireNamespace("renv", quietly = TRUE)) stop("Install renv to load the restored library.")
  renv::load(project = ".")
}
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
})
options(Seurat.object.assay.version = "v5", future.globals.maxSize = 8 * 1024^3, warn = 1)
future::plan("sequential")
set.seed(1234)
OUT <- Sys.getenv("FLORA_OUTPUT", "results")
for (d in c("objects", "tables", "logs")) dir.create(file.path(OUT, d), recursive = TRUE,
  showWarnings = FALSE)
samples <- read.csv("config/samples.csv", stringsAsFactors = FALSE)
stopifnot(identical(samples$patient, c("Normal_1", "Abnormal_1", "Normal_2", "Abnormal_2", "Normal_3")))
patients <- c("Normal_1", "Normal_2", "Normal_3", "Abnormal_1", "Abnormal_2")
info <- samples[match(patients, samples$patient), ]
rownames(info) <- patients
wt <- function(x, name) write.csv(x, file.path(OUT, "tables", paste0(name, ".csv")), row.names = FALSE)
objfile <- function(name) file.path(OUT, "objects", paste0(name, ".rds"))

session <- function(stage) capture.output(sessionInfo(), file = file.path(OUT, "logs", paste0(stage,
  "_sessionInfo.txt")))
# Cluster IDs are arbitrary. Allow exact label permutations, but never transfer names across
# changed memberships. The reference file is a validation target, not clustering input.
check_partition <- function(labels, cells, reference_column, tag) {
  ref <- read.csv("data/annotation/expected_cell_assignments.csv", colClasses = "character")
  j <- match(cells, ref$cell_id)
  stopifnot(!anyNA(j))
  expected <- ref[[reference_column]][j]
  tab <- table(computed = as.character(labels), expected = expected)
  wt(as.data.frame(tab), paste0("partition_check_", tag))
  if (any(rowSums(tab > 0) != 1) || any(colSums(tab > 0) != 1))
    stop("Cluster memberships differ from reviewed reference: ", tag, ". Inspect partition_check table; do not apply annotation maps blindly.")
  mapping <- setNames(colnames(tab)[max.col(tab, ties.method = "first")], rownames(tab))
  unname(mapping[as.character(labels)])
}
