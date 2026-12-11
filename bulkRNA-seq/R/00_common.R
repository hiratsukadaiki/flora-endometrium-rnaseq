# Run from the bulkRNA-seq project directory. No external analysis paths are used.
extra <- Sys.getenv("FLORA_R_LIBRARY")
if (nzchar(extra)) {
  .libPaths(c(extra, .libPaths()))
} else if (dir.exists("renv/library") && requireNamespace("renv", quietly = TRUE)) {
  renv::load(project = ".")
}
out <- Sys.getenv("FLORA_OUTPUT", "results")
for (d in c("tables", "objects", "logs"))
  dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)
read_tsv <- function(file) read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, filename) {
  write.table(x, file.path(out, "tables", filename), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
}
save_object <- function(x, filename) saveRDS(x, file.path(out, "objects", filename))
read_object <- function(filename) readRDS(file.path(out, "objects", filename))
session_log <- function(stage) capture.output(sessionInfo(),
  file = file.path(out, "logs", paste0(stage, "_sessionInfo.txt")))

# Match the DESeq2 independent-filter target to the final DEG FDR.
deg_fdr_threshold <- 0.10
deseq_independent_filter_alpha <- deg_fdr_threshold
