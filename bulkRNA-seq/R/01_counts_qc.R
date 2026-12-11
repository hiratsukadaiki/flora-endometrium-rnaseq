source("R/00_common.R")
metadata <- read_tsv("config/cohort.tsv")
raw <- read_tsv("data/raw/bulk_gene_counts.tsv.gz")
stopifnot(names(raw)[1] == "gene_id", !anyDuplicated(raw$gene_id),
          nrow(metadata) == 43L, !anyDuplicated(metadata$sample),
          !anyDuplicated(names(raw)), setequal(names(raw)[-1], metadata$sample),
          sum(metadata$group == "normal") == 16L,
          sum(metadata$group == "abnormal") == 27L)
counts <- as.matrix(raw[, metadata$sample, drop = FALSE])
rownames(counts) <- raw$gene_id
stopifnot(all(is.finite(counts)), all(counts >= 0), all(counts == round(counts)))
storage.mode(counts) <- "integer"
rownames(metadata) <- metadata$sample
metadata$flora_group <- factor(ifelse(metadata$group == "normal", "Lacto90plus", "Below90"),
                               levels = c("Below90", "Lacto90plus"))
save_object(counts, "01_counts_input.rds")
save_object(metadata, "01_metadata.rds")
write_tsv(metadata, "cohort.tsv")

# Reference exon lengths are used only for descriptive TPM.
lengths <- read_tsv("reference/gene_lengths.tsv")
idx <- match(rownames(counts), lengths$gene_id)
stopifnot(!anyDuplicated(lengths$gene_id), !anyNA(idx), all(lengths$length[idx] > 0))
rpk <- counts / (lengths$length[idx] / 1000)
tpm <- sweep(rpk, 2, colSums(rpk) / 1e6, "/")
save_object(tpm, "01_TPM_all_genes.rds")
con <- gzfile(file.path(out, "tables", "TPM_all_genes.tsv.gz"), "wt")
write.table(data.frame(ensembl_id_version = rownames(tpm), tpm, check.names = FALSE),
            con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
session_log("01_counts_qc")
