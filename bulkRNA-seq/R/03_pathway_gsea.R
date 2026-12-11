source("R/00_common.R")
suppressPackageStartupMessages(library(clusterProfiler))
set.seed(5411)
result_file <- file.path(out, "tables", "DESeq2_normal_vs_abnormal_all_genes.tsv")
clean_label <- function(x) {
  x <- sub("^HALLMARK_", "", x)
  x <- sub("^REACTOME_", "", x)
  x <- sub("^KEGG_MEDICUS_", "", x)
  x <- gsub("_", " ", x)
  tools::toTitleCase(tolower(x))
}

wrap_label <- function(x, width = 48) {
  vapply(x, function(value) {
    paste(strwrap(value, width = width), collapse = "\n")
  }, character(1))
}

run_gsea <- function(term_data) {
  term2gene <- unique(term_data[, c("term", "gene")])
  term2name <- unique(term_data[, c("term", "description")])
  term2name$description <- ifelse(
    is.na(term2name$description) | term2name$description == "",
    clean_label(term2name$term),
    term2name$description
  )
  clusterProfiler::GSEA(
    geneList = gene_list,
    TERM2GENE = term2gene,
    TERM2NAME = term2name,
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 1,
    pAdjustMethod = "BH",
    eps = 0,
    by = "fgsea",
    seed = TRUE,
    verbose = FALSE
  )
}

result <- read_tsv(result_file)
rank_df <- result[
  !is.na(result$stat) & !is.na(result$entrez_id) & result$entrez_id != "",
  c("entrez_id", "stat")
]
rank_df <- rank_df[order(abs(rank_df$stat), decreasing = TRUE), , drop = FALSE]
rank_df <- rank_df[!duplicated(rank_df$entrez_id), , drop = FALSE]
gene_list <- rank_df$stat
names(gene_list) <- as.character(rank_df$entrez_id)
gene_list <- sort(gene_list, decreasing = TRUE)

symbol_map_df <- result[
  !is.na(result$entrez_id) & result$entrez_id != "" &
    !is.na(result$gene_symbol) & result$gene_symbol != "",
  c("entrez_id", "gene_symbol")
]
symbol_map_df <- symbol_map_df[!duplicated(symbol_map_df$entrez_id), , drop = FALSE]
symbol_map <- setNames(symbol_map_df$gene_symbol, as.character(symbol_map_df$entrez_id))

add_leading_edge_symbols <- function(x) {
  if (!nrow(x) || !"core_enrichment" %in% names(x)) {
    x$leading_edge_gene_symbols <- character(nrow(x))
    return(x)
  }
  x$leading_edge_gene_symbols <- vapply(
    strsplit(as.character(x$core_enrichment), "/", fixed = TRUE),
    function(ids) {
      symbols <- unname(symbol_map[ids])
      symbols <- symbols[!is.na(symbols) & nzchar(symbols)]
      paste(unique(symbols), collapse = "/")
    },
    character(1)
  )
  x
}


# Frozen MSigDB inputs; no download or silently updated gene sets.
collections <- c("Hallmark", "Reactome", "KEGG_Medicus")
summary_rows <- list()
for (collection in collections) {
  term_data <- read_tsv(file.path("reference/gene_sets",
    paste0("MSigDB_2026.1_", collection, "_TERM2GENE.tsv.gz")))
  obj <- run_gsea(term_data)
  x <- add_leading_edge_symbols(as.data.frame(obj))
  write_tsv(x, paste0(collection, "_GSEA_normal_vs_abnormal.tsv"))
  save_object(obj, paste0("03_", collection, "_GSEA.rds"))
  # NES_display changes the sign for presentation, not the underlying GSEA calculation.
  x$NES_normal_vs_abnormal <- x$NES
  x$NES_display_abnormal_vs_normal <- -x$NES
  x$display_direction <- ifelse(x$NES < 0, "abnormal", "normal")
  write_tsv(x, paste0(collection, "_GSEA_display.tsv"))
  sig <- !is.na(x$p.adjust) & x$p.adjust < .05
  summary_rows[[collection]] <- data.frame(collection=collection, tested=nrow(x),
    significant=sum(sig), higher_in_normal=sum(sig & x$NES > 0),
    higher_in_abnormal=sum(sig & x$NES < 0))
}
write_tsv(do.call(rbind, summary_rows), "pathway_summary.tsv")
session_log("03_pathway_gsea")
