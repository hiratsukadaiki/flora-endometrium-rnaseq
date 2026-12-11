source("R/00_common.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(clusterProfiler)
})
set.seed(5411)
counts <- read_object("01_counts_input.rds")
metadata <- read_object("01_metadata.rds")
empty_go_table <- function() data.frame(ID=character(), Description=character(),
 GeneRatio=character(), BgRatio=character(), pvalue=numeric(), p.adjust=numeric(),
 qvalue=numeric(), geneID=character(), Count=integer())
# Original fit direction is retained to reproduce rank ties and stochastic GSEA.
count_subset <- counts[, rownames(metadata), drop = FALSE]
keep_gene <- rowSums(count_subset >= 10L) >= 3L
count_filtered <- count_subset[keep_gene, , drop = FALSE]

design_formula <- ~ flora_group
design_matrix <- model.matrix(design_formula, data = metadata)
stopifnot(qr(design_matrix)$rank == ncol(design_matrix))

dds <- DESeqDataSetFromMatrix(
  countData = count_filtered,
  colData = metadata,
  design = design_formula
)
dds <- DESeq(dds, quiet = TRUE)

result <- as.data.frame(
  results(
    dds,
    contrast = c("flora_group", "Lacto90plus", "Below90"),
    alpha = deseq_independent_filter_alpha
  )
)
result$ensembl_id_version <- rownames(result)
result$ensembl_id <- sub("\\..*$", "", result$ensembl_id_version)
result$gene_symbol <- unname(mapIds(
  org.Hs.eg.db,
  keys = result$ensembl_id,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
))
result$entrez_id <- unname(mapIds(
  org.Hs.eg.db,
  keys = result$ensembl_id,
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "first"
))
result$comparison <- "normal (>=90%) vs abnormal (<90%)"
result$log2FC_interpretation <- ifelse(
  result$log2FoldChange > 0,
  "Higher in normal",
  ifelse(result$log2FoldChange < 0, "Higher in abnormal", "No change")
)
log2fc_threshold <- 0.6
fold_change_threshold <- 2^log2fc_threshold
result$passes_DEG_threshold <- !is.na(result$padj) &
  result$padj < deg_fdr_threshold &
  abs(result$log2FoldChange) >= log2fc_threshold
result$significance <- ifelse(
  result$passes_DEG_threshold & result$log2FoldChange > 0,
  "DEG_higher_in_90plus",
  ifelse(
    result$passes_DEG_threshold & result$log2FoldChange < 0,
    "DEG_higher_in_below90",
    "not_significant"
  )
)

result <- result[, c(
  "gene_symbol", "ensembl_id", "ensembl_id_version", "entrez_id",
  "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
  "comparison", "log2FC_interpretation", "passes_DEG_threshold", "significance"
)]
result <- result[order(result$padj, result$pvalue, na.last = TRUE), , drop = FALSE]
deg <- result[result$significance != "not_significant", , drop = FALSE]

write_tsv(result, "DESeq2_normal_vs_abnormal_all_genes.tsv")

normalized_counts <- as.data.frame(counts(dds, normalized = TRUE))
normalized_counts$ensembl_id_version <- rownames(normalized_counts)
normalized_counts <- normalized_counts[, c("ensembl_id_version", rownames(metadata))]
write_tsv(normalized_counts, "normalized_counts.tsv")

vst_data <- vst(dds, blind = FALSE)
pca <- plotPCA(vst_data, intgroup = "flora_group", returnData = TRUE)
percent_var <- round(100 * attr(pca, "percentVar"), 1)
pca$sample <- rownames(pca)
write_tsv(pca, "PCA_cohort.tsv")

universe_entrez <- unique(result$entrez_id[!is.na(result$pvalue) & !is.na(result$entrez_id)])
up_entrez <- unique(result$entrez_id[
  result$significance == "DEG_higher_in_90plus" & !is.na(result$entrez_id)
])
down_entrez <- unique(result$entrez_id[
  result$significance == "DEG_higher_in_below90" & !is.na(result$entrez_id)
])

run_go_ora <- function(genes) {
  if (length(genes) < 2L) return(empty_go_table())
  as.data.frame(enrichGO(
    gene = genes,
    universe = universe_entrez,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    minGSSize = 10,
    maxGSSize = 500,
    readable = TRUE
  ))
}

go_up <- run_go_ora(up_entrez)
go_down <- run_go_ora(down_entrez)
write_tsv(go_up, "GO_ORA_normal.tsv")
write_tsv(go_down, "GO_ORA_abnormal.tsv")

rank_df <- result[!is.na(result$stat) & !is.na(result$entrez_id), c("entrez_id", "stat")]
rank_df <- rank_df[order(abs(rank_df$stat), decreasing = TRUE), , drop = FALSE]
rank_df <- rank_df[!duplicated(rank_df$entrez_id), , drop = FALSE]
gene_list <- rank_df$stat
names(gene_list) <- rank_df$entrez_id
gene_list <- sort(gene_list, decreasing = TRUE)

go_gsea <- gseGO(
  geneList = gene_list,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  eps = 0,
  by = "fgsea",
  verbose = FALSE
)
go_gsea_df <- as.data.frame(go_gsea)
write_tsv(go_gsea_df, "GO_BP_GSEA_normal_vs_abnormal.tsv")


save_object(dds, "02_DESeq2_model.rds")
save_object(vst_data, "02_VST_cohort.rds")
save_object(attr(pca, "percentVar"), "02_PCA_cohort_variance.rds")
save_object(go_gsea, "02_GO_BP_GSEA.rds")
# Display direction matches scRNA-seq: positive = abnormal / normal.
display <- result
display$log2FoldChange <- -display$log2FoldChange
display$stat <- -display$stat
display$comparison <- "abnormal (<90%) vs normal (>=90%)"
display$log2FC_interpretation <- ifelse(display$log2FoldChange > 0, "Higher in abnormal",
 ifelse(display$log2FoldChange < 0, "Higher in normal", "No change"))
display$significance <- ifelse(!display$passes_DEG_threshold, "not_significant",
 ifelse(display$log2FoldChange > 0, "higher_in_abnormal", "higher_in_normal"))
write_tsv(display, "DESeq2_abnormal_vs_normal_all_genes.tsv")
write_tsv(display[display$passes_DEG_threshold, ], "DEG_abnormal_vs_normal.tsv")
write_tsv(data.frame(metric = c("input_samples", "cohort_samples", "normal", "abnormal",
 "input_genes", "tested_genes", "DEG", "higher_in_normal", "higher_in_abnormal"),
 value = c(ncol(counts), nrow(metadata), sum(metadata$group == "normal"),
 sum(metadata$group == "abnormal"), nrow(counts), nrow(result), nrow(deg),
 sum(deg$log2FoldChange > 0), sum(deg$log2FoldChange < 0))), "analysis_summary.tsv")
session_log("02_deseq_go")
