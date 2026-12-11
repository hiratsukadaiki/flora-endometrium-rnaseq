source("R/00_common.R")
suppressPackageStartupMessages(library(DESeq2))
manifest <- read.csv(file.path(OUT, "tables/08_unit_manifest.csv"))
units <- readRDS(objfile("08_pseudobulk"))
all <- list()
summ <- list()
for (u in manifest$unit[manifest$eligible]) {
  ct <- units[[u]]$counts
  md <- units[[u]]$metadata
  md$flora_group <- factor(md$flora_group, levels = c("abnormal", "normal"))
  md$pooled_library <- factor(md$pooled_library)
  design <- ~pooled_library + flora_group
  mm <- model.matrix(design, md)
  stopifnot(identical(rownames(md), colnames(ct)), qr(mm)$rank == ncol(mm), all(md$n_cells >=
    20))
  wt(data.frame(patient = rownames(mm), mm, check.names = FALSE), paste0("09_design_", u))
  ct <- ct[rowSums(ct >= 10) >= 2, , drop = FALSE]
  storage.mode(ct) <- "integer"
  message("DESeq2 ", u, " ", nrow(ct), " genes")
  dds <- DESeqDataSetFromMatrix(ct, md, design)
  dds <- DESeq(dds, quiet = TRUE)
  # Fit/rank in the original direction to reproduce both DE and stochastic GSEA.
  d <- as.data.frame(results(dds, contrast = c("flora_group", "normal", "abnormal"), alpha = 0.1))
  d$gene <- rownames(d)
  d$unit <- u
  d$family <- manifest$family[match(u, manifest$unit)]
  d$level <- manifest$level[match(u, manifest$unit)]
  d$compartment <- manifest$compartment[match(u, manifest$unit)]
  d$CI95_lower <- d$log2FoldChange - 1.96 * d$lfcSE
  d$CI95_upper <- d$log2FoldChange + 1.96 * d$lfcSE
  all[[u]] <- d
  norm <- counts(dds, normalized = TRUE)
  wt(data.frame(gene = rownames(norm), norm, check.names = FALSE), paste0("09_normalized_counts_",
    u))
  wt(data.frame(patient = colnames(ct), n_cells = md$n_cells, raw_library_size = colSums(ct),
    size_factor = sizeFactors(dds)), paste0("09_sample_QC_", u))
  saveRDS(dds, objfile(paste0("09_DESeq2_", u)))
  if (manifest$family[match(u, manifest$unit)] == "major") {
    vs <- varianceStabilizingTransformation(dds, blind = FALSE)
    pp <- plotPCA(vs, intgroup = c("patient", "flora_group", "pooled_library"), returnData = TRUE)
    wt(pp, paste0("09_pseudobulk_PCA_data_", u))
  }
  summ[[u]] <- data.frame(unit = u, genes_prefiltered = nrow(ct), residual_df = nrow(mm) - qr(mm)$rank)
  rm(dds)
  gc(FALSE)
}
d <- do.call(rbind, all)
# Separate multiplicity families: 7 eligible broad units; 28 eligible fine/pooled units.
d$FDR_family <- ave(d$pvalue, d$family, FUN = function(z) p.adjust(z, "BH"))
d$FDR_level <- ave(d$pvalue, interaction(d$family, d$level, drop = TRUE), FUN = function(z) p.adjust(z,
  "BH"))
wt(d, "09_DESeq2_normal_vs_abnormal")
# Main exported direction: positive = abnormal higher. p-values/FDR remain unchanged.
a <- d
a$log2FoldChange <- -d$log2FoldChange
a$stat <- -d$stat
a$CI95_lower <- -d$CI95_upper
a$CI95_upper <- -d$CI95_lower
wt(a, "09_DESeq2_abnormal_vs_normal")
wt(a[!is.na(a$FDR_family) & a$FDR_family < 0.1 & abs(a$log2FoldChange) >= 0.6, ], "09_DEGs_abnormal_vs_normal")
wt(do.call(rbind, summ), "09_DESeq2_summary")
session("09")
