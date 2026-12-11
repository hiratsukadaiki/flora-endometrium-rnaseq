source("R/00_common.R")
suppressPackageStartupMessages(library(fgsea))
map <- read.csv("data/reference/gene_id_mapping.csv", colClasses = "character")
d <- read.csv(file.path(OUT, "tables/09_DESeq2_normal_vs_abnormal.csv"))
files <- c(Hallmark = "MSigDB_2026.1_Hallmark_TERM2GENE.tsv.gz", Reactome = "MSigDB_2026.1_Reactome_TERM2GENE.tsv.gz")
paths <- lapply(files, function(f) {
  z <- read.delim(gzfile(file.path("data/reference", f)), colClasses = "character")
  stopifnot(all(z$db_version == "2026.1.Hs"))
  lapply(split(z$gene, z$term), unique)
})
all <- list()
ranks_saved <- list()
coverage <- list()
for (u in unique(d$unit)) {
  a <- d[d$unit == u & is.finite(d$stat) & is.finite(d$pvalue), ]
  a$entrez_id <- map$entrez_id[match(a$gene, map$gene)]
  a <- a[!is.na(a$entrez_id) & nzchar(a$entrez_id), ]
  a <- a[order(abs(a$stat), decreasing = TRUE), ]
  a <- a[!duplicated(a$entrez_id), ]
  ranks <- sort(setNames(a$stat, a$entrez_id), decreasing = TRUE)
  ranks_saved[[u]] <- a[, c("unit", "gene", "entrez_id", "stat")]
  for (cl in names(paths)) {
    message("GSEA ", u, " ", cl)
    set.seed(1234)
    g <- as.data.frame(fgseaMultilevel(paths[[cl]], ranks, minSize = 10, maxSize = 500, eps = 0,
      nPermSimple = 10000, BPPARAM = BiocParallel::SerialParam(RNGseed = 1234)))
    g$leadingEdge_entrez <- vapply(g$leadingEdge, paste, character(1), collapse = ";")
    g$leadingEdge <- vapply(g$leadingEdge, function(v) paste(a$gene[match(v, a$entrez_id)],
      collapse = ";"), character(1))
    g$unit <- u
    g$collection <- cl
    g$family <- a$family[1]
    g$level <- a$level[1]
    g$compartment <- a$compartment[1]
    all[[paste(u, cl)]] <- g
    coverage[[paste(u, cl)]] <- data.frame(unit = u, collection = cl, pathway = names(paths[[cl]]),
      set_size = lengths(paths[[cl]]), ranked_overlap = vapply(paths[[cl]], function(z) sum(z %in%
        names(ranks)), integer(1)))
  }
}
g <- do.call(rbind, all)
g$FDR_family_collection <- ave(g$pval, interaction(g$family, g$collection, drop = TRUE), FUN = function(z) p.adjust(z,
  "BH"))
g$FDR_level_collection <- ave(g$pval, interaction(g$family, g$level, g$collection, drop = TRUE),
  FUN = function(z) p.adjust(z, "BH"))
wt(g, "10_GSEA_normal_vs_abnormal")
a <- g
a$NES <- -g$NES
a$ES <- -g$ES
wt(a, "10_GSEA_abnormal_vs_normal")
wt(do.call(rbind, ranks_saved), "10_GSEA_ranked_genes_normal_vs_abnormal")
wt(do.call(rbind, coverage), "10_GSEA_gene_coverage")
session("10")
