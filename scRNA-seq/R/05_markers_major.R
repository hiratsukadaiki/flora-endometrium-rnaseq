source("R/00_common.R")
x <- readRDS(objfile("04_clustered"))
Idents(x) <- "cluster_main"
markers <- FindAllMarkers(x, assay = "RNA", slot = "data", only.pos = TRUE, test.use = "wilcox",
  min.pct = 0.01, logfc.threshold = 0.1, return.thresh = 0.01, max.cells.per.ident = Inf, densify = FALSE,
  random.seed = 1234)
wt(markers, "05_major_cluster_markers")
sig <- markers[!is.na(markers$p_val_adj) & markers$p_val_adj < 0.05, ]
top <- do.call(rbind, lapply(split(sig, sig$cluster), function(z) head(z[order(-z$avg_log2FC), ], 10)))
wt(top, "05_major_top10_markers")
map <- read.csv("data/annotation/major_map.csv", stringsAsFactors = FALSE)
j <- match(as.character(x$cluster_main), map$cluster_main)
stopifnot(!anyNA(j))
for (f in c("celltype_major_reviewed", "lineage_reviewed", "annotation_status_major")) x[[f]] <- map[[f]][j]
Idents(x) <- "celltype_major_reviewed"
saveRDS(x, objfile("05_major_annotated"))
session("05")
