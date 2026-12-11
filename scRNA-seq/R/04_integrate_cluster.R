source("R/00_common.R")
x <- readRDS(objfile("03_pca"))
set.seed(1234)
x <- IntegrateLayers(x, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated.rpca",
  normalization.method = "LogNormalize", dims = 1:30)
x <- FindNeighbors(x, reduction = "integrated.rpca", dims = 1:30, k.param = 20, graph.name = c("rpca_nn",
  "rpca_snn"))
x <- FindClusters(x, graph.name = "rpca_snn", resolution = 0.4, algorithm = 1, random.seed = 1234,
  cluster.name = "cluster_main")
x$cluster_main <- factor(check_partition(x$cluster_main, Cells(x), "cluster_main", "whole"), levels = as.character(0:16))
Idents(x) <- "cluster_main"
x$seurat_clusters <- x$cluster_main
x <- RunUMAP(x, reduction = "integrated.rpca", dims = 1:30, reduction.name = "umap.rpca", seed.use = 1234)
x <- JoinLayers(x, assay = "RNA")
stopifnot(nrow(x) == 18129, ncol(x) == 44495, all(c("counts", "data") %in% Layers(x[["RNA"]])))
saveRDS(x, objfile("04_clustered"))
session("04")
