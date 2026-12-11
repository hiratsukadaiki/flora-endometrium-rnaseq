source("R/00_common.R")
# Each compartment is rebuilt from RAW RNA counts, retaining all input genes.  T cells are the
# T-marker-supported immune cluster 0, not only the original major T cluster.
settings <- data.frame(lineage = c("stroma", "epithelial", "immune_res06", "Tcell"), npcs = c(50,
  50, 50, 30), dims = c(20, 20, 20, 10), resolution = c(0.4, 0.4, 0.6, 0.4), k_weight = c(100,
  100, 100, 50), prefix = c("S", "E", "I", "T"))
wt(settings, "06_subtype_settings")
for (i in seq_len(nrow(settings))) {
  s <- settings[i, ]
  name <- s$lineage
  if (name == "Tcell") {
    parent <- readRDS(objfile("06_immune_res06"))
    cells <- Cells(parent)[parent$subcluster == "0"]
  } else {
    parent <- readRDS(objfile("05_major_annotated"))
    groups <- switch(name, stroma = "Stromal", epithelial = "Epithelial", immune_res06 = c("NK",
      "T", "Myeloid", "Immune_unresolved"))
    cells <- Cells(parent)[parent$celltype_major_reviewed %in% groups]
  }
  m <- parent[[]][cells, , drop = FALSE]
  x <- CreateSeuratObject(LayerData(parent, assay = "RNA", layer = "counts")[, cells, drop = FALSE],
    meta.data = m, project = name, min.cells = 0, min.features = 0)
  rm(parent, m)
  gc()
  x[["RNA"]] <- split(x[["RNA"]], f = factor(x$patient, levels = samples$patient[samples$patient %in% x$patient]))
  set.seed(1234)
  x <- NormalizeData(x, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  x <- ScaleData(x, features = VariableFeatures(x), verbose = FALSE)
  x <- RunPCA(x, features = VariableFeatures(x), npcs = s$npcs, seed.use = 1234, verbose = FALSE)

  wt(data.frame(gene = VariableFeatures(x)), paste0("06_", name, "_variable_features"))
  # Original integration steps began in a new session with this seed.
  set.seed(1234)
  x <- IntegrateLayers(x, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated.rpca",
    normalization.method = "LogNormalize", dims = seq_len(s$dims), k.weight = s$k_weight)
  graph <- if (name == "stroma")
    "stroma" else "sub"
  x <- FindNeighbors(x, reduction = "integrated.rpca", dims = seq_len(s$dims), k.param = 20, graph.name = paste0(graph,
    c("_nn", "_snn")))
  x <- FindClusters(x, graph.name = paste0(graph, "_snn"), resolution = s$resolution, algorithm = 1,
    random.seed = 1234, cluster.name = "subcluster")
  col <- if (name == "immune_res06")
    "immune_subcluster" else "subtype_cluster"
  ids <- check_partition(paste0(s$prefix, x$subcluster), Cells(x), col, name)
  x$subcluster <- factor(substring(ids, 2), levels = as.character(sort(unique(as.integer(substring(ids,
    2))))))
  Idents(x) <- "subcluster"
  x <- RunUMAP(x, reduction = "integrated.rpca", dims = seq_len(s$dims), reduction.name = "umap.rpca",
    seed.use = 1234)
  x <- JoinLayers(x, assay = "RNA")
  saveRDS(x, objfile(paste0("06_", name)))
  # Stroma used the same exploratory marker thresholds as the whole-tissue analysis.
  # Epithelial/immune/T-cell marker review used the more restrictive .25/.25 thresholds.
  markers <- FindAllMarkers(x, assay = "RNA", only.pos = TRUE, test.use = "wilcox",
    min.pct = if (name == "stroma") 0.01 else 0.25,
    logfc.threshold = if (name == "stroma") 0.1 else 0.25,
    random.seed = if (name == "stroma") 1234 else 1, verbose = FALSE)
  wt(markers, paste0("06_", name, "_markers"))
  sig <- markers[!is.na(markers$p_val_adj) & markers$p_val_adj < 0.05, ]
  top <- do.call(rbind, lapply(split(sig, sig$cluster), function(z) head(z[order(-z$avg_log2FC), ], 30)))
  wt(top, paste0("06_", name, "_top30_markers"))
  wt(aggregate(x[[]][, c("nCount_RNA", "nFeature_RNA", "percent.mt")], list(cluster = x$subcluster),
    median), paste0("06_", name, "_QC_medians"))
  wt(as.data.frame(table(cluster = x$subcluster, patient = x$patient)), paste0("06_", name, "_patient_counts"))
  rm(x, markers)
  gc()
}
session("06")
