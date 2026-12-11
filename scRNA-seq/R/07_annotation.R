source("R/00_common.R")
cols <- c("celltype_subtype", "subtype_family", "cell_state", "subtype_annotation_status", "subtype_reference",
  "subtype_cluster", "celltype_major_refined")
newmeta <- list()
for (name in c("Tcell", "epithelial", "immune_res06", "stroma")) {
  x <- readRDS(objfile(paste0("06_", name)))
  map <- read.csv(paste0("data/annotation/", name, "_map.csv"), colClasses = "character")
  if (name == "stroma")
    map$major_refined <- "Stromal"
  j <- match(as.character(x$subcluster), map$subcluster)
  stopifnot(!anyNA(j))
  sources <- c("subtype_label", "subtype_family", "state_annotation", "annotation_status", "reference_alignment",
    "subcluster", "major_refined")
  for (k in seq_along(cols)) x[[cols[k]]] <- map[[sources[k]]][j]
  prefix <- switch(name, Tcell = "T", epithelial = "E", immune_res06 = "I", stroma = "S")
  x$subtype_cluster <- paste0(prefix, x$subcluster)
  if (name == "immune_res06") {
    x$immune_subcluster <- x$subtype_cluster
    md <- x[[]]
    a <- newmeta$Tcell
    j <- match(rownames(a), rownames(md))
    stopifnot(!anyNA(j))
    md[j, cols] <- a[, cols]
    x <- AddMetaData(x, md[, cols, drop = FALSE])
  }
  Idents(x) <- "celltype_subtype"
  newmeta[[name]] <- x[[]]
  saveRDS(x, objfile(paste0("07_", name, "_annotated")))
  em <- Embeddings(x, "umap.rpca")
  d <- data.frame(cell_id = Cells(x), UMAP1 = em[, 1], UMAP2 = em[, 2], x[[]], check.names = FALSE)
  wt(d, paste0("07_", name, "_embedding_metadata"))
  rm(x)
  gc()
}
x <- readRDS(objfile("05_major_annotated"))
m <- x[[]]
m$celltype_subtype <- as.character(m$celltype_major_reviewed)
m$subtype_family <- m$celltype_subtype
m$cell_state <- "Not_subclassified"
m$subtype_annotation_status <- ifelse(m$celltype_subtype == "Unresolved", "identity_unresolved",
  "major_only")
m$subtype_reference <- "Major annotation retained"
m$subtype_cluster <- paste0("M", m$cluster_main)
m$celltype_major_refined <- as.character(m$celltype_major_reviewed)
m$subtype_compartment <- "Other_major_types"
m$immune_subcluster <- NA_character_
for (name in c("epithelial", "immune_res06", "stroma")) {
  a <- newmeta[[name]]
  j <- match(rownames(a), rownames(m))
  stopifnot(!anyNA(j))
  m[j, cols] <- a[, cols]
  m$subtype_compartment[j] <- if (name == "immune_res06")
    "immune" else name
  if (name == "immune_res06")
    m$immune_subcluster[j] <- a$immune_subcluster
}
x <- AddMetaData(x, m)
Idents(x) <- "celltype_subtype"
ref <- read.csv("data/annotation/expected_cell_assignments.csv", colClasses = "character")
j <- match(Cells(x), ref$cell_id)
for (f in c("subtype_cluster", "celltype_major_refined", "celltype_subtype")) stopifnot(identical(as.character(m[[f]]),
  ref[[f]][j]))
x@misc$final_analysis <- list(
  release_date = "2026-11-12", samples = samples, seed = 1234,
  integration = "RPCAIntegration by patient; whole PCs 1:30; resolution 0.4",
  subtype_settings = read.csv(file.path(OUT, "tables/06_subtype_settings.csv")),
  annotation_maps = list.files("data/annotation", pattern = "_map.csv", full.names = TRUE),
  differential_model = "patient pseudobulk: ~ pooled_library + flora_group",
  primary_export_direction = "abnormal / normal",
  documentation = "docs/METHODS_ja.md")
saveRDS(x, objfile("07_final_annotated"))
m$cell_id <- rownames(m)
wt(m, "07_cell_metadata")
summary <- do.call(rbind, lapply(split(m, m$subtype_cluster), function(z) {
  data.frame(cluster = z$subtype_cluster[1], celltype = z$celltype_subtype[1],
    major = z$celltype_major_refined[1], status = z$subtype_annotation_status[1],
    n_cells = nrow(z), n_patients = length(unique(z$patient)))
}))
wt(summary, "07_annotation_summary")
wt(as.data.frame(table(celltype = m$celltype_major_refined)), "07_major_cell_counts")
em <- Embeddings(x, "umap.rpca")
wt(data.frame(cell_id = Cells(x), UMAP1 = em[, 1], UMAP2 = em[, 2]), "07_whole_UMAP")
wt(data.frame(gene = rownames(x)), "07_measured_genes")
session("07")
