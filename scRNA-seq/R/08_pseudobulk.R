source("R/00_common.R")
x <- readRDS(objfile("07_final_annotated"))
m <- x[[]]
raw <- LayerData(x, assay = "RNA", layer = "counts")
focus <- m$subtype_compartment %in% c("stroma", "epithelial", "immune")
clusters <- unique(m$subtype_cluster[focus])
clusters <- clusters[order(match(substr(clusters, 1, 1), c("S", "E", "I", "T")), as.integer(substring(clusters,
  2)))]
defs <- lapply(clusters, function(k) {
  z <- m[m$subtype_cluster == k, ]
  data.frame(unit = k, level = "fine_cluster", compartment = z$subtype_compartment[1], label = z$celltype_subtype[1],
    members = k, caution = if (grepl("low_RNA|unresolved|mixed|epithelial_ECM", z$celltype_subtype[1],
      ignore.case = TRUE))
      "identity_or_quality_caution" else "annotation_is_provisional")
})
add <- function(u, c, l, mem) defs[[length(defs) + 1L]] <<- data.frame(unit = u, level = "annotation_pool",
  compartment = c, label = l, members = paste(mem, collapse = ";"), caution = "Related annotations pooled; overlaps fine clusters")
add("P_E_glandular", "epithelial", "Glandular_like", c("E0", "E9"))
add("P_E_secretory", "epithelial", "Secretory_glandular_like", c("E1", "E3"))
add("P_E_luminal", "epithelial", "Luminal_like", c("E2", "E4", "E5", "E6"))
add("P_S_DIO2", "stroma", "DIO2_related_stroma", c("S2", "S3"))
add("P_I_uNK1", "immune", "uNK1_like_family", c("I1", "I3", "I8", "I10"))
add("P_I_macrophage", "immune", "FOLR2_related_macrophage", c("I5", "I6", "I7", "I9", "I11"))
add("P_T_CD8", "immune", "CD8_T", c("T0", "T1"))
manifest <- do.call(rbind, defs)
manifest$family <- "subtype"
major <- c("Stromal", "Epithelial", "Myeloid", "NK", "T", "Vascular_endothelial", "Perivascular",
           "Lymphatic_endothelial", "B", "Immune_unresolved", "Unresolved")
manifest <- rbind(data.frame(unit = major, level = "major", compartment = major, label = major,
  members = major, caution = "Broad compartment", family = "major"), manifest)
# AggregateExpression sums raw RNA counts (not integrated coordinates or log-normalized data).
x$pb_key <- paste0(x$subtype_cluster, "X", x$patient)
pb <- AggregateExpression(x, assays = "RNA", group.by = "pb_key", return.seurat = FALSE, verbose = FALSE)$RNA
# Seurat replaces underscores in group keys during aggregation. Restore GEO aliases
# in the exported matrix after checking the transformation is one-to-one.
original_keys <- unique(x$pb_key)
seurat_keys <- gsub("_", "-", original_keys, fixed = TRUE)
stopifnot(!anyDuplicated(seurat_keys), setequal(colnames(pb), seurat_keys),
          sum(pb) == sum(raw))
colnames(pb) <- original_keys[match(colnames(pb), seurat_keys)]
units <- list()
cc <- list()
for (i in seq_len(nrow(manifest))) {
  a <- manifest[i, ]
  members <- strsplit(a$members, ";", fixed = TRUE)[[1]]
  ix <- if (a$level == "major")
    m$celltype_major_refined %in% members else m$subtype_cluster %in% members
  md <- info
  md$n_cells <- as.integer(table(factor(m$patient[ix], levels = patients)))
  ct <- vapply(patients, function(p) Matrix::rowSums(raw[, ix & m$patient == p, drop = FALSE]),
    numeric(nrow(raw)))
  rownames(ct) <- rownames(raw)
  colnames(ct) <- patients
  stopifnot(all(ct == round(ct)), all(ct >= 0))
  units[[a$unit]] <- list(counts = ct, metadata = md)
  cc[[a$unit]] <- data.frame(unit = a$unit, patient = patients, flora_group = info$flora_group,
    n_cells = md$n_cells)
}
cc <- do.call(rbind, cc)
manifest$min_cells <- vapply(manifest$unit, function(u) min(cc$n_cells[cc$unit == u]), integer(1))
manifest$eligible <- manifest$min_cells >= 20L
stopifnot(sum(manifest$eligible & manifest$family == "major") == 7, sum(manifest$eligible & manifest$family ==
  "subtype") == 28)
wt(manifest, "08_unit_manifest")
wt(cc, "08_unit_patient_cell_counts")
saveRDS(units, objfile("08_pseudobulk"))
# Descriptive expression for every gene/cluster/patient, including units too small for DE.
detection <- list()
for (k in clusters) for (p in patients) detection[[paste0(k, "X", p)]] <- Matrix::rowSums(raw[,
  m$subtype_cluster == k & m$patient == p, drop = FALSE] > 0)
saveRDS(list(counts = pb, detection = do.call(cbind, detection), n_cells = cc, genes = rownames(raw)),
  objfile("08_counts_detection"))
# Patient proportions: retain unresolved cells in denominators; no cells treated as
# replicates.
comps <- list()
add_comp <- function(field, level, parent, ix) {
  tb <- table(patient = factor(m$patient[ix], levels = patients), category = factor(as.character(m[[field]][ix])))
  z <- as.data.frame(tb, stringsAsFactors = FALSE)
  names(z)[3] <- "n_cells"
  z$level <- level
  z$parent <- parent
  z$parent_n_cells <- as.integer(rowSums(tb)[z$patient])
  z$all_n_cells <- as.integer(table(factor(m$patient, levels = patients))[z$patient])
  z$percent_parent <- 100 * z$n_cells/z$parent_n_cells
  z$percent_all <- 100 * z$n_cells/z$all_n_cells
  z$flora_group <- info[z$patient, "flora_group"]
  comps[[paste(level, parent, sep = "_")]] <<- z
}
add_comp("celltype_major_refined", "major", "All", rep(TRUE, nrow(m)))
for (par in unique(m$celltype_major_refined)) for (f in c("subtype_family", "celltype_subtype")) add_comp(f,
  f, par, m$celltype_major_refined == par)
for (par in c("stroma", "epithelial", "immune")) add_comp("subtype_cluster", "fine_cluster", par,
  m$subtype_compartment == par)
co <- do.call(rbind, comps)
wt(co, "08_composition_patient")
keys <- unique(co[, c("level", "parent", "category")])
ss <- list()
for (i in seq_len(nrow(keys))) for (den in c("parent", "all")) {
  k <- keys[i, ]
  z <- co[co$level == k$level & co$parent == k$parent & co$category == k$category, ]
  z <- z[match(patients, z$patient), ]
  v <- z[[paste0("percent_", den)]]
  ab <- z$flora_group == "abnormal"
  diff <- mean(v[ab]) - mean(v[!ab])
  null <- apply(combn(5, 2), 2, function(j) mean(v[j]) - mean(v[-j]))
  ss[[length(ss) + 1L]] <- data.frame(k, denominator = den, normal_mean = mean(v[!ab]), abnormal_mean = mean(v[ab]),
    difference_pp_abnormal_minus_normal = diff, permutation_p = mean(abs(null) >= abs(diff) -
      1e-12))
}
s <- do.call(rbind, ss)
s$BH_FDR <- ave(s$permutation_p, interaction(s$level, s$parent, s$denominator, drop = TRUE), FUN = function(z) p.adjust(z,
  "BH"))
wt(s, "08_composition_group_summary")
session("08")
