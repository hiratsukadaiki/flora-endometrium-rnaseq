# Export the comprehensive major-population survey from the canonical stage-09 fits.
# No second model fitting or alternate FDR scope is used here.
source("R/00_common.R")
m <- read.csv(file.path(OUT, "tables/08_unit_manifest.csv"))
cc <- read.csv(file.path(OUT, "tables/08_unit_patient_cell_counts.csv"))
m <- m[m$family == "major", ]
major <- c("Stromal", "Epithelial", "Myeloid", "NK", "T", "Vascular_endothelial", "Perivascular",
 "Lymphatic_endothelial", "B", "Immune_unresolved", "Unresolved")
m <- m[match(major, m$unit), ]
manifest <- data.frame(unit=m$unit,
 total_cells=vapply(m$unit, function(u) sum(cc$n_cells[cc$unit==u]), numeric(1)),
 min_cells_per_patient=m$min_cells, eligible=m$eligible,
 reason=ifelse(m$eligible, "Tested", "Not tested: <20 cells in at least one patient"),
 annotation_caution=ifelse(grepl("[Uu]nresolved", m$unit), "Identity unresolved", ""))
stopifnot(nrow(manifest)==11, sum(manifest$eligible)==7, sum(manifest$total_cells)==44495)
wt(manifest, "13_all_major_eligibility")
wt(cc[cc$unit %in% major, ], "13_all_major_patient_cell_counts")
d <- read.csv(file.path(OUT, "tables/09_DESeq2_abnormal_vs_normal.csv"))
d <- d[d$family=="major", ]
d$FDR_all_major <- d$FDR_family
d$DEG <- !is.na(d$FDR_family) & d$FDR_family < 0.1 & abs(d$log2FoldChange) >= 0.6
d$direction <- ifelse(d$log2FoldChange > 0, "Higher in abnormal", "Lower in abnormal")
wt(d, "13_all_major_DESeq2_abnormal_vs_normal")
wt(d[d$DEG, ], "13_all_major_DEGs_abnormal_vs_normal")
summary <- manifest
for (field in c("genes_prefiltered", "genes_valid_pvalue", "DEG_total", "higher_abnormal", "lower_abnormal")) summary[[field]] <- NA_integer_
for (u in summary$unit[summary$eligible]) {
  i <- match(u, summary$unit); z <- d[d$unit == u, ]; sig <- z[z$DEG, ]
  summary$genes_prefiltered[i] <- nrow(z)
  summary$genes_valid_pvalue[i] <- sum(!is.na(z$pvalue))
  summary$DEG_total[i] <- nrow(sig)
  summary$higher_abnormal[i] <- sum(sig$log2FoldChange > 0)
  summary$lower_abnormal[i] <- sum(sig$log2FoldChange < 0)
}
summary$FDR_scope <- paste0("BH across gene tests in all ", sum(summary$eligible), " eligible broad populations")
wt(summary, "13_all_major_DEG_summary")
session("13")
print(summary[, c("unit", "eligible", "DEG_total", "higher_abnormal", "lower_abnormal")], row.names=FALSE)
