source("R/00_common.R")
hallmark <- read_tsv(file.path(out, "tables", "Hallmark_GSEA_display.tsv"))
hallmark <- hallmark[order(hallmark$p.adjust, -abs(hallmark$NES)), ]
write_tsv(hallmark, "Table2_Hallmark_GSEA.tsv")
session_log("04_tables")
