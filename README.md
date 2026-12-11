# Endometrial microbiota and RNA-seq in recurrent implantation failure

R scripts used for the study's analyses and numerical summaries.

- Bulk RNA-seq: [GSE356441](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE356441), 43 samples.
- Single-cell RNA-seq: [GSE358437](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358437), five analysed samples (Normal_1–3 and Abnormal_1–2) from eight deposited samples.

`bulkRNA-seq/R/` and `scRNA-seq/R/` contain the main analyses in numbered order. Run the numbered scripts from each assay directory. `00_common.R` is sourced by other scripts. Single-cell stages 12–14 cover the epithelial and stromal follow-up analyses. These write to `scRNA-seq/results/follow_up/` and read stromal reference tables from `scRNA-seq/data/reference/stromal_decidualization/`.

The scripts were used with R 4.4.3 (Bioconductor 3.20). To execute them, arrange the GEO count files and provide the study configuration, reviewed single-cell annotations and reference tables at the paths used in the scripts. Those inputs and reference tables are not bundled in this source-code archive.
