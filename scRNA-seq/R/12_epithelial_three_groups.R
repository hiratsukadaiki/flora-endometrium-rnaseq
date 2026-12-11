# Run: Rscript --vanilla R/12_epithelial_three_groups.R
# Uses the final raw-count pseudobulk objects; no reclustering or cell reassignment.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
ROOT <- dirname(dirname(normalizePath(script)))
HERE <- file.path(ROOT, "results", "follow_up", "epithelial_three_groups")
dir.create(HERE, recursive = TRUE, showWarnings = FALSE)
extra_library <- Sys.getenv("FLORA_R_LIBRARY")
if (nzchar(extra_library)) {
  .libPaths(c(normalizePath(extra_library, mustWork = TRUE), .libPaths()))
} else if (dir.exists(file.path(ROOT, "renv/library")) && requireNamespace("renv", quietly = TRUE)) {
  renv::load(project = ROOT)
}
suppressPackageStartupMessages({library(DESeq2); library(fgsea)})
for (d in c("tables", "objects", "logs")) dir.create(file.path(HERE,d),showWarnings=FALSE)
wt <- function(x,n) write.csv(x,file.path(HERE,"tables",paste0(n,".csv")),row.names=FALSE)
set.seed(1234)
pb <- readRDS(file.path(ROOT,"results/objects/08_pseudobulk.rds"))
defs <- list(Luminal=c("E2","E4","E5","E6"), Glandular=c("E0","E1","E3","E9"), Other=c("E7","E8","E10"))
stopifnot(setequal(unlist(defs),paste0("E",0:10)), !anyDuplicated(unlist(defs)))
wt(data.frame(group=rep(names(defs),lengths(defs)),cluster=unlist(defs)),"cluster_mapping")
pats <- colnames(pb$E0$counts)
labels <- setNames(c("Normal 1","Normal 2","Normal 3","Abnormal 1","Abnormal 2"),pats)
pooled <- lapply(defs,function(v) Reduce(`+`,lapply(v,function(k) pb[[k]]$counts)))
stopifnot(identical(unname(Reduce(`+`,pooled)),unname(pb$Epithelial$counts)))
meta <- pb$E0$metadata
meta$flora_group <- factor(meta$flora_group,levels=c("abnormal","normal"))
meta$pooled_library <- factor(meta$pooled_library)
cell_counts <- sapply(defs,function(v) Reduce(`+`,lapply(v,function(k) pb[[k]]$metadata$n_cells)))
stopifnot(all(rowSums(cell_counts)==pb$Epithelial$metadata$n_cells))
composition <- do.call(rbind,lapply(names(defs),function(u) data.frame(patient=pats,display_patient=labels[pats],group=u,flora_group=meta$flora_group,n_cells=cell_counts[,u],percent_epithelial=100*cell_counts[,u]/rowSums(cell_counts))))
wt(composition,"composition_patient")
cs <- do.call(rbind,lapply(names(defs),function(u) {
 z<-composition[composition$group==u,]; v<-z$percent_epithelial; ab<-z$flora_group=="abnormal"
 delta<-mean(v[ab])-mean(v[!ab]); null<-apply(combn(5,2),2,function(j) mean(v[j])-mean(v[-j]))
 data.frame(group=u,normal_mean=mean(v[!ab]),abnormal_mean=mean(v[ab]),difference_pp=delta,pvalue=mean(abs(null)>=abs(delta)-1e-12))
}))
cs$FDR_three_composition_tests<-p.adjust(cs$pvalue,"BH");wt(cs,"composition_summary")
saveRDS(list(counts=pooled,metadata=meta,cell_counts=cell_counts),file.path(HERE,"objects/three_group_pseudobulk.rds"))
results_list <- list(); normalized <- list()
for(u in c("Luminal","Glandular")) {
 stopifnot(all(cell_counts[,u]>=20))
 ct<-pooled[[u]];ct<-ct[rowSums(ct>=10)>=2,,drop=FALSE];storage.mode(ct)<-"integer"
 design<-~pooled_library+flora_group; mm<-model.matrix(design,meta)
 stopifnot(qr(mm)$rank==ncol(mm),identical(rownames(meta),colnames(ct)))
 wt(data.frame(patient=pats,mm,check.names=FALSE),paste0("design_",u))
 message("DESeq2 ",u,": ",nrow(ct)," genes")
 dds<-DESeq(DESeqDataSetFromMatrix(ct,meta,design),quiet=TRUE)
 r<-as.data.frame(results(dds,contrast=c("flora_group","normal","abnormal"),alpha=0.1))
 r$log2FoldChange<--r$log2FoldChange;r$stat<--r$stat
 r$gene<-rownames(r);r$unit<-u
 r$CI95_lower<-r$log2FoldChange-1.96*r$lfcSE;r$CI95_upper<-r$log2FoldChange+1.96*r$lfcSE
 results_list[[u]]<-r
 norm<-counts(dds,normalized=TRUE); normalized[[u]]<-norm
 wt(data.frame(gene=rownames(norm),norm,check.names=FALSE),paste0("normalized_counts_",u))
 wt(data.frame(display_patient=labels[pats],n_cells=cell_counts[,u],size_factor=sizeFactors(dds),library_size=colSums(ct)),paste0("sample_QC_",u))
 saveRDS(dds,file.path(HERE,"objects",paste0("DESeq2_",u,".rds")))
}
d<-do.call(rbind,results_list)
# A new exploratory family, explicitly separate from the manuscript's 28 populations.
d$FDR_two_pools<-p.adjust(d$pvalue,"BH")
d$DEG<-!is.na(d$FDR_two_pools)&d$FDR_two_pools<0.1&abs(d$log2FoldChange)>=0.6
wt(d,"DESeq2_abnormal_vs_normal");wt(d[d$DEG,],"DEGs_abnormal_vs_normal")
old<-read.csv(file.path(ROOT,"results/tables/09_DESeq2_abnormal_vs_normal.csv"))
a<-d[d$unit=="Luminal",];b<-old[old$unit=="P_E_luminal",];j<-match(a$gene,b$gene)
stopifnot(!anyNA(j),max(abs(a$log2FoldChange-b$log2FoldChange[j]),na.rm=TRUE)<1e-6)
wt(data.frame(unit=c("Luminal","Glandular"),tested_genes=sapply(results_list,nrow),up=sapply(c("Luminal","Glandular"),function(u) sum(d$DEG & d$unit==u & d$log2FoldChange>0)),down=sapply(c("Luminal","Glandular"),function(u) sum(d$DEG & d$unit==u & d$log2FoldChange<0))),"DEG_summary")
# Direct test of differing flora-associated responses between the two compartments.
# Patient fixed effects preserve pairing. A compartment-by-GEM-well term adjusts
# for differences in technical batch effects between compartments.
cts<-cbind(pooled$Glandular,pooled$Luminal)
md<-rbind(meta,meta);md$patient<-factor(rep(pats,2),levels=pats)
md$compartment<-factor(rep(c("Glandular","Luminal"),each=5),levels=c("Glandular","Luminal"))
md$luminal_mid02<-as.integer(md$compartment=="Luminal" & grepl("MID02",md$pooled_library))
md$luminal_abnormal<-as.integer(md$compartment=="Luminal" & md$flora_group=="abnormal")
rownames(md)<-colnames(cts)<-paste(md$compartment,md$patient,sep="_")
design_int<-~patient+compartment+luminal_mid02+luminal_abnormal
mm<-model.matrix(design_int,md);stopifnot(qr(mm)$rank==ncol(mm),nrow(mm)-ncol(mm)==2)
wt(data.frame(sample=rownames(mm),mm,check.names=FALSE),"interaction_design")
# Require the same minimum expression criterion in each compartment.
keep<-rowSums(pooled$Glandular>=10)>=2 & rowSums(pooled$Luminal>=10)>=2
cts<-cts[keep,,drop=FALSE];storage.mode(cts)<-"integer"
dds<-DESeq(DESeqDataSetFromMatrix(cts,md,design_int),quiet=TRUE)
ir<-as.data.frame(results(dds,name="luminal_abnormal",alpha=0.1))
ir$gene<-rownames(ir);ir$unit<-"Interaction_Luminal_minus_Glandular"
ir$FDR_interaction<-p.adjust(ir$pvalue,"BH")
ir$significant<-!is.na(ir$FDR_interaction)&ir$FDR_interaction<0.1
wt(ir,"interaction_DESeq2");saveRDS(dds,file.path(HERE,"objects/DESeq2_interaction.rds"))
# GSEA: all Hallmark and Reactome sets, frozen MSigDB 2026.1.Hs, same rank method.
map<-read.csv(file.path(ROOT,"data/reference/gene_id_mapping.csv"),colClasses="character")
files<-c(Hallmark="MSigDB_2026.1_Hallmark_TERM2GENE.tsv.gz",Reactome="MSigDB_2026.1_Reactome_TERM2GENE.tsv.gz")
paths<-lapply(files,function(f){z<-read.delim(gzfile(file.path(ROOT,"data/reference",f)),colClasses="character");stopifnot(all(z$db_version=="2026.1.Hs"));lapply(split(z$gene,z$term),unique)})
gs<-list();ranks_out<-list();coverage<-list()
for(u in c("Luminal","Glandular",ir$unit[1])) {
 a<-if(u==ir$unit[1]) ir else d[d$unit==u,]
 a<-a[is.finite(a$stat)&is.finite(a$pvalue),];a$entrez_id<-map$entrez_id[match(a$gene,map$gene)]
 a<-a[!is.na(a$entrez_id)&nzchar(a$entrez_id),];a<-a[order(abs(a$stat),decreasing=TRUE),];a<-a[!duplicated(a$entrez_id),]
 # For within-compartment runs retain original normal/abnormal ranking, then flip NES.
 sgn<-if(u==ir$unit[1]) 1 else -1
 ranks<-sort(setNames(sgn*a$stat,a$entrez_id),decreasing=TRUE)
 ranks_out[[u]]<-a[,c("unit","gene","entrez_id","stat")]
 for(cl in names(paths)) {
  message("GSEA ",u," ",cl);set.seed(1234)
  g<-as.data.frame(fgseaMultilevel(paths[[cl]],ranks,minSize=10,maxSize=500,eps=0,nPermSimple=10000,BPPARAM=BiocParallel::SerialParam(RNGseed=1234)))
  g$leadingEdge_entrez<-vapply(g$leadingEdge,paste,character(1),collapse=";")
  g$leadingEdge<-vapply(g$leadingEdge,function(v) paste(a$gene[match(v,a$entrez_id)],collapse=";"),character(1))
  g$NES<-sgn*g$NES;g$ES<-sgn*g$ES;g$unit<-u;g$collection<-cl
  gs[[paste(u,cl)]]<-g
  coverage[[paste(u,cl)]]<-data.frame(unit=u,collection=cl,pathway=names(paths[[cl]]),set_size=lengths(paths[[cl]]),ranked_overlap=vapply(paths[[cl]],function(z)sum(z %in% names(ranks)),integer(1)))
 }
}
g<-do.call(rbind,gs);g$test_family<-ifelse(g$unit==ir$unit[1],"interaction","two_pools")
g$FDR_collection<-ave(g$pval,interaction(g$test_family,g$collection,drop=TRUE),FUN=function(z)p.adjust(z,"BH"))
wt(g,"GSEA_all_results");wt(g[!is.na(g$FDR_collection)&g$FDR_collection<0.05,],"GSEA_significant")
wt(do.call(rbind,ranks_out),"GSEA_ranked_genes");wt(do.call(rbind,coverage),"GSEA_gene_coverage")
capture.output(sessionInfo(),file=file.path(HERE,"logs/sessionInfo.txt"))
message("Analysis finished")
