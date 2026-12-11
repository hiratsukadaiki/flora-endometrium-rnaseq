# Frozen patient-level inputs; no new clustering or selection of patients.
script<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
ROOT <- dirname(dirname(normalizePath(script)))
HERE <- file.path(ROOT, "results", "follow_up", "stromal_decidualization")
dir.create(HERE, recursive = TRUE, showWarnings = FALSE)
for (directory in c("tables", "objects", "logs")) {
  dir.create(file.path(HERE, directory), showWarnings = FALSE)
}
extra_library <- Sys.getenv("FLORA_R_LIBRARY")
if (nzchar(extra_library)) {
  .libPaths(c(normalizePath(extra_library, mustWork = TRUE), .libPaths()))
} else if (dir.exists(file.path(ROOT, "renv/library")) && requireNamespace("renv", quietly = TRUE)) {
  renv::load(project = ROOT)
}
suppressPackageStartupMessages({library(Matrix);library(fgsea);library(AnnotationDbi);library(org.Hs.eg.db)})
wt<-function(x,n)write.csv(x,file.path(HERE,"tables",paste0(n,".csv")),row.names=FALSE)
pb<-readRDS(file.path(ROOT,"results/objects/08_pseudobulk.rds"))
det<-readRDS(file.path(ROOT,"results/objects/08_counts_detection.rds"))
units<-c("Stromal",paste0("S",0:7));pats<-colnames(pb$Stromal$counts)
stopifnot(identical(pats,c("Normal_1","Normal_2","Normal_3","Abnormal_1","Abnormal_2")))
stopifnot(all(sapply(units,function(u)identical(colnames(pb[[u]]$counts),pats) && identical(rownames(pb[[u]]$metadata),pats))))
labels<-setNames(c("Normal 1","Normal 2","Normal 3","Abnormal 1","Abnormal 2"),pats)
md<-pb$Stromal$metadata;md$flora_group<-factor(md$flora_group,levels=c("normal","abnormal"));md$pooled_library<-factor(md$pooled_library)
stopifnot(all(sapply(units,function(u)all(pb[[u]]$metadata$n_cells>=20))))
stopifnot(all(Reduce(`+`,lapply(paste0("S",0:8),function(u)pb[[u]]$counts))==pb$Stromal$counts))
co<-read.csv(file.path(ROOT,"results/tables/08_composition_patient.csv"))
co<-co[co$parent %in% c("Stromal","stroma"),];co$display_patient<-labels[co$patient];wt(co,"composition_patient")
cs<-read.csv(file.path(ROOT,"results/tables/08_composition_group_summary.csv"))
wt(cs[cs$parent %in% c("Stromal","stroma"),],"composition_existing_tests")
# Patient-level ratios, without pseudocounts or selecting a normal range from these samples.
ratio_values<-list();ratio_tests<-list();fits<-list()
for(u in c("Stromal","S0"))for(num in c("PLA2G2A","SCARA5")){
 ct<-pb[[u]]$counts;stopifnot(all(ct[c(num,"DIO2"),]>0))
 z<-md;z$n_cells<-pb[[u]]$metadata$n_cells;z$value<-log2(ct[num,]/ct["DIO2",]);z$display_patient<-labels[pats]
 z$unit<-u;z$ratio<-paste0(num,"/DIO2")
 ratio_values[[paste(u,num)]]<-z
 fit<-lm(value~pooled_library+flora_group,data=z);mm<-model.matrix(fit)
 stopifnot(qr(mm)$rank==ncol(mm),df.residual(fit)==2)
 row<-coef(summary(fit))["flora_groupabnormal",];ci<-confint(fit,"flora_groupabnormal")
 ratio_tests[[paste(u,num)]]<-data.frame(unit=u,ratio=z$ratio[1],difference_log2_abnormal_minus_normal=row[1],SE=row[2],CI95_lower=ci[1],CI95_upper=ci[2],pvalue=row[4],residual_df=df.residual(fit),normal_mean=mean(z$value[z$flora_group=="normal"]),abnormal_mean=mean(z$value[z$flora_group=="abnormal"]))
 fits[[paste(u,num)]]<-fit
}
rt<-do.call(rbind,ratio_tests);rt$FDR_four_ratios<-p.adjust(rt$pvalue,"BH")
wt(rt,"ratio_tests");wt(do.call(rbind,ratio_values),"ratio_patient_values")
saveRDS(fits,file.path(HERE,"objects/ratio_models.rds"))
# Reuse the original all-transcriptome results and their original multiplicity family.
de<-read.csv(file.path(ROOT,"results/tables/09_DESeq2_abnormal_vs_normal.csv"))
de<-de[de$unit %in% units,]
pan<-read.csv(file.path(ROOT,"data/reference/stromal_decidualization/marker_panels.csv"));genes<-unique(pan$gene)
wt(de[de$gene %in% genes,],"marker_DESeq2_existing_FDR")
pv<-list();availability<-list()
for(u in units){
 norm<-read.csv(file.path(ROOT,"results/tables",paste0("09_normalized_counts_",u,".csv")),check.names=FALSE);rownames(norm)<-norm$gene
 clusters<-if(u=="Stromal")paste0("S",0:8)else u
 for(gene in genes){
  available<-gene %in% rownames(pb[[u]]$counts);tested<-gene %in% norm$gene
  availability[[paste(u,gene)]]<-data.frame(unit=u,gene=gene,in_count_matrix=available,passed_expression_filter=tested)
  if(!available)next
  for(p in pats){
   den<-pb[[u]]$metadata$n_cells[match(p,pats)]
   npositive<-sum(det$detection[gene,paste0(clusters,"X",p)])
   nc<-if(tested)norm[gene,p]else NA_real_
   pv[[paste(u,gene,p)]]<-data.frame(unit=u,gene=gene,patient=p,display_patient=labels[p],flora_group=as.character(md[p,"flora_group"]),pooled_library=as.character(md[p,"pooled_library"]),n_cells=den,raw_count=pb[[u]]$counts[gene,p],normalized_count=nc,log2_normalized_plus1=log2(nc+1),detected_cells=npositive,percent_detected=100*npositive/den)
  }
 }
}
wt(do.call(rbind,pv),"marker_patient_expression");wt(do.call(rbind,availability),"marker_availability")
# Complete external signatures: resolve historical aliases only when unambiguous.
sig<-read.csv(file.path(ROOT,"data/reference/stromal_decidualization/published_signatures.csv"));universe<-rownames(pb$Stromal$counts)
alias_keys<-keys(org.Hs.eg.db,keytype="ALIAS")
missing<-setdiff(unique(sig$gene),universe);valid<-intersect(missing,alias_keys)
am<-AnnotationDbi::select(org.Hs.eg.db,keys=valid,keytype="ALIAS",columns="SYMBOL")
resolve<-function(g){if(g %in% universe)return(g);x<-unique(am$SYMBOL[am$ALIAS==g & !is.na(am$SYMBOL) & am$SYMBOL %in% universe]);if(length(x)==1)x else NA_character_}
sig$measured_gene<-vapply(sig$gene,resolve,character(1))
sig$mapping_status<-ifelse(is.na(sig$measured_gene),"not_measured_or_ambiguous",ifelse(sig$gene==sig$measured_gene,"exact","unique_alias"))
wt(sig,"signature_mapping_audit")
paths<-lapply(split(sig$measured_gene,sig$pathway),function(z)unique(z[!is.na(z)]))
wt(data.frame(pathway=names(paths),published_size=sapply(names(paths),function(k)sum(sig$pathway==k)),measured_size=lengths(paths)),"signature_coverage")
gsea<-list();coverage<-list();ranklist<-list()
for(u in units){
 a<-de[de$unit==u & is.finite(de$stat)&is.finite(de$pvalue),];stopifnot(!anyDuplicated(a$gene))
 ranks<-sort(setNames(a$stat,a$gene),decreasing=TRUE);ranklist[[u]]<-a[,c("unit","gene","stat")]
 coverage[[u]]<-data.frame(unit=u,pathway=names(paths),ranked_overlap=sapply(paths,function(z)sum(z %in% names(ranks))))
 message("External decidualization GSEA: ",u);set.seed(1234)
 g<-as.data.frame(fgseaMultilevel(paths,ranks,minSize=10,maxSize=Inf,eps=0,nPermSimple=10000,BPPARAM=BiocParallel::SerialParam(RNGseed=1234)))
 stopifnot(nrow(g)==4)
 g$leadingEdge<-vapply(g$leadingEdge,paste,character(1),collapse=";");g$unit<-u
 g$signature_direction<-ifelse(grepl("_UP$",g$pathway),"UP","DOWN")
 gsea[[u]]<-g
}
gs<-do.call(rbind,gsea);gs$FDR_36_tests<-p.adjust(gs$pval,"BH");stopifnot(nrow(gs)==36)
wt(gs,"external_signature_GSEA");wt(do.call(rbind,coverage),"GSEA_coverage");wt(do.call(rbind,ranklist),"GSEA_ranks")
# Context: frozen IFN / cell-cycle pathway results (not new tests).
oldg<-read.csv(file.path(ROOT,"results/tables/10_GSEA_abnormal_vs_normal.csv"))
context<-oldg[oldg$unit %in% units & oldg$pathway %in% paste0("HALLMARK_",c("INTERFERON_ALPHA_RESPONSE","INTERFERON_GAMMA_RESPONSE","TNFA_SIGNALING_VIA_NFKB","E2F_TARGETS","G2M_CHECKPOINT")),]
wt(context,"context_existing_GSEA")
# Audit IFN/cycle overlap to avoid mistaking inflammatory enrichment for a maturation clock.
map<-read.csv(file.path(ROOT,"data/reference/gene_id_mapping.csv"),colClasses="character")
h<-read.delim(gzfile(file.path(ROOT,"data/reference/MSigDB_2026.1_Hallmark_TERM2GENE.tsv.gz")),colClasses="character")
categories<-list(IFN_union=c("HALLMARK_INTERFERON_ALPHA_RESPONSE","HALLMARK_INTERFERON_GAMMA_RESPONSE"),Cycle_union=c("HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT"))
ov<-list()
for(i in seq_len(nrow(gs)))for(k in names(categories)){
 ids<-unique(h$gene[h$term %in% categories[[k]]]);syms<-unique(map$gene[map$entrez_id %in% ids]);le<-strsplit(gs$leadingEdge[i],";",fixed=TRUE)[[1]]
 shared<-intersect(le,syms)
 ov[[paste(i,k)]]<-data.frame(unit=gs$unit[i],pathway=gs$pathway[i],context=k,leading_edge_size=length(le),overlap_count=length(shared),overlap_genes=paste(shared,collapse=";"))
}
wt(do.call(rbind,ov),"leading_edge_context_overlap")
capture.output(sessionInfo(),file=file.path(HERE,"logs/sessionInfo_R.txt"))
message("Analysis complete")
