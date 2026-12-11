# Extract established marker/regulator evidence without refitting or changing FDR families.
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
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
suppressPackageStartupMessages(library(Matrix))
panel<-read.csv(file.path(ROOT,'data/reference/stromal_decidualization/known_marker_evidence.csv'))
pb<-readRDS(file.path(ROOT,'results/objects/08_pseudobulk.rds'))
det<-readRDS(file.path(ROOT,'results/objects/08_counts_detection.rds'))
de<-read.csv(file.path(ROOT,'results/tables/09_DESeq2_abnormal_vs_normal.csv'))
units<-c('Stromal',paste0('S',0:7));pats<-c('Normal_1','Normal_2','Normal_3','Abnormal_1','Abnormal_2')
labels<-setNames(c('Normal 1','Normal 2','Normal 3','Abnormal 1','Abnormal 2'),pats)
wt<-function(x,n)write.csv(x,file.path(HERE,'tables',paste0(n,'.csv')),row.names=FALSE)
out<-list();av<-list()
for(u in units){
 stopifnot(identical(colnames(pb[[u]]$counts),pats),identical(rownames(pb[[u]]$metadata),pats),all(pb[[u]]$metadata$n_cells>=20))
 norm<-read.csv(file.path(ROOT,'results/tables',paste0('09_normalized_counts_',u,'.csv')),check.names=FALSE);rownames(norm)<-norm$gene
 clusters<-if(u=='Stromal')paste0('S',0:8)else u
 for(g in panel$gene){
  measured<-g %in% rownames(pb[[u]]$counts);filtered<-g %in% norm$gene
  dr<-de[de$unit==u & de$gene==g,]
  av[[paste(u,g)]]<-data.frame(unit=u,gene=g,in_count_matrix=measured,in_normalized_counts=filtered,has_DE_row=nrow(dr)==1,finite_FDR=if(nrow(dr)==1)is.finite(dr$FDR_family)else FALSE)
  for(p in pats){
   n<-pb[[u]]$metadata[p,'n_cells']
   raw<-if(measured)pb[[u]]$counts[g,p]else NA_real_
   pos<-if(measured)sum(det$detection[g,paste0(clusters,'X',p)])else NA_real_
   nc<-if(filtered)norm[g,p]else NA_real_
   out[[paste(u,g,p)]]<-data.frame(unit=u,gene=g,patient=p,display_patient=labels[p],flora_group=pb[[u]]$metadata[p,'flora_group'],pooled_library=pb[[u]]$metadata[p,'pooled_library'],n_cells=n,raw_count=raw,normalized_count=nc,log2_normalized_plus1=log2(nc+1),detected_cells=pos,percent_detected=100*pos/n)
  }
 }
}
a<-do.call(rbind,av);pv<-do.call(rbind,out)
allrows<-merge(a,de[de$unit %in% units & de$gene %in% panel$gene,],by=c('unit','gene'),all.x=TRUE,sort=FALSE)
allrows<-merge(allrows,panel,by='gene',all.x=TRUE,sort=FALSE)
allrows$DEG_original<-with(allrows,!is.na(FDR_family)&FDR_family<.1&abs(log2FoldChange)>=.6)
allrows<-allrows[order(match(allrows$unit,units),match(allrows$gene,panel$gene)),]
stopifnot(nrow(allrows)==length(units)*nrow(panel),nrow(pv)==length(units)*nrow(panel)*5,all(pv$percent_detected>=0 & pv$percent_detected<=100,na.rm=TRUE))
wt(allrows,'known_markers_DESeq2');wt(pv,'known_markers_patient');wt(a,'known_markers_availability')
saveRDS(list(evidence=panel,DESeq2=allrows,patient=pv,availability=a),file.path(HERE,'objects/known_markers.rds'))
capture.output(sessionInfo(),file=file.path(HERE,'logs/sessionInfo_known_markers_R.txt'))
print(allrows[allrows$unit %in% c('Stromal','S0'),c('unit','gene','log2FoldChange','CI95_lower','CI95_upper','FDR_family','DEG_original')],row.names=FALSE)
message('Known marker extraction complete; original fits and FDR retained.')
