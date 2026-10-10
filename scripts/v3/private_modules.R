# Shared fixed human-module coordinates, fitted only within private six-sample RNA data.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1)
root<-normalizePath(args[1],mustWork=TRUE);.libPaths(c(file.path(root,'.Rlibrary'),.libPaths()))
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages({library(edgeR);library(limma);library(jsonlite)})
lockpath<-file.path(root,'config/PUBLIC_ANALYSIS_LOCK.json');stopifnot(file.exists(lockpath))
lock<-fromJSON(lockpath,simplifyVector=FALSE)
private<-file.path(root,'results/private');out<-file.path(private,'modules');dir.create(out,showWarnings=FALSE)
S<-c('V1','V2','V3','DEX1','DEX2','DEX3');d<-read.csv(file.path(root,'data/private/counts_fractional_control_dex_6samples_all_genes.csv'),check.names=FALSE)
f<-as.matrix(d[,S]);storage.mode(f)<-'double';rownames(f)<-d$gene_id
reg<-read.csv(gzfile(file.path(private,'all_genes_effects.csv.gz')))
keep<-reg$passed_primary_filter[match(d$gene_id,reg$gene_id)];stopifnot(!anyNA(keep))
meta<-data.frame(sample_id=S,count_column=S,group=factor(c(rep('Control',3),rep('DEX',3)),levels=c('Control','DEX')))
design<-model.matrix(~group,meta);stopifnot(qr(design)$rank==2)
y<-DGEList(f[keep,,drop=FALSE],group=meta$group);y<-calcNormFactors(y,method='TMM')
v<-voom(y,design,plot=FALSE)
map<-read.csv(file.path(root,'data/annotation/mouse_human_one_to_one.csv'))
stopifnot(!anyDuplicated(map$mouse_ensembl),!anyDuplicated(map$human_ensembl))
sym<-map$human_symbol[match(rownames(v$E),map$mouse_ensembl)]
gmt<-strsplit(readLines(file.path(root,'config/modules_human_symbols.gmt')),'\t',fixed=TRUE)
sets<-lapply(gmt,function(x)unique(x[-c(1,2)]));names(sets)<-vapply(gmt,`[`,'',1)
ord<-order(-rowMeans(v$E),rownames(v$E));chosen<-ord[!is.na(sym[ord])&nzchar(sym[ord])&!duplicated(sym[ord])]
symbolE<-v$E[chosen,,drop=FALSE];rownames(symbolE)<-sym[chosen]
write.csv(data.frame(gene_id=rownames(v$E)[chosen],symbol=sym[chosen],mean_logCPM=rowMeans(v$E)[chosen]),file.path(out,'module_symbol_rows_selected.csv'),row.names=FALSE)
con<-gzfile(file.path(out,'voom_logCPM.csv.gz'),'wt');write.csv(data.frame(gene_id=rownames(v$E),symbol=sym,v$E,check.names=FALSE),con,row.names=FALSE,na='');close(con)
index<-lapply(sets,function(s)which(sym %in% s & seq_along(sym) %in% chosen))
cov<-data.frame(cohort='PRIVATE_DEX',module=names(sets),frozen_size=lengths(sets),mapped_size=lengths(index),coverage=lengths(index)/lengths(sets))
cov$evaluable<-cov$mapped_size>=10 & cov$coverage>=.5 & cov$frozen_size<=500
cov$status<-ifelse(cov$evaluable,'EVALUABLE','NOT_EVALUABLE')
write.csv(cov,file.path(out,'module_coverage.csv'),row.names=FALSE)
eligible<-index[cov$evaluable]
if(length(eligible)){
 cam<-camera(v,index=eligible,design=design,contrast=2,inter.gene.cor=.01,sort=FALSE)
 cam<-data.frame(cohort='PRIVATE_DEX',module=rownames(cam),cam,row.names=NULL)
 write.csv(cam,file.path(out,'camera.csv'),row.names=FALSE)
 set.seed(20260926)
 rot<-mroast(v,index=eligible,design=design,contrast=2,nrot=9999,sort='none')
 rot<-data.frame(cohort='PRIVATE_DEX',module=rownames(rot),rot,row.names=NULL)
 write.csv(rot,file.path(out,'mroast.csv'),row.names=FALSE)
}
ranks<-apply(symbolE,2,function(x)(rank(x,ties.method='average')-.5)/length(x));rownames(ranks)<-rownames(symbolE)
fit_score<-function(y){dd<-data.frame(y=y,group=meta$group);m<-lm(y~group,dd);co<-summary(m)$coefficients;ci<-confint(m,'groupDEX');data.frame(beta=co[2,1],SE=co[2,2],CI_low=ci[1],CI_high=ci[2],statistic=co[2,3],PValue=co[2,4],N=nobs(m),df=m$df.residual)}
scs<-list();effs<-list();lto<-list()
for(j in seq_along(sets)){
 nm<-names(sets)[j];idx<-intersect(sets[[j]],rownames(ranks))
 if(!cov$evaluable[j]){lto[[nm]]<-data.frame(module=nm,status='PARENT_MODULE_NOT_EVALUABLE',n_remaining=sum(idx!='ATP2A2'));next}
 sc<-colMeans(ranks[idx,,drop=FALSE]);z<-as.numeric(scale(sc));stopifnot(all(is.finite(z)))
 scs[[nm]]<-data.frame(cohort='PRIVATE_DEX',module=nm,sample_id=S,count_column=S,group=meta$group,age=NA_real_,raw_rank_score=sc,z_score=z)
 ef<-fit_score(z);ef$cohort<-'PRIVATE_DEX';ef$module<-nm;ef$model<-'group';effs[[nm]]<-ef
 if('ATP2A2' %in% sets[[j]]){
  ix<-setdiff(idx,'ATP2A2')
  if(length(ix)>=10){sc2<-colMeans(ranks[ix,,drop=FALSE]);ef2<-fit_score(as.numeric(scale(sc2)));ef2$cohort<-'PRIVATE_DEX';ef2$module<-nm;ef2$model<-'leave_ATP2A2_out';effs[[paste0(nm,'_LTO')]]<-ef2;lto[[nm]]<-data.frame(module=nm,status='COMPLETED',n_remaining=length(ix))}
  else lto[[nm]]<-data.frame(module=nm,status='NOT_EVALUABLE_LT10_AFTER_TARGET_REMOVAL',n_remaining=length(ix))
 }else lto[[nm]]<-data.frame(module=nm,status='TARGET_NOT_IN_FROZEN_SET',n_remaining=length(idx))
}
write.csv(do.call(rbind,scs),file.path(out,'module_sample_scores.csv'),row.names=FALSE)
write.csv(do.call(rbind,effs),file.path(out,'module_score_effects.csv'),row.names=FALSE)
write.csv(do.call(rbind,lto),file.path(out,'module_leave_target_out_status.csv'),row.names=FALSE)
write_json(list(completed_utc=format(Sys.time(),tz='UTC'),cohort='PRIVATE_DEX',n=6,df=4,coverage_denominator='full_official_human_module',n_retained=nrow(v$E),n_unique_one_to_one_symbols=nrow(symbolE),evaluable_modules=names(eligible),camera_inter_gene_cor=.01,mroast_seed=20260926,mroast_rotations=9999,FDR='Local package FDR columns descriptive; root applies prespecified BH n=54 on raw P',length_offset='NOT_AVAILABLE_BRANCH_C',rank_universe='All uniquely mapped one-to-one expressed human symbols from retained mouse genes'),file.path(root,'audit/private_module_execution.json'),pretty=TRUE,auto_unbox=TRUE)
cat('PRIVATE_MODULES_COMPLETE\n')
