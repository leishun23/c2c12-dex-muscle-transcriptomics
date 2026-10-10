# Executed paired human non-GC disuse extension, GSE14901.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)>=1)
root<-normalizePath(args[1],winslash='/',mustWork=TRUE)
.libPaths(c(file.path(root,'.Rlibrary'),.libPaths()))
suppressPackageStartupMessages({library(limma);library(jsonlite)})
lockfile<-file.path(root,'config/EXTERNAL_ANALYSIS_LOCK.json')
stopifnot(file.exists(lockfile));lock<-fromJSON(lockfile,simplifyVector=FALSE)
if(lock$modules_hash=='TO_BE_BOUND_AFTER_OFFICIAL_ID_NORMALIZATION_BEFORE_EXECUTION')stop('Module hash not bound in external lock')
inp<-file.path(root,'data/public/external');out<-file.path(root,'results/external/GSE14901');dir.create(out,recursive=TRUE,showWarnings=FALSE)
dat<-read.csv(gzfile(file.path(inp,'GSE14901_MAS5_primary.csv.gz')),check.names=FALSE)
probe<-dat[[1]];E<-as.matrix(dat[,-1]);storage.mode(E)<-'double';rownames(E)<-probe
meta<-read.csv(file.path(inp,'GSE14901_sample_manifest.csv'),check.names=FALSE)
meta$included_primary<-tolower(as.character(meta$included_primary))=='true'
meta<-meta[meta$included_primary,];meta$group<-factor(meta$group,levels=c('Reference','Impaired'));meta$subject_id<-factor(meta$subject_id)
stopifnot(nrow(meta)==48,length(unique(meta$subject_id))==24,all(table(meta$subject_id,meta$group)==1),all(meta$sample_id %in% colnames(E)),all(is.finite(E)),all(E>0))
E<-log2(pmax(E[,meta$sample_id],1))
ann<-read.csv(gzfile(file.path(inp,'GPL570_annotation.csv.gz')),check.names=FALSE,stringsAsFactors=FALSE)
symbols<-ann[['Gene symbol']][match(probe,ann$ID)]
valid<-!is.na(symbols)&nzchar(trimws(symbols))&!grepl('///|;| / ',symbols)
symbols<-trimws(symbols);means<-rowMeans(E)
ord<-order(-means,probe);sel<-ord[valid[ord]&!duplicated(symbols[ord])]
selection<-data.frame(probe_id=probe,symbol=symbols,mean_log2_MAS5=means,status=ifelse(!valid,'UNMAPPED_OR_MULTI_GENE',ifelse(seq_along(probe)%in%sel,'SELECTED_MAX_MEAN','DUPLICATE_SYMBOL_NOT_SELECTED')))
write.csv(selection,file.path(out,'probe_selection_audit.csv'),row.names=FALSE)
E<-E[sel,,drop=FALSE];rownames(E)<-symbols[sel]
design<-model.matrix(~subject_id+group,data=meta);stopifnot(qr(design)$rank==25)
ciindex<-match('groupImpaired',colnames(design))
fit<-eBayes(lmFit(E,design),trend=TRUE,robust=FALSE)
se<-fit$stdev.unscaled[,ciindex]*sqrt(fit$s2.post);critical<-qt(.975,df=fit$df.total);beta<-fit$coefficients[,ciindex];p<-fit$p.value[,ciindex]
res<-data.frame(gene_id=rownames(E),symbol=rownames(E),log2FC=beta,SE=se,CI_low=beta-critical*se,CI_high=beta+critical*se,statistic=fit$t[,ciindex],PValue=p,FDR=p.adjust(p,'BH'),mean_log2_MAS5=rowMeans(E),status='TESTED',method='paired_subject_fixed_effect_limma_trend',contrast='Impaired_minus_Reference',row.names=NULL)
gzwrite<-function(x,p){con<-gzfile(p,'wt');on.exit(close(con));write.csv(x,con,row.names=FALSE,na='')}
gzwrite(res,file.path(out,'all_genes_effects.csv.gz'));gzwrite(data.frame(gene_id=rownames(E),E,check.names=FALSE),file.path(out,'log2_MAS5_selected_genes.csv.gz'))
write.csv(meta,file.path(out,'sample_manifest.csv'),row.names=FALSE)
g<-strsplit(readLines(file.path(root,'config/modules_human_symbols.gmt')),'\t',fixed=TRUE);sets<-lapply(g,function(x)unique(x[-c(1,2)]));names(sets)<-vapply(g,`[`,'',1)
index<-lapply(sets,function(s)which(rownames(E)%in%s))
cov<-data.frame(cohort='GSE14901',module=names(sets),frozen_size=lengths(sets),mapped_size=lengths(index),coverage=lengths(index)/lengths(sets))
cov$evaluable<-cov$mapped_size>=10&cov$coverage>=.5&cov$frozen_size<=500
write.csv(cov,file.path(out,'module_coverage.csv'),row.names=FALSE)
cam<-camera(E,index=index[cov$evaluable],design=design,contrast=ciindex,inter.gene.cor=.01,sort=FALSE)
cam<-data.frame(cohort='GSE14901',module=rownames(cam),cam,row.names=NULL);cam$FDR_family9<-p.adjust(cam$PValue,'BH',n=9)
write.csv(cam,file.path(out,'camera.csv'),row.names=FALSE)
set.seed(20260921L)
rot<-mroast(E,index=index[cov$evaluable],design=design,contrast=ciindex,nrot=9999L,sort='none',trend=TRUE)
rot<-data.frame(cohort='GSE14901',module=rownames(rot),rot,row.names=NULL);rot$FDR_family9<-p.adjust(rot$PValue,'BH',n=9)
write.csv(rot,file.path(out,'mroast.csv'),row.names=FALSE)
ranks<-apply(E,2,function(x)(rank(x,ties.method='average')-.5)/length(x));rownames(ranks)<-rownames(E)
effect<-function(z,m){dd<-data.frame(y=z,subject=factor(m$subject_id),group=m$group);f<-lm(y~subject+group,data=dd);co<-summary(f)$coefficients['groupImpaired',];ci<-confint(f,'groupImpaired');data.frame(beta=co[1],SE=co[2],CI_low=ci[1],CI_high=ci[2],statistic=co[3],PValue=co[4],N=nobs(f),N_subjects=length(unique(m$subject_id)),df=df.residual(f),row.names=NULL)}
allscores<-list();alleffects<-list();sub<-list();interactions<-list()
for(i in which(cov$evaluable)){
 nm<-names(sets)[i];ids<-intersect(sets[[i]],rownames(ranks));s<-colMeans(ranks[ids,,drop=FALSE]);z<-as.numeric(scale(s))
 if(!all(is.finite(z)))next
 allscores[[nm]]<-data.frame(cohort='GSE14901',module=nm,sample_id=meta$sample_id,count_column=meta$count_column,subject_id=meta$subject_id,sex=meta$sex,group=ifelse(meta$group=='Impaired','14d','Reference'),raw_rank_score=s,z_score=z)
 ef<-effect(z,meta);ef$cohort<-'GSE14901';ef$module<-nm;ef$model<-'paired_subject';alleffects[[nm]]<-ef
 if('ATP2A2'%in%ids&&length(ids)-1>=10&&(length(ids)-1)/(length(sets[[i]])-1)>=.5){z2<-as.numeric(scale(colMeans(ranks[setdiff(ids,'ATP2A2'),,drop=FALSE])));ee<-effect(z2,meta);ee$cohort<-'GSE14901';ee$module<-nm;ee$model<-'leave_ATP2A2_out';alleffects[[paste0(nm,'_LTO')]]<-ee}
 for(sx in c('Female','Male')){j<-which(meta$sex==sx);e<-effect(z[j],meta[j,]);e$cohort<-'GSE14901';e$module<-nm;e$sex<-sx;sub[[paste(nm,sx)]]<-e}
 d<-data.frame(subject=meta$subject_id,sex=meta$sex,group=meta$group,z=z);pre<-d[d$group=='Reference',];post<-d[d$group=='Impaired',];di<-post$z-pre$z[match(post$subject,pre$subject)];ff<-lm(di~sex,data=post);co<-summary(ff)$coefficients['sexMale',];ci<-confint(ff,'sexMale');interactions[[nm]]<-data.frame(cohort='GSE14901',module=nm,beta_Male_minus_Female=co[1],SE=co[2],CI_low=ci[1],CI_high=ci[2],PValue=co[4],N_subjects=24)
}
sc<-do.call(rbind,allscores);eff<-do.call(rbind,alleffects);eff$FDR_family9<-NA_real_;i<-eff$model=='paired_subject';eff$FDR_family9[i]<-p.adjust(eff$PValue[i],'BH',n=9)
sx<-do.call(rbind,sub);sx$FDR_family18<-p.adjust(sx$PValue,'BH',n=18);it<-do.call(rbind,interactions);it$FDR_family9<-p.adjust(it$PValue,'BH',n=9)
write.csv(sc,file.path(out,'module_sample_scores.csv'),row.names=FALSE);write.csv(eff,file.path(out,'module_score_effects.csv'),row.names=FALSE);write.csv(sx,file.path(out,'sex_subgroup_effects.csv'),row.names=FALSE);write.csv(it,file.path(out,'sex_interactions.csv'),row.names=FALSE)
pc<-prcomp(t(E),center=TRUE,scale.=FALSE);write.csv(data.frame(sample_id=meta$sample_id,subject_id=meta$subject_id,group=meta$group,pc$x[,1:3]),file.path(out,'PCA_scores.csv'),row.names=FALSE);write.csv(cor(E),file.path(out,'sample_correlations.csv'))
qc<-list(cohort='GSE14901',n_subjects=24,n_arrays=48,group_counts=as.list(table(meta$group)),probes_input=length(probe),genes_tested=nrow(E),design_rank=qr(design)$rank,residual_df=nrow(design)-ncol(design),differential_genes_fdr05=sum(res$FDR<.05),modules_evaluable=sum(cov$evaluable),module_genes_changed_after_lock=FALSE,normalization='deposited MAS5 log2 floor1, no quantile renormalization',primary_seed=20260921,nrot=9999,sex_subgroups='12 female and 12 male unique pairs; exploratory effects and interaction family reported',limitation='No raw CEL reprocessing; all time-varying confounding and processing batch remain unknown; paired design does not create randomized immobilization exposure')
write_json(qc,file.path(out,'analysis_qc.json'),pretty=TRUE,auto_unbox=TRUE);capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
cat('EXTERNAL_GSE14901_COMPLETE\n')
