# Frozen, within-cohort human RNA-seq analysis. No input/source directories are written.
# Usage: Rscript public_analyze.R RUN_ROOT SYMBOL_MAP_TSV MODULES_GMT [seed] [rotations]
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=3)
root <- normalizePath(args[1], winslash="/", mustWork=TRUE)
mapfile <- args[2]; gmtfile <- args[3]
seed <- if(length(args)>=4) as.integer(args[4]) else 20260921L
nrot <- if(length(args)>=5) as.integer(args[5]) else 9999L
.libPaths(c(file.path(root,".Rlibrary"), .libPaths()))
suppressPackageStartupMessages({library(edgeR);library(limma);library(jsonlite)})
lockpath <- file.path(root,"config/PUBLIC_ANALYSIS_LOCK.json")
if(!file.exists(lockpath)) stop("PUBLIC_ANALYSIS_LOCK missing: public results must not be exposed")
lock <- fromJSON(lockpath, simplifyVector=FALSE)
if(!file.exists(mapfile) || !file.exists(gmtfile)) stop("Frozen mapping/GMT required")
out <- file.path(root,"results/public");dir.create(out,recursive=TRUE,showWarnings=FALSE)
prep <- file.path(root,"data/public/prepared")
map <- read.delim(mapfile,check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(all(c("gene_id","symbol") %in% names(map)))
if(anyDuplicated(map$gene_id)) stop("Symbol mapping gene_id must be unique")
gmt <- strsplit(readLines(gmtfile),"\t",fixed=TRUE)
sets <- lapply(gmt,function(x) unique(x[-c(1,2)]));names(sets)<-vapply(gmt,`[`,"",1)
if(anyDuplicated(names(sets))) stop("Duplicate module names")
writegz <- function(x,path){con<-gzfile(path,"wt");on.exit(close(con));write.csv(x,con,row.names=FALSE,na="")}
score_effect <- function(y,meta,nonlinear=FALSE,exposure="group") {
 dd<-data.frame(y=y,age_c=meta$age-mean(meta$age),group=meta$group)
 if(exposure=="TUG") {dd$TUG_z<-as.numeric(scale(as.numeric(meta[["time up and go (s)"]])));form<-y~age_c+TUG_z;term<-"TUG_z"}
 else {form<-if(nonlinear) y~age_c+I(age_c^2)+group else y~age_c+group;term<-"groupImpaired"}
 fit<-lm(form,data=dd,na.action=na.omit);co<-summary(fit)$coefficients; ci<-confint(fit,parm=term,level=.95)
 data.frame(beta=co[term,1],SE=co[term,2],CI_low=ci[1],CI_high=ci[2],statistic=co[term,3],PValue=co[term,4],N=nobs(fit),df=fit$df.residual)
}
allscore<-list();allcam<-list();allrot<-list();allcoverage<-list();allqc<-list();allfun<-list()
for(cohort in c("HSS","JSS","SSS","PEREZ")) {
 cat("ANALYZE",cohort,format(Sys.time(),tz="UTC"),"\n")
 dest<-file.path(out,cohort);dir.create(dest,showWarnings=FALSE)
 raw<-read.csv(gzfile(file.path(prep,paste0(cohort,"_counts.csv.gz"))),check.names=FALSE,stringsAsFactors=FALSE)
 geneid<-raw[[1]];cts<-as.matrix(raw[,-1]);storage.mode(cts)<-"double";rownames(cts)<-geneid
 meta0<-read.csv(file.path(prep,paste0(cohort,"_sample_manifest.csv")),check.names=FALSE,stringsAsFactors=FALSE)
 eligible_flag<-tolower(as.character(meta0$primary_eligible)) %in% c("true","1")
 meta<-meta0[meta0$group %in% c("Reference","Impaired") & eligible_flag,,drop=FALSE]
 stopifnot(all(meta$count_column %in% colnames(cts)),!anyDuplicated(geneid),!anyNA(meta$age),all(is.finite(cts)),all(cts>=0),all(cts==floor(cts)))
 meta$group<-factor(meta$group,levels=c("Reference","Impaired"));meta$age_c<-meta$age-mean(meta$age)
 design<-model.matrix(~age_c+group,data=meta)
 stopifnot(qr(design)$rank==ncol(design),nrow(design)>ncol(design))
 cts<-cts[,meta$count_column,drop=FALSE]
 summary_row<-grepl("^__",geneid)
 write.csv(raw[summary_row,,drop=FALSE],file.path(dest,"removed_non_gene_rows.csv"),row.names=FALSE)
 dge<-DGEList(cts[!summary_row,,drop=FALSE]);keep<-filterByExpr(dge,design=design)
 dge<-dge[keep,,keep.lib.sizes=FALSE];dge<-calcNormFactors(dge,method="TMM")
 pdf(file.path(dest,"voom_mean_variance.pdf"));v<-voom(dge,design,plot=TRUE);dev.off()
 fit<-eBayes(lmFit(v,design),trend=FALSE,robust=FALSE)
 ciindex<-match("groupImpaired",colnames(design)); se<-fit$stdev.unscaled[,ciindex]*sqrt(fit$s2.post)
 logfc<-fit$coefficients[,ciindex];tt<-fit$t[,ciindex];pp<-fit$p.value[,ciindex]
 critical<-qt(.975,df=fit$df.total)
 sym<-if(cohort=="PEREZ") rownames(v$E) else map$symbol[match(rownames(v$E),map$gene_id)]
 res<-data.frame(gene_id=rownames(v$E),symbol=sym,log2FC=logfc,SE=se,CI_low=logfc-critical*se,CI_high=logfc+critical*se,
  statistic=tt,PValue=pp,FDR=p.adjust(pp,"BH"),mean_logCPM=rowMeans(v$E),status="TESTED",method="edgeR_TMM_voom_limma_moderated_t",contrast="Impaired_minus_Reference",row.names=NULL)
 allgenes<-data.frame(gene_id=geneid,symbol=if(cohort=="PEREZ") geneid else map$symbol[match(geneid,map$gene_id)],status=ifelse(summary_row,"HTSEQ_NON_GENE_SUMMARY","FILTER_LOW_EXPRESSION"))
 untested<-allgenes[!allgenes$gene_id %in% res$gene_id,,drop=FALSE]
 for(col in setdiff(names(res),names(untested))) untested[[col]]<-NA
 full<-rbind(res,untested[,names(res)]);full<-full[match(geneid,full$gene_id),]
 writegz(full,file.path(dest,"all_genes_effects.csv.gz"))
 writegz(data.frame(gene_id=rownames(v$E),symbol=sym,v$E,check.names=FALSE),file.path(dest,"voom_logCPM.csv.gz"))
 write.csv(meta,file.path(dest,"sample_manifest.csv"),row.names=FALSE)
 write.csv(data.frame(sample_id=meta$sample_id,count_column=meta$count_column,library_size=dge$samples$lib.size,TMM_norm_factor=dge$samples$norm.factors),file.path(dest,"normalization.csv"),row.names=FALSE)
 # Use one measured row per symbol, determined without disease association statistics.
 ord<-order(-rowMeans(v$E),rownames(v$E)); chosen<-ord[!is.na(sym[ord]) & nzchar(sym[ord]) & !duplicated(sym[ord])]
 symbolE<-v$E[chosen,,drop=FALSE];rownames(symbolE)<-sym[chosen]
 write.csv(data.frame(gene_id=rownames(v$E)[chosen],symbol=sym[chosen],mean_logCPM=rowMeans(v$E)[chosen]),file.path(dest,"symbol_rows_selected.csv"),row.names=FALSE)
 index<-lapply(sets,function(s)which(sym %in% s & seq_along(sym) %in% chosen))
 cov<-data.frame(cohort=cohort,module=names(sets),frozen_size=lengths(sets),mapped_size=lengths(index),coverage=lengths(index)/lengths(sets))
 cov$evaluable<-cov$mapped_size>=10 & cov$coverage>=.5 & cov$frozen_size<=500
 allcoverage[[cohort]]<-cov;write.csv(cov,file.path(dest,"module_coverage.csv"),row.names=FALSE)
 eligible<-index[cov$evaluable]
 if(length(eligible)){
  cam<-camera(v,index=eligible,design=design,contrast=ciindex,inter.gene.cor=.01,sort=FALSE)
  cam<-data.frame(cohort=cohort,module=rownames(cam),cam,row.names=NULL);allcam[[cohort]]<-cam
  write.csv(cam,file.path(dest,"camera.csv"),row.names=FALSE)
  set.seed(seed+match(cohort,c("HSS","JSS","SSS","PEREZ")))
  rot<-mroast(v,index=eligible,design=design,contrast=ciindex,nrot=nrot,sort="none")
  rot<-data.frame(cohort=cohort,module=rownames(rot),rot,row.names=NULL);allrot[[cohort]]<-rot
  write.csv(rot,file.path(dest,"mroast.csv"),row.names=FALSE)
 }
 # Percentile ranks among all uniquely mapped expressed symbols in each sample.
 ranks<-apply(symbolE,2,function(x)(rank(x,ties.method="average")-.5)/length(x))
 rownames(ranks)<-rownames(symbolE)
 scoretable<-list(); scorestats<-list(); functable<-list()
 for(j in seq_along(sets)){
  nm<-names(sets)[j]
  if(!cov$evaluable[j])next
  idx<-intersect(sets[[j]],rownames(ranks));sc<-colMeans(ranks[idx,,drop=FALSE]);z<-as.numeric(scale(sc))
  if(!all(is.finite(z)))next
  scoretable[[nm]]<-data.frame(cohort=cohort,module=nm,sample_id=meta$sample_id,count_column=meta$count_column,group=meta$group,age=meta$age,raw_rank_score=sc,z_score=z)
  eff<-score_effect(z,meta);eff$cohort<-cohort;eff$module<-nm;eff$model<-"age_linear";scorestats[[paste0(nm,"_linear")]]<-eff
  effq<-score_effect(z,meta,nonlinear=TRUE);effq$cohort<-cohort;effq$module<-nm;effq$model<-"age_quadratic_sensitivity";scorestats[[paste0(nm,"_quadratic")]]<-effq
  # Atp2a2-containing module leave-target-out uses the same frozen set minus ATP2A2.
  if("ATP2A2" %in% sets[[j]] && sum(idx!="ATP2A2")>=10){
   sc2<-colMeans(ranks[setdiff(idx,"ATP2A2"),,drop=FALSE]);eff2<-score_effect(as.numeric(scale(sc2)),meta);eff2$cohort<-cohort;eff2$module<-nm;eff2$model<-"leave_ATP2A2_out";scorestats[[paste0(nm,"_LTO")]]<-eff2
  }
  if(cohort=="PEREZ"){
   f<-score_effect(z,meta,exposure="TUG");f$cohort<-cohort;f$module<-nm;f$exposure<-"TUG_seconds_z_higher_worse";f$validation_status<-"DESCRIPTIVE_NONINDEPENDENT_FUNCTIONAL_ASSOCIATION";functable[[nm]]<-f
  }
  if(cohort=="SSS"){
   # Prespecified source-QC sensitivity restores the one source-excluded sample.
   # Freeze gene universe and duplicate-symbol selection from primary SSS.
   # Within-sample ranks are invariant to the positive library/TMM scale and log transform.
   meta40<-meta0[meta0$group %in% c("Reference","Impaired"),,drop=FALSE]
   meta40$group<-factor(meta40$group,levels=c("Reference","Impaired"))
   c40<-as.matrix(raw[match(rownames(v$E)[chosen],geneid),meta40$count_column,drop=FALSE]);storage.mode(c40)<-"double"
   r40<-apply(c40,2,function(x)(rank(x,ties.method="average")-.5)/length(x));rownames(r40)<-sym[chosen]
   sc40<-colMeans(r40[intersect(sets[[j]],rownames(r40)),,drop=FALSE]);e40<-score_effect(as.numeric(scale(sc40)),meta40)
   e40$cohort<-cohort;e40$module<-nm;e40$model<-"all40_originalQC_sample_included_sensitivity";scorestats[[paste0(nm,"_all40")]]<-e40
  }
 }
 scores<-if(length(scoretable))do.call(rbind,scoretable)else data.frame()
 effects<-if(length(scorestats))do.call(rbind,scorestats)else data.frame()
 write.csv(scores,file.path(dest,"module_sample_scores.csv"),row.names=FALSE);write.csv(effects,file.path(dest,"module_score_effects.csv"),row.names=FALSE)
 allscore[[cohort]]<-effects
 if(length(functable)){ff<-do.call(rbind,functable);write.csv(ff,file.path(dest,"TUG_associations.csv"),row.names=FALSE);allfun[[cohort]]<-ff}
 # Outcome-free sample QC, kept descriptive: samples are not removed based on PCA.
 pc<-prcomp(t(v$E),center=TRUE,scale.=FALSE);write.csv(data.frame(sample_id=meta$sample_id,group=meta$group,pc$x[,1:3]),file.path(dest,"PCA_scores.csv"),row.names=FALSE)
 write.csv(cor(v$E),file.path(dest,"sample_correlations.csv"))
 allqc[[cohort]]<-list(cohort=cohort,n_total=nrow(meta0),n_primary=nrow(meta),group_counts=as.list(table(meta$group)),non_gene_rows=sum(summary_row),genes_input=sum(!summary_row),genes_tested=nrow(v$E),design_columns=colnames(design),design_rank=qr(design)$rank,residual_df=nrow(meta)-ncol(design),symbol_rows=nrow(symbolE),age_group_correlation=cor(meta$age,as.numeric(meta$group)),batch="UNKNOWN_NOT_ADJUSTED")
 write_json(allqc[[cohort]],file.path(dest,"analysis_qc.json"),pretty=TRUE,auto_unbox=TRUE)
}
coverage<-do.call(rbind,allcoverage);write.csv(coverage,file.path(out,"module_coverage_all.csv"),row.names=FALSE)
if(length(allcam)){cam<-do.call(rbind,allcam);cam$FDR_global_36<-p.adjust(cam$PValue,"BH",n=length(sets)*4);write.csv(cam,file.path(out,"camera_all_global_FDR.csv"),row.names=FALSE)}
if(length(allrot)){rot<-do.call(rbind,allrot);rot$FDR_global_36<-p.adjust(rot$PValue,"BH",n=length(sets)*4);write.csv(rot,file.path(out,"mroast_all_global_FDR.csv"),row.names=FALSE)}
eff<-do.call(rbind,allscore);eff$FDR_global_primary<-NA_real_;i<-eff$model=="age_linear";eff$FDR_global_primary[i]<-p.adjust(eff$PValue[i],"BH",n=length(sets)*4)
write.csv(eff,file.path(out,"module_score_effects_all.csv"),row.names=FALSE)
if(length(allfun)){f<-do.call(rbind,allfun);f$FDR_9<-p.adjust(f$PValue,"BH",n=length(sets));write.csv(f,file.path(out,"TUG_module_associations.csv"),row.names=FALSE)}
write_json(allqc,file.path(root,"audit/public_analysis_qc.json"),pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file=file.path(out,"R_sessionInfo.txt"))
cat("PUBLIC_ANALYSIS_COMPLETE\n")
