#!/usr/bin/env Rscript
# New execution against archived, strictly six-sample inputs. Branch C limitations persist.
options(stringsAsFactors=FALSE, warn=1)
Sys.setenv(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
if (.Platform$OS.type == 'windows') invisible(Sys.setlocale('LC_ALL','English_United States.utf8'))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=2)
run <- normalizePath(args[1],mustWork=TRUE)
.libPaths(c(normalizePath(args[2],mustWork=TRUE),.libPaths()))
suppressPackageStartupMessages({library(DESeq2);library(edgeR);library(jsonlite)})
set.seed(20260921)
lock <- fromJSON(file.path(run,'config/PRIVATE_DE_PLAN_LOCK.json'))
stopifnot(lock$public_new_results_seen==FALSE)
dest <- file.path(run,'results/private'); dir.create(dest,recursive=TRUE,showWarnings=FALSE)
audit <- file.path(run,'audit')
write_csv <- function(d,n,gz=FALSE){p<-file.path(dest,n);if(gz){c<-gzfile(p,'wt');on.exit(close(c));write.csv(d,c,row.names=FALSE,na='NA')}else write.csv(d,p,row.names=FALSE,na='NA')}
message('START ',format(Sys.time(),tz='UTC'),'; limited-evidence branch C')
d<-read.csv(file.path(run,'data/private/counts_fractional_control_dex_6samples_all_genes.csv'),check.names=FALSE)
S<-c('V1','V2','V3','DEX1','DEX2','DEX3'); a<-d[,c('gene_id','gene_name','gene_biotype')]
f<-as.matrix(d[,S]); storage.mode(f)<-'double';rownames(f)<-a$gene_id
c<-round(f);storage.mode(c)<-'integer';stopifnot(!anyDuplicated(a$gene_id),all(is.finite(c)),all(c>=0))
cd<-data.frame(row.names=S,sample=S,group=factor(c(rep('Control',3),rep('DEX',3)),levels=c('Control','DEX')))
design<-model.matrix(~group,cd); stopifnot(qr(design)$rank==2,nrow(design)-qr(design)$rank==4)
keep<-rowSums(c>=10)>=3;stopifnot(sum(keep)>0)
fit_one<-function(mat,coldata){x<-DESeqDataSetFromMatrix(mat,coldata,~group);DESeq(x,test='Wald',fitType='parametric',quiet=TRUE,parallel=FALSE)}
get_result<-function(x){rr<-as.data.frame(results(x,contrast=c('group','DEX','Control'),alpha=.05,pAdjustMethod='BH'));rr$gene_id<-rownames(rr);rr$CI95_low<-rr$log2FoldChange-qnorm(.975)*rr$lfcSE;rr$CI95_high<-rr$log2FoldChange+qnorm(.975)*rr$lfcSE;rr}
x<-fit_one(c[keep,,drop=FALSE],cd);r<-get_result(x)
nofilter<-as.data.frame(results(x,contrast=c('group','DEX','Control'),alpha=.05,independentFiltering=FALSE,cooksCutoff=FALSE))
reg<-a
reg$passed_primary_filter<-keep
reg$n_samples_rounded_count_ge10<-rowSums(c>=10)
reg$estimated_count_sum<-rowSums(f)
reg$all_zero<-rowSums(c)==0
for(k in setdiff(names(r),'gene_id'))reg[[k]]<-r[[k]][match(reg$gene_id,r$gene_id)]
reg$fold_change_DEX_over_Control<-2^reg$log2FoldChange
reg$shrunken_log2FC<-NA_real_;reg$shrinkage_method<-'NONE'
reg$status<-'PREFILTER_LOW_COUNT';reg$status[reg$all_zero]<-'ALL_ZERO_NOT_TESTED'
reg$status[keep & !is.na(reg$padj)]<-'TESTED_FDR_AVAILABLE'
reg$status[keep & is.na(reg$padj) & !is.na(reg$pvalue)]<-'INDEPENDENT_FILTERING_FDR_NA'
idx<-which(keep & is.na(reg$pvalue));noP<-nofilter$pvalue[match(reg$gene_id[idx],rownames(nofilter))]
reg$status[idx]<-ifelse(is.finite(noP),'COOKS_OUTLIER_P_NA','OTHER_MODEL_P_NA')
reg$pvalue_underflow_zero<-!is.na(reg$pvalue)&reg$pvalue==0
reg$analysis_evidence<-'C_LEGACY_ESTIMATED_COUNTS_NO_LENGTH_OFFSET'
nc<-sweep(c,2,sizeFactors(x),'/')
reg$normalized_Control_mean<-rowMeans(nc[,1:3]);reg$normalized_DEX_mean<-rowMeans(nc[,4:6])
write_csv(reg,'all_genes_effects.csv.gz',TRUE)
write_csv(cbind(a,as.data.frame(nc)),'normalized_expression.csv.gz',TRUE)
write_csv(data.frame(status=names(table(reg$status)),n=as.integer(table(reg$status))),'all_gene_status_counts.csv')
write_csv(data.frame(sample=S,group=cd$group,fractional_library_sum=colSums(f),rounded_library_sum=colSums(c),sizeFactor=sizeFactors(x),detected_ge1=colSums(c>=1),detected_ge10=colSums(c>=10)),'sample_qc.csv')
vs<-assay(vst(x,blind=FALSE));write_csv(cbind(a[keep,],as.data.frame(vs)),'vst_expression.csv.gz',TRUE)
pc<-plotPCA(vst(x,blind=FALSE),intgroup='group',returnData=TRUE)
write_csv(data.frame(sample=rownames(pc),group=pc$group,PC1=pc$PC1,PC2=pc$PC2,PC1_percent=100*attr(pc,'percentVar')[1],PC2_percent=100*attr(pc,'percentVar')[2]),'pca_coordinates.csv')
write_csv(cbind(sample=rownames(cor(vs)),as.data.frame(cor(vs))),'sample_correlation.csv')
write_csv(cbind(sample=S,as.data.frame(as.matrix(dist(t(vs))))),'sample_distance.csv')
panel<-c('Atp2a2','Atp2a1','S100a4','Fbxo32','Trim63','Fkbp5','Klf15','Ddit4','Gapdh')
write_csv(reg[reg$gene_name %in% panel,],'candidate_panel.csv')
message('PRIMARY COMPLETE ',sum(keep),' retained; ',sum(reg$padj<.05,na.rm=TRUE),' FDR<.05')
# One alternative model, explicitly the legacy edgeR QL formulation.
y<-DGEList(f[keep,,drop=FALSE],group=cd$group);y<-calcNormFactors(y,method='TMM');y<-estimateDisp(y,design)
ef<-glmQLFit(y,design,legacy=TRUE);et<-glmQLFTest(ef,coef='groupDEX')
er<-topTags(et,n=Inf,sort.by='none',adjust.method='BH')$table
er<-cbind(a[match(rownames(er),a$gene_id),],er)
er$SE<-NA_real_;er$CI95_low<-NA_real_;er$CI95_high<-NA_real_;er$SE_CI_status<-'NOT_DIRECTLY_REPORTED_BY_QLF_MODEL'
write_csv(er,'edger_fractional_ql_sensitivity.csv.gz',TRUE)
write_csv(data.frame(sample=rownames(y$samples),y$samples),'edger_sample_normalization.csv')
message('EDGER COMPLETE')
# Fixed alternate expression filter; effect estimates retained regardless of desirability.
altkeep<-filterByExpr(DGEList(f,group=cd$group),design=design)
ax<-fit_one(c[altkeep,,drop=FALSE],cd);ar<-get_result(ax)
write_csv(cbind(a[match(ar$gene_id,a$gene_id),],ar[,setdiff(names(ar),'gene_id')]),'deseq2_filterByExpr_sensitivity.csv.gz',TRUE)
write_csv(data.frame(gene_id=a$gene_id,legacy_keep=keep,filterByExpr_keep=altkeep),'filter_membership.csv.gz',TRUE)
message('ALTERNATE FILTER COMPLETE ',sum(altkeep))
loo<-list(); fail<-list()
for(s in S){
 message('LOSO DROP ',s)
 use<-S!=s
 ll<-tryCatch({xx<-fit_one(c[keep,use,drop=FALSE],cd[use,,drop=FALSE]);z<-get_result(xx);z$drop_sample<-s;z$n_Control<-sum(cd$group[use]=='Control');z$n_DEX<-sum(cd$group[use]=='DEX');z},error=function(e){fail[[s]]<<-conditionMessage(e);NULL})
 if(!is.null(ll))loo[[s]]<-ll
}
lr<-do.call(rbind,loo);lr$gene_name<-a$gene_name[match(lr$gene_id,a$gene_id)]
write_csv(lr,'leave_one_sample_out_all_genes.csv.gz',TRUE)
write_csv(lr[lr$gene_name %in% panel,],'leave_one_sample_out_candidates.csv')
mat<-sapply(S,function(s)lr$log2FoldChange[match(paste(r$gene_id,s),paste(lr$gene_id,lr$drop_sample))])
lsum<-data.frame(gene_id=r$gene_id,gene_name=a$gene_name[match(r$gene_id,a$gene_id)],primary_log2FC=r$log2FoldChange,LOSO_valid_fits=rowSums(is.finite(mat)),LOSO_same_direction=rowSums(sign(mat)==sign(r$log2FoldChange),na.rm=TRUE),LOSO_min_log2FC=apply(mat,1,min,na.rm=TRUE),LOSO_max_log2FC=apply(mat,1,max,na.rm=TRUE))
write_csv(lsum,'leave_one_sample_out_stability.csv.gz',TRUE)
write_csv(lsum[lsum$gene_name %in% panel,],'leave_one_sample_out_stability_candidates.csv')
# Compact comparison uses old output only after the new fit; cannot alter settings.
orig<-fromJSON(file.path(dirname(run),'config/paths.json'))$private_compact_root
old<-read.csv(file.path(orig,'tables/deseq2_6sample_control_vs_dex_full.csv'),check.names=FALSE)
oi<-match(r$gene_id,old$gene_id)
cmp<-data.frame(gene_id=r$gene_id,log2FC_delta=r$log2FoldChange-old$log2FoldChange[oi],padj_delta=r$padj-old$padj[oi])
write_csv(cmp,'legacy_deseq2_comparison.csv.gz',TRUE)
sumry<-list(completed_utc=format(Sys.time(),tz='UTC'),branch='C_LIMITED_EVIDENCE',n_samples=6L,reported_biological_replicates='3+3 prior summary only',n_input=nrow(c),n_retained=sum(keep),n_filterByExpr=sum(altkeep),n_primary_FDR05=sum(reg$padj<.05,na.rm=TRUE),n_primary_up_FDR05=sum(reg$padj<.05 & reg$log2FoldChange>0,na.rm=TRUE),n_primary_down_FDR05=sum(reg$padj<.05 & reg$log2FoldChange<0,na.rm=TRUE),n_LOSO=length(loo),LOSO_failures=fail,max_abs_legacy_log2FC_delta=max(abs(cmp$log2FC_delta),na.rm=TRUE),max_abs_legacy_padj_delta=max(abs(cmp$padj_delta),na.rm=TRUE),deseq2_version=as.character(packageVersion('DESeq2')),edgeR_version=as.character(packageVersion('edgeR')),effective_length_correction='NOT_AVAILABLE_NOT_DONE',all_genes_output=nrow(reg))
write_json(sumry,file.path(audit,'private_execution_summary.json'),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(audit,'private_R_sessionInfo.txt'))
fig<-file.path(run,'figures');dir.create(fig,recursive=TRUE,showWarnings=FALSE)
png(file.path(fig,'private_QC_and_candidates.png'),width=1800,height=850,res=140)
par(mfrow=c(1,2),mar=c(5,5,4,2))
plot(pc$PC1,pc$PC2,col=ifelse(pc$group=='DEX','#BA4B35','#276C92'),pch=19,cex=1.4,xlab=paste0('PC1 (',round(100*attr(pc,'percentVar')[1],1),'%)'),ylab=paste0('PC2 (',round(100*attr(pc,'percentVar')[2],1),'%)'),main='Six-sample RNA QC (top 500 VST genes)');text(pc$PC1,pc$PC2,rownames(pc),pos=3,cex=.85)
q<-reg[match(panel,reg$gene_name),];yy<-seq_len(nrow(q));par(mar=c(5,6,4,2))
plot(q$log2FoldChange,yy,xlim=range(c(q$CI95_low,q$CI95_high),na.rm=TRUE),yaxt='n',pch=19,ylab='',xlab='DEX - Control log2 fold change (Wald 95% CI)',main='Prespecified reporting panel; branch C limitation')
axis(2,at=yy,labels=q$gene_name,las=1);segments(q$CI95_low,yy,q$CI95_high,yy);abline(v=0,lty=2,col='grey40');dev.off()
message('COMPLETE ',format(Sys.time(),tz='UTC'))
