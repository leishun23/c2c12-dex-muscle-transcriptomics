args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[1],winslash='/',mustWork=TRUE);.libPaths(c(file.path(root,'.Rlibrary'),.libPaths()))
suppressPackageStartupMessages(library(metafor));d<-read.csv(file.path(root,'results/integration/module_score_effects_global54.csv'))
d<-d[d$cohort %in% c('HSS','JSS','SSS') & is.finite(d$beta)&is.finite(d$SE),];out<-list();loo<-list()
for(m in unique(d$module)){
 z<-d[d$module==m,];if(nrow(z)<2)next
 f<-rma.uni(yi=beta,sei=SE,data=z,method='REML',test='knha')
 out[[m]]<-data.frame(module=m,k=nrow(z),beta=as.numeric(f$b),SE=f$se,CI_low=f$ci.lb,CI_high=f$ci.ub,PValue=f$pval,tau2=f$tau2,I2=f$I2,Q=f$QE,Q_P=f$QEp,method='REML_Hartung_Knapp',scope='GSE111017_sarcopenia_cohorts_only')
 if(nrow(z)==3)for(c in z$cohort){a<-z[z$cohort!=c,];g<-rma.uni(yi=beta,sei=SE,data=a,method='REML',test='knha');loo[[paste(m,c)]]<-data.frame(module=m,omitted_cohort=c,k=2,beta=as.numeric(g$b),SE=g$se,CI_low=g$ci.lb,CI_high=g$ci.ub,PValue=g$pval)}
}
e<-do.call(rbind,out);e$FDR9<-p.adjust(e$PValue,'BH',n=9);write.csv(e,file.path(root,'results/integration/human_module_meta_REML_HK.csv'),row.names=FALSE)
write.csv(do.call(rbind,loo),file.path(root,'results/integration/leave_one_cohort_meta.csv'),row.names=FALSE)
