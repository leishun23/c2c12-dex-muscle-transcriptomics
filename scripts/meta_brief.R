#!/usr/bin/env Rscript
# Post-hoc, fixed-signature summaries. PEREZ is a separate clinical construct.
# No signature selection or original-result replacement occurs here.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Usage: Rscript scripts/meta_brief.R /path/to/BRIEF_RUN')
root <- normalizePath(args[1], winslash='/', mustWork=TRUE)
if(!file.exists(file.path(root,'ANALYSIS_ADDENDUM_LOCK.json'))) stop('Missing post-hoc plan lock')
local_lib <- file.path(root,'environment','Rlib')
dir.create(local_lib,recursive=TRUE,showWarnings=FALSE)
.libPaths(c(local_lib,.libPaths()))
if(!requireNamespace('metafor',quietly=TRUE))
  stop('metafor is unavailable. Install it into BRIEF_RUN/environment/Rlib and rerun; do not change the estimator.')
d <- read.csv(file.path(root,'results','baseline_reproduction.csv'),stringsAsFactors=FALSE)
needed <- c('cohort','beta','SE','df')
if(!all(needed %in% names(d))) stop('Missing required columns')
if(anyDuplicated(d$cohort) || !setequal(d$cohort,c('HSS','JSS','SSS','PEREZ'))) stop('Unexpected cohort set')
if(any(!is.finite(d$beta)) || any(!is.finite(d$SE)) || any(d$SE<=0)) stop('Invalid effect/SE')
# Exact archived standard errors are used, not reconstructed normal-CI standard errors.
fit_one <- function(x,scope,method='REML',test='adhoc',omitted=NA_character_) {
  fit <- metafor::rma.uni(yi=x$beta,sei=x$SE,method=method,test=test)
  pred <- tryCatch(predict(fit),error=function(e) NULL)
  pi_lb <- pi_ub <- NA_real_
  if(!is.null(pred) && method!='EE') {
    if(!is.null(pred$pi.lb)) pi_lb<-as.numeric(pred$pi.lb)[1]
    if(!is.null(pred$pi.ub)) pi_ub<-as.numeric(pred$pi.ub)[1]
  }
  data.frame(scope=scope,analysis_role='POST_HOC_EXPLORATORY',k=nrow(x),
    cohorts=paste(x$cohort,collapse=';'),omitted=omitted,method=method,test=test,
    beta=as.numeric(fit$b)[1],SE=as.numeric(fit$se)[1],CI_low=as.numeric(fit$ci.lb)[1],CI_high=as.numeric(fit$ci.ub)[1],
    PValue=as.numeric(fit$pval)[1],tau2=as.numeric(fit$tau2)[1],I2=as.numeric(fit$I2)[1],
    Q=as.numeric(fit$QE)[1],Q_p=as.numeric(fit$QEp)[1],PI_low=pi_lb,PI_high=pi_ub,
    uncertainty='conditional_on_fixed_signature_and_preprocessing; few_cohorts',
    stringsAsFactors=FALSE)
}
triple<-d[match(c('HSS','JSS','SSS'),d$cohort),]
allfour<-d[match(c('HSS','JSS','SSS','PEREZ'),d$cohort),]
fits<-list(
  fit_one(triple,'THREE_SARCOPENIA_COHORTS_FOCAL_EXPLORATORY','REML','adhoc'),
  fit_one(triple,'THREE_SARCOPENIA_COHORTS_HK_SENSITIVITY','REML','knha'),
  fit_one(triple,'THREE_SARCOPENIA_COHORTS_EE_SENSITIVITY','EE','z'),
  fit_one(allfour,'MIXED_PHENOTYPE_ILLUSTRATIVE_ONLY','REML','adhoc'),
  fit_one(allfour,'MIXED_PHENOTYPE_ILLUSTRATIVE_ONLY','EE','z'))
result<-do.call(rbind,fits)
write.csv(result,file.path(root,'results','meta_estimates.csv'),row.names=FALSE,na='')
loo<-lapply(c('HSS','JSS','SSS'),function(c)
  fit_one(triple[triple$cohort!=c,],'THREE_COHORT_LEAVE_ONE_OUT_DESCRIPTIVE','REML','adhoc',c))
write.csv(do.call(rbind,loo),file.path(root,'results','meta_leave_one_out.csv'),row.names=FALSE,na='')
# Internal numerical checks; not independent biological validation.
focal<-result[result$scope=='THREE_SARCOPENIA_COHORTS_FOCAL_EXPLORATORY',]
unadj<-metafor::rma.uni(yi=triple$beta,sei=triple$SE,method='REML',test='z')
if(focal$SE + 1e-12 < as.numeric(unadj$se)) stop('Safeguarded HK SE unexpectedly smaller than unadjusted SE')
w<-1/triple$SE^2; manual_b<-sum(w*triple$beta)/sum(w);manual_se<-sqrt(1/sum(w))
ee<-result[result$scope=='THREE_SARCOPENIA_COHORTS_EE_SENSITIVITY',]
if(!isTRUE(all.equal(ee$beta,manual_b,tolerance=1e-8)) || !isTRUE(all.equal(ee$SE,manual_se,tolerance=1e-8)))
  stop('Equal-effect analytical cross-check failed')
capture.output(sessionInfo(),file=file.path(root,'environment','R_sessionInfo_meta.txt'))
writeLines(c(
 'Meta analysis actually executed by meta_brief.R.',
 'All results are post hoc. No model was chosen based on significance.',
 'Three geographic cohorts originate in one study; shared methodological bias is not removed by inverse-variance weighting.',
 'PEREZ has a different impairment definition. Four-cohort results are supplemental illustrations, not a common clinical estimand.',
 'Original per-cohort BH4 remains unchanged; sensitivity-method p values are not independent confirmations.',
 'The scientific defensibility of combining different score coverage/phenotypes still requires human review.'),
 file.path(root,'audit','META_EXECUTION_NOTES.txt'))
cat('META_SUPPLEMENTS_COMPLETE\n')
