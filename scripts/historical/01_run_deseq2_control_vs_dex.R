#!/usr/bin/env Rscript
# Independent six-sample reanalysis; original files are read-only inputs.
# Primary model and filter are fixed before candidate inspection.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_ALL", "English_United States.utf8"))
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=FALSE)
script_path <- normalizePath(sub("^--file=", "", grep("^--file=", args, value=TRUE)[1]), mustWork=TRUE)
output_value <- Sys.getenv('C2C12_HISTORICAL_RUN_ROOT')
if (!nzchar(output_value)) stop('Set C2C12_HISTORICAL_RUN_ROOT to a new isolated output directory')
dir.create(output_value, recursive=TRUE, showWarnings=FALSE)
output_root <- normalizePath(output_value, mustWork=TRUE)
project_root <- normalizePath(file.path(output_root, ".."), mustWork=TRUE)
input_file <- Sys.getenv('C2C12_VENDOR_MATRIX')
if (!nzchar(input_file)) stop('Set C2C12_VENDOR_MATRIX to an authorized local vendor matrix')
for (p in c("tables", "qc", "logs")) dir.create(file.path(output_root,p), recursive=TRUE, showWarnings=FALSE)
out <- function(x, name, folder="tables", row.names=FALSE) write.csv(x, file.path(output_root, folder, name), row.names=row.names, na="NA", fileEncoding="UTF-8")
message("START ", format(Sys.time(), tz="UTC"), " UTC; R: ", R.version.string)
message("INPUT: ", input_file)
dat <- read.delim(input_file, sep="\t", quote="", comment.char="", check.names=FALSE, stringsAsFactors=FALSE)
sample_ids <- c("V1", "V2", "V3", "DEX1", "DEX2", "DEX3")
count_columns <- paste0(sample_ids, "_count")
annotation_columns <- c("gene_id", "gene_name", "gene_biotype")
stopifnot(all(c(annotation_columns, count_columns) %in% names(dat)), !anyDuplicated(dat$gene_id))
ann <- dat[, annotation_columns, drop=FALSE]
fractional <- as.matrix(dat[,count_columns]); storage.mode(fractional) <- "double"
rownames(fractional) <- dat$gene_id; colnames(fractional) <- sample_ids
stopifnot(all(is.finite(fractional)), all(fractional >= 0), !any(grepl("DB",colnames(fractional))))
integer_counts <- round(fractional); storage.mode(integer_counts) <- "integer"
coldata <- data.frame(sample=sample_ids, group=factor(rep(c("Control", "DEX"),each=3), levels=c("Control","DEX")), row.names=sample_ids)
coldata$biological_material <- "mature_C2C12_myotubes"
coldata$replicate_type <- "independent_culture"
coldata$DEX_dose_uM <- c(rep(0,3),rep(75,3))
coldata$DEX_exposure_duration_h <- c(rep(NA_real_,3),rep(24,3))
coldata$batch <- "UNKNOWN"
coldata$control_vehicle <- "UNKNOWN"
coldata$metadata_source <- "user_confirmation_2026-09-21"
out(coldata, "sample_manifest.csv", "qc")
out(cbind(ann, as.data.frame(fractional)), "counts_fractional_control_dex_6samples_all_genes.csv")
out(cbind(ann, as.data.frame(integer_counts)), "counts_rounded_control_dex_6samples_all_genes.csv")
fpkm_columns <- paste0(sample_ids, "_FPKM")
if(all(fpkm_columns %in% names(dat))) out(dat[,c(annotation_columns, fpkm_columns)], "fpkm_vendor_control_dex_6samples_all_genes.csv")
keep <- rowSums(integer_counts >= 10L) >= 3L
message("Genes input = ", nrow(dat), "; retained = ", sum(keep))
dds <- DESeqDataSetFromMatrix(integer_counts[keep,,drop=FALSE], coldata, ~group)
dds <- DESeq(dds, quiet=TRUE)
res <- results(dds, contrast=c("group","DEX","Control"), alpha=0.05, pAdjustMethod="BH")
res_df <- cbind(ann[match(rownames(res), ann$gene_id),,drop=FALSE], as.data.frame(res))
res_df$fold_change_DEX_over_Control <- 2^res_df$log2FoldChange
res_df$direction <- ifelse(is.na(res_df$log2FoldChange), "NA", ifelse(res_df$log2FoldChange>0,"UP",ifelse(res_df$log2FoldChange<0,"DOWN","UNCHANGED")))
res_df$significant_FDR_0.05 <- !is.na(res_df$padj) & res_df$padj<0.05
out(res_df, "deseq2_6sample_control_vs_dex_full.csv")
out(res_df[res_df$significant_FDR_0.05,,drop=FALSE], "deseq2_significant_FDR_0.05.csv")
out(res_df[res_df$significant_FDR_0.05 & abs(res_df$log2FoldChange)>=1,,drop=FALSE], "deseq2_significant_FDR_0.05_absLFC_1.csv")
registry <- ann
registry$n_samples_rounded_count_ge_10 <- rowSums(integer_counts>=10L)
registry$sum_fractional_6samples <- rowSums(fractional)
registry$passed_fixed_filter <- keep
for (column in setdiff(names(res_df),annotation_columns)) registry[[column]] <- res_df[[column]][match(registry$gene_id,res_df$gene_id)]
registry$result_status <- "EXCLUDED_LOW_COUNT"
registry$result_status[keep] <- "TESTED_FDR_AVAILABLE"
registry$result_status[keep & is.na(registry$padj) & !is.na(registry$pvalue)] <- "P_VALUE_AVAILABLE_FDR_FILTERED"
registry$result_status[keep & is.na(registry$pvalue)] <- "P_VALUE_NA_OUTLIER_OR_OTHER"
out(registry, "deseq2_all_input_genes_status_registry.csv")
out(registry[!keep,,drop=FALSE], "excluded_low_count_genes.csv")
saveRDS(dds, file.path(output_root,"qc","dds_primary_6sample.rds"))
norm_counts <- counts(dds, normalized=TRUE)
norm_all <- sweep(integer_counts, 2, sizeFactors(dds), "/")
out(cbind(ann[match(rownames(norm_counts),ann$gene_id),,drop=FALSE], as.data.frame(norm_counts)), "deseq2_normalized_counts_6sample.csv")
out(cbind(ann,as.data.frame(norm_all)), "deseq2_normalized_counts_6sample_all_input_genes.csv")
vsd <- vst(dds, blind=FALSE)
saveRDS(vsd, file.path(output_root,"qc","vst_primary_6sample.rds"))
vst_mat <- assay(vsd)
out(cbind(ann[match(rownames(vst_mat),ann$gene_id),,drop=FALSE], as.data.frame(vst_mat)), "deseq2_vst_expression_6sample.csv")
pca <- plotPCA(vsd,intgroup="group",returnData=TRUE)
pca_out <- data.frame(sample=rownames(pca),group=pca$group,PC1=pca$PC1,PC2=pca$PC2,PC1_percent=100*attr(pca,"percentVar")[1],PC2_percent=100*attr(pca,"percentVar")[2])
out(pca_out,"pca_coordinates_control_vs_dex.csv")
out(cor(vst_mat),"sample_correlation_vst.csv",row.names=TRUE)
out(as.matrix(dist(t(vst_mat))),"sample_euclidean_distance_vst.csv",row.names=TRUE)
qc <- data.frame(sample=sample_ids,group=coldata$group,raw_estimated_library_size=colSums(fractional),rounded_library_size=colSums(integer_counts),size_factor=sizeFactors(dds),detected_genes_count_ge_1=colSums(integer_counts>=1L),detected_genes_count_ge_10=colSums(integer_counts>=10L))
out(qc,"sample_qc_six_samples.csv","qc")
fraction_audit <- data.frame(sample=sample_ids,n_cells=nrow(fractional),fractional_cells=colSums(abs(fractional-integer_counts)>1e-8),max_rounding_absolute_change=apply(abs(fractional-integer_counts),2,max),summed_absolute_rounding_change=colSums(abs(fractional-integer_counts)),signed_rounding_library_change=colSums(integer_counts-fractional))
out(fraction_audit,"fractional_count_rounding_audit.csv","qc")
key_genes <- c("S100a4","Postn","Ccn2","Ctgf","Lcn2","Angptl4","Spp1","Nampt","Igfbp3","Igf1","Fstl1","Fst","Ddit4","Fkbp5","Trim63","Fbxo32","Tsc22d3","Klf15","Foxo3","Mstn","Gdf15","Il6","Il33","Tnf","Ccl2","Cxcl1","Cxcl5","Cxcl12","Thbs1","Thbs2","Ccn1","Cyr61","Mmp3","Mmp13","C3","C1qtnf3","C1qtnf6","S100a8","S100a9","Atp2a1","Atp2a2","Myh1","Myh2","Myh4","Myh7","Acta1","Myog","MyoD1","Myod1","Des","Pax7","Pdgfra","Col1a1","Col1a2","Col3a1","Ptprc","Adgre1","Kdr","Pecam1")
key <- registry[registry$gene_name %in% key_genes,,drop=FALSE]
key <- key[order(match(key$gene_name,key_genes)),,drop=FALSE]
key_mat <- norm_all[match(key$gene_id,rownames(norm_all)),,drop=FALSE]
key$normalized_Control_mean <- rowMeans(key_mat[,1:3,drop=FALSE])
key$normalized_DEX_mean <- rowMeans(key_mat[,4:6,drop=FALSE])
key$normalized_mean_ratio_DEX_over_Control <- key$normalized_DEX_mean/key$normalized_Control_mean
key <- cbind(key, as.data.frame(key_mat))
out(key,"deseq2_key_gene_results.csv")
out(data.frame(requested_symbol=key_genes,found_in_input=key_genes %in% dat$gene_name),"key_gene_symbol_presence_audit.csv","qc")
message("Primary DESeq2 complete; S100a4:")
print(key[key$gene_name=="S100a4",c("gene_name","baseMean","log2FoldChange","pvalue","padj","normalized_Control_mean","normalized_DEX_mean")])

# edgeR uses the same fixed retained-gene set, avoiding a filter-set confound.
# Fractional counts are accepted by edgeR; effective transcript length offsets remain unavailable.
edge_status <- "NOT_RUN_PACKAGE_UNAVAILABLE"
if(requireNamespace("edgeR",quietly=TRUE)) {
  edge_status <- tryCatch({
    message("Starting fractional edgeR QL sensitivity")
    y <- edgeR::DGEList(fractional[keep,,drop=FALSE],group=coldata$group)
    y <- edgeR::calcNormFactors(y,method="TMM")
    design <- model.matrix(~group,data=coldata)
    y <- edgeR::estimateDisp(y,design)
    fit <- edgeR::glmQLFit(y,design)
    qlf <- edgeR::glmQLFTest(fit,coef="groupDEX")
    ed <- edgeR::topTags(qlf,n=Inf,sort.by="none",adjust.method="BH")$table
    ed <- cbind(ann[match(rownames(ed),ann$gene_id),,drop=FALSE],ed)
    out(ed,"edger_qlf_fractional_counts_sensitivity.csv")
    out(ed[ed$gene_name %in% key_genes,,drop=FALSE],"edger_key_gene_results.csv")
    out(data.frame(sample=rownames(y$samples),y$samples),"edger_sample_normalization.csv","qc")
    comparison <- res_df[,c("gene_id","gene_name","log2FoldChange","padj")]
    comparison$edgeR_logFC <- ed$logFC[match(comparison$gene_id,ed$gene_id)]
    comparison$edgeR_FDR <- ed$FDR[match(comparison$gene_id,ed$gene_id)]
    comparison$direction_agreement <- sign(comparison$log2FoldChange)==sign(comparison$edgeR_logFC)
    out(comparison,"deseq2_edger_method_comparison.csv")
    "COMPLETED"
  },error=function(e) { message("edgeR FAILED: ",conditionMessage(e));paste("FAILED",conditionMessage(e))})
}

# Six overlapping leave-one-sample-out fits: sensitivity only, not replication.
# Retained gene universe is fixed from the original six-sample primary analysis.
loo <- list()
for(drop_sample in sample_ids) {
  message("LOO: dropping ",drop_sample)
  select <- sample_ids != drop_sample
  ans <- tryCatch({
    dl <- DESeqDataSetFromMatrix(integer_counts[keep,select,drop=FALSE],coldata[select,,drop=FALSE],~group)
    dl <- DESeq(dl,quiet=TRUE)
    rl <- results(dl,contrast=c("group","DEX","Control"),alpha=0.05,pAdjustMethod="BH")
    id <- which(ann$gene_name=="S100a4")
    rr <- as.data.frame(rl[ann$gene_id[id],,drop=FALSE])
    data.frame(dropped_sample=drop_sample,n_Control=sum(coldata$group[select]=="Control"),n_DEX=sum(coldata$group[select]=="DEX"),gene_id=ann$gene_id[id],gene_name=ann$gene_name[id],rr,status="COMPLETED",interpretation="Sensitivity only; overlapping samples, no independent replication",row.names=NULL)
  },error=function(e) data.frame(dropped_sample=drop_sample,n_Control=sum(coldata$group[select]=="Control"),n_DEX=sum(coldata$group[select]=="DEX"),gene_id=NA_character_,gene_name="S100a4",baseMean=NA_real_,log2FoldChange=NA_real_,lfcSE=NA_real_,stat=NA_real_,pvalue=NA_real_,padj=NA_real_,status=paste("FAILED",conditionMessage(e)),interpretation="Sensitivity only; overlapping samples, no independent replication"))
  loo[[drop_sample]] <- ans
}
loo_df <- do.call(rbind,loo)
loo_df$direction <- ifelse(is.na(loo_df$log2FoldChange),"NA",ifelse(loo_df$log2FoldChange>0,"UP","DOWN"))
out(loo_df,"s100a4_leave_one_sample_out_sensitivity.csv")
counts_summary <- data.frame(metric=c("input_genes","retained_genes","excluded_low_count_genes","FDR_available","FDR_unavailable","FDR_lt_0.05","up_FDR_lt_0.05","down_FDR_lt_0.05","up_FDR_lt_0.05_LFC_ge_1","down_FDR_lt_0.05_LFC_le_minus1"),value=c(nrow(dat),sum(keep),sum(!keep),sum(!is.na(res$padj)),sum(is.na(res$padj)),sum(res_df$significant_FDR_0.05),sum(res_df$significant_FDR_0.05 & res_df$log2FoldChange>0,na.rm=TRUE),sum(res_df$significant_FDR_0.05 & res_df$log2FoldChange<0,na.rm=TRUE),sum(res_df$significant_FDR_0.05 & res_df$log2FoldChange>=1,na.rm=TRUE),sum(res_df$significant_FDR_0.05 & res_df$log2FoldChange<= -1,na.rm=TRUE)))
out(counts_summary,"differential_expression_summary.csv","qc")
audit <- c("Independent six-sample analysis: Control V1,V2,V3; DEX DEX1,DEX2,DEX3.","DB1,DB2,DB3 excluded before all normalization and model fitting; originals unchanged.",paste("Input",input_file),paste("Input genes",nrow(dat)),paste("Retained genes",sum(keep)),"Primary filter: round(count) >= 10 in >= 3 of 6 samples.","Primary model: DESeq2 ~ group; contrast DEX - Control; Wald test; alpha 0.05; BH; default independent filtering; no LFC shrinkage.","Positive log2FC means DEX higher. Negative means DEX lower.","Principal components: top 500 variable retained genes; VST blind=FALSE.","Transcript estimated counts were rounded using R round() for DESeq2. Per-sample rounding audit is saved.","LIMITATION: sample-specific effective transcript length / tximport offset matrices unavailable in this input; analysis cannot correct sample-specific isoform-length effects.",paste("edgeR QL fractional sensitivity",edge_status),"edgeR uses the same retained-gene set; TMM normalization; model ~group; quasi-likelihood F test.","S100a4 LOO refits normalization and dispersion after each single-sample deletion; the original retained-gene universe is fixed.","LOO produces n=2 versus n=3 groups. It is an influence/sensitivity diagnostic and NOT independent replication.","User-confirmed metadata (2026-09-21): mature C2C12 myotubes; DEX 75 micromolar for 24 hours; three independent cultures per group. Batch and control vehicle remain UNKNOWN.","Differential RNA expression alone does not establish protein abundance, secretion, muscle source identity, OA receiver response, or causal inter-organ signaling.",paste("R",R.version.string),paste("DESeq2",as.character(packageVersion("DESeq2"))),paste("edgeR",if(requireNamespace("edgeR",quietly=TRUE)) as.character(packageVersion("edgeR")) else "unavailable"),paste("Completed UTC",format(Sys.time(),tz="UTC")))
writeLines(audit,file.path(output_root,"qc","deseq2_audit.txt"),useBytes=TRUE)
writeLines(capture.output(sessionInfo()),file.path(output_root,"qc","R_sessionInfo.txt"),useBytes=TRUE)
message("COMPLETE ",format(Sys.time(),tz="UTC")," UTC; output ",output_root)
