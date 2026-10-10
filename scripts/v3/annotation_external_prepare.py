"""Bounded metadata-only candidate screening and GSE14901 input preparation.
No differential-expression or enrichment result is calculated here.
"""
from pathlib import Path
from urllib.request import urlopen,Request
from datetime import datetime,timezone
import gzip,csv,io,json,hashlib,re
import pandas as pd
from muscle_paths import run_root
ROOT=run_root();OUT=ROOT/'data/public/external';OUT.mkdir(exist_ok=True,parents=True)
EV=ROOT/'docs/evidence_annotation';LOG=[]
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def get(url,path):
 if not path.exists():
  for attempt in range(1,4):
   try:
    with urlopen(Request(url,headers={'User-Agent':'V3MuscleResearch/1.0 public-annotation'}),timeout=90) as r:b=r.read();headers=dict(r.headers)
    path.write_bytes(b);LOG.append(dict(url=url,path=str(path.relative_to(ROOT)),sha256=sha(path),bytes=len(b),download_utc=now(),headers=headers));break
   except Exception as e:
    LOG.append(dict(url=url,attempt=attempt,error=str(e),utc=now()))
    if attempt==3:raise
 return path.read_bytes()
rows=[
 ['GSE237537','Mus musculus','gastrocnemius','immobilization_7d','9_libraries_3_groups','TPM_XLSX','NOT_SELECTED','TPM not counts; contralateral metadata wording ambiguous; no new count inference'],
 ['GSE14901','Homo sapiens','quadriceps','immobilization_14d_vs_PRECAST','24_subjects_72_longitudinal_libraries','MAS5_array_expression','SELECTED','Independent paired human disuse; processed expression and explicit subject labels; primary 14d only'],
 ['GSE253469','Mus musculus','gastrocnemius','denervation_14d','strain_subgroups','RPKM_and_bedGraph','NOT_SELECTED','No deposited gene raw-count matrix verified; strains and pairing need further audit'],
 ['GSE185560','Mus musculus','tibialis_anterior','immobilization_14d','6_mice_pooled_per_condition_one_scRNA_library','scRNA_H5','EXCLUDED','Pooled library per condition does not provide independent biological replication'],
 ['GSE250436','Mus musculus','sorted_FAPs','denervation_and_crush_timecourse','single_cell','scRNA_CSV','EXCLUDED','Sorted stromal cells not bulk mature muscle; not comparable without dedicated independent-replicate pseudobulk audit'],
 ['GSE183802','Mus musculus','skeletal_muscle','denervation','single_nucleus','snRNA_RDS','EXCLUDED','Single nuclei are not animal replicates; related study to GSE217576; no pseudoreplication'],
 ['GSE217576','Mus musculus','gastrocnemius','denervation_14d','3_control_3_denervated_male_mice','RSEM_abundance_XLSX_bigWig','SOURCE_AUDIT_ONLY','RSEM-derived abundance without effective lengths/quant files verified; no count-model analysis'],
 ['GSE217577','Mus musculus','skeletal_muscle','denervation','superseries_of_GSE217576_related_assays','superseries','EXCLUDED_DUPLICATE','Same study superseries must not be counted as independent cohort'],
 ['GSE169571','Mus musculus','quadriceps','DEX_20mg_per_kg_single_bolus_3h_24h','WT_Actn3KO_factorial','per_sample_RAW_and_DE_tables','KNOWN_GC_CALIBRATION_NOT_ANALYZED','Previously exposed; glucocorticoid acute response cannot be counted as non-GC or established atrophy']]
with (ROOT/'audit/external_candidates.csv').open('w',newline='',encoding='utf-8') as f:
 w=csv.writer(f);w.writerow(['accession','organism','tissue','perturbation','independent_unit','processed_source','decision','reason']);w.writerows(rows)
selection=dict(created_utc=now(),non_gc_candidates_screened=8,max_new_external_studies=2,selected=['GSE14901'],source_audit_only=['GSE217576'],known_gc_calibration='GSE169571',selection_based_on='Metadata, tissue, independent replication, explicit paired subject labels and processed-expression availability; no new gene or pathway results used',prior_exposure='Search summaries and original papers include known mitochondrial-direction findings; transparent reanalysis, not unseen prospective validation')
(ROOT/'audit/annotation_external_selection.json').write_text(json.dumps(selection,indent=2),encoding='utf-8')
data=get('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14901/matrix/GSE14901_series_matrix.txt.gz',OUT/'GSE14901_series_matrix.txt.gz')
s=gzip.decompress(data).decode();lines=s.splitlines();meta={}
for line in lines:
 if line.startswith('!Sample_'):
  cols=next(csv.reader([line],delimiter='\t'));meta.setdefault(cols[0],[]).append(cols[1:])
titles=meta['!Sample_title'][0];accessions=meta['!Sample_geo_accession'][0]
manifest=[]
for gsm,t in zip(accessions,titles):
 m=re.fullmatch(r'(Male|Female)_(PRECAST|CAST02D|CAST14D)_(D\d+)',t)
 if not m:raise ValueError('Unrecognized sample identity '+t)
 sex,time,subject=m.groups();manifest.append(dict(cohort='GSE14901',sample_id=gsm,count_column=gsm,source_title=t,subject_id=subject,sex=sex,timepoint=time,group='Reference' if time=='PRECAST' else 'Impaired' if time=='CAST14D' else 'Excluded_48h',included_primary=time!='CAST02D',pairing_source='Explicit longitudinal donor ID in official GEO sample titles and study design',sex_source='official_GEO_title'))
mf=pd.DataFrame(manifest);mf.to_csv(OUT/'GSE14901_sample_manifest.csv',index=False)
main=mf[mf.included_primary];tab=pd.crosstab(main.subject_id,main.timepoint)
assert len(mf)==72 and len(main)==48 and len(tab)==24 and (tab==1).all().all()
annot=get('https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz',OUT/'GPL570.annot.gz')
ast=gzip.decompress(annot).decode();alines=ast.splitlines();start=next(i for i,x in enumerate(alines) if x.startswith('ID\t'))
end=next((i for i,x in enumerate(alines[start:],start) if x.startswith('!platform_table_end')),len(alines))
ad=pd.read_csv(io.StringIO('\n'.join(alines[start:end])),sep='\t',dtype=str,keep_default_na=False)
assert {'ID','Gene symbol'} <= set(ad.columns)
ad.to_csv(OUT/'GPL570_annotation.csv.gz',index=False)
st=lines.index('!series_matrix_table_begin')+1;ed=lines.index('!series_matrix_table_end')
expr=pd.read_csv(io.StringIO('\n'.join(lines[st:ed])),sep='\t',index_col=0)
assert set(accessions)==set(expr.columns) and len(expr)>50000
expr.loc[:,main.sample_id].to_csv(OUT/'GSE14901_MAS5_primary.csv.gz')
audit=dict(utc=now(),n_samples_all=len(mf),n_samples_primary=len(main),n_subjects_primary=len(tab),sex_subjects=main.drop_duplicates('subject_id').sex.value_counts().to_dict(),n_probes=len(expr),n_annotations=len(ad),matrix_min=float(expr.min().min()),matrix_max=float(expr.max().max()),negative_values=int((expr<0).sum().sum()),zero_values=int((expr==0).sum().sum()),normalization='MAS5 official deposited processed signal; log2(pmax(signal,1)) predeclared; no between-array quantile renormalization',excluded_samples=mf.loc[~mf.included_primary,'sample_id'].tolist(),new_association_results_seen=False)
(ROOT/'audit/annotation_external_input_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
lock=dict(locked_utc=now(),status='LOCKED_BEFORE_NEW_EXTERNAL_ASSOCIATION_RESULTS',study='GSE14901',role='non_GC_external_disuse_extension',contrast='CAST14D_minus_PRECAST',design='~ subject_id + group',group_levels=['Reference','Impaired'],independent_n=24,measurement_n=48,excluded_timepoint='CAST02D',pairing='verified official longitudinal study plus subject labels; not inferred from private DEX numbering',covariates='subject fixed effects; sex absorbed and not separately estimable; fixed age over 14d',transform='log2(pmax(MAS5_signal,1))',filter='finite measurements; drop unmapped or multiple-gene-symbol probes; no significance-based filter',duplicate_symbol='select maximal mean log2 expression across all 48 primary arrays; stable probe ID lexicographic tie-break; no group label or outcome used',annotation='official NCBI GEO GPL570 annotation snapshot',gene_analysis='limma lmFit eBayes(trend=TRUE,robust=FALSE); two-sided moderated t',modules_file='config/modules_frozen.json',modules_hash='TO_BE_BOUND_AFTER_OFFICIAL_ID_NORMALIZATION_BEFORE_EXECUTION',module_primary='camera inter.gene.cor=0.01',module_sensitivity='mroast nrot=9999 seed=20260921',module_thresholds={'min_genes':10,'min_coverage':.5,'max_genes':500},FDR={'gene':'BH all tested genes','camera':'BH with n=9 includes all frozen modules','mroast':'separate sensitivity BH n=9','rank_score':'separate descriptive BH n=9'},module_score='within-sample percentile rank among unique mapped genes; mean frozen-member rank; cohort z across 48 arrays; paired lm subject+group with t CI',leave_ATP2A2_out='each eligible module containing ATP2A2; require >=10 remaining genes and full coverage rules',sex_subgroups='descriptive paired estimates women and men if both >=10 unique pairs; separate 18-test exploratory FDR, no claim interaction without formal test',missing='no imputation; complete subject pairs only; unexpected missing/invalid metadata stops',seed=20260921,network_retrains=0,original_result_exposure='Official study summary includes known mitochondrial effects; new reanalysis outcomes not seen; not prospective validation',source_sha256={str(p.relative_to(ROOT)):sha(p) for p in [OUT/'GSE14901_series_matrix.txt.gz',OUT/'GPL570.annot.gz',OUT/'GSE14901_sample_manifest.csv']})
(ROOT/'config/EXTERNAL_ANALYSIS_LOCK.json').write_text(json.dumps(lock,indent=2),encoding='utf-8')
(ROOT/'audit/annotation_external_downloads.json').write_text(json.dumps(LOG,indent=2),encoding='utf-8')
print(json.dumps(audit,indent=2),flush=True)
