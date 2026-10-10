"""Prepare public count matrices and metadata only; no DE/association before lock."""
from pathlib import Path
import csv, gzip, json, hashlib, shutil, re, datetime
import numpy as np
import pandas as pd

from muscle_paths import run_root
ROOT=run_root()
import os
CACHE=Path(os.environ.get('C2C12_PUBLIC_CACHE',str(ROOT/'data/public/raw')))
RAW=ROOT/'data/public/raw'; OUT=ROOT/'data/public/prepared'; AUDIT=ROOT/'audit'
for p in [RAW,OUT,AUDIT]:p.mkdir(parents=True,exist_ok=True)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
files=['GSE111017_series_matrix.txt.gz','GSE167186-GPL20301_series_matrix.txt.gz','GSE167186-GPL24676_series_matrix.txt.gz','GSE167186_SimplifiedMetadataSheet.xlsx','GSE167186_counts.csv.gz']
files += [f'GSE{n}_allSamplesCounts_htseqcov1_{k}_forGEO.csv.gz' for n,k in [('111006','hss'),('111010','jss'),('111016','sss')]]
manifest=[]
for f in files:
 src=CACHE/f; dst=RAW/f
 if dst.exists(): assert digest(src)==digest(dst),f
 else: shutil.copyfile(src,dst)
 manifest.append(dict(file=str(dst.relative_to(ROOT)),source=str(src),sha256=digest(dst),bytes=dst.stat().st_size,status='REUSED_PUBLIC_CACHE'))
(AUDIT/'public_cache_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
def read_samples(name):
 rows=list(csv.reader(gzip.open(RAW/name,'rt',encoding='utf-8'),delimiter='\t'))
 rows=[r for r in rows if r and r[0].startswith('!Sample')]
 n=len(next(r for r in rows if r[0]=='!Sample_geo_accession'))-1
 out=[]
 for i in range(n):
  d={}
  for r in rows:
   key=r[0].removeprefix('!Sample_'); val=r[i+1]
   if key=='characteristics_ch1':
    if ': ' in val:
     k,v=val.split(': ',1);d[k.lower()]=v
   elif key in ['title','geo_accession','source_name_ch1','platform_id','organism_ch1']:d[key]=val
  out.append(d)
 return pd.DataFrame(out)
a=read_samples('GSE111017_series_matrix.txt.gz'); a['cohort']=a.title.str.extract(r'\[(.+)\]')[0].str.upper()
a['count_column']=a.title.str.replace(r' \[.+\]','',regex=True)
a['sample_id']=a.geo_accession; a['subject_id']=a.geo_accession
a['group']=a['sarcopenia status'].map({'yes':'Impaired','no':'Reference'})
a['age']=pd.to_numeric(a['age (yr)']);a['sex_source']='GEO_sample_metadata'
a['batch']='UNKNOWN'; a['independence']='one_GSM_one_biopsy_per_subject_as_study_design; no_technical_duplicates_reported'
a['primary_eligible']=True; a['exclusion_reason']=''
qcbook=ROOT/'docs/evidence_public/41467_2019_13694_MOESM3_ESM.xlsx'
if not qcbook.exists():raise FileNotFoundError('Official 2019 Supplementary Dataset 1 is required for recorded QC exclusions')
for c in ['HSS','JSS','SSS']:
 q=pd.read_excel(qcbook,sheet_name=c)
 for _,qr in q.iterrows():
  mask=a.cohort.eq(c)&a.count_column.eq(qr['Sample'])
  assert mask.sum()==1
  for source,target in [('Total number of reads','qc_total_reads'),('Number of uniquely mapped reads','qc_unique_reads'),('Fraction of uniquely mapped reads','qc_unique_fraction')]:a.loc[mask,target]=qr[source]
  note=str(qr.get('Unnamed: 4',''))
  if note.startswith('sample excluded'):
   a.loc[mask,'primary_eligible']=False;a.loc[mask,'exclusion_reason']='ORIGINAL_STUDY_RECORDED_QC_EXCLUSION: '+note
a['age_source_unit']='GEO_age_(yr); years'
a.to_csv(OUT/'GSE111017_all_samples.csv',index=False)
b=read_samples('GSE167186-GPL20301_series_matrix.txt.gz'); b['cohort']='PEREZ';b['count_column']=b.title
b['sample_id']=b.geo_accession;b['subject_id']=b.title
b['source_group']=b.group;b['group']=b.group.map({'Sarcopenia':'Impaired','Old Healthy':'Reference','Young Healthy':'Young','UNCLASSIFIED':'UNCLASSIFIED'})
b['age']=pd.to_numeric(b['age'],errors='coerce')
b['sex']=np.where(b.group.eq('UNCLASSIFIED'),'UNKNOWN','male');b['sex_source']=np.where(b.group.eq('UNCLASSIFIED'),'not_imputed','paper_cohort_statement_mapped_72_classified_bulk_samples')
b['batch']='UNKNOWN';b['independence']='one_GSM_one_bulk_biopsy_per_subject_as_study_design; no_technical_duplicates_reported'
b['age_source_unit']='GEO_age; years per paper'
b['biodex_peak_torque_unit_audit']='GEO_kg_conflicts_with_paper_Nm; exact_group_summary_match_supports_Nm; not_primary_functional_endpoint'
b['functional_grouping_independence']='NOT_INDEPENDENT; author_definition_uses_function; exact_thresholds_not_recoverable'
b['primary_eligible']=b.group.isin(['Reference','Impaired'])
b['exclusion_reason']=b.group.map({'Young':'secondary_age_description_only','UNCLASSIFIED':'official_GEO_UNCLASSIFIED_no_group_assigned','Impaired':'','Reference':''})
b.to_csv(OUT/'PEREZ_all_samples.csv',index=False)
summaries=[]
mapping={'HSS':('111006','hss'),'JSS':('111010','jss'),'SSS':('111016','sss'),'PEREZ':None}
for cohort,pair in mapping.items():
 meta=(a[a.cohort.eq(cohort)].copy() if pair else b.copy())
 file=f'GSE{pair[0]}_allSamplesCounts_htseqcov1_{pair[1]}_forGEO.csv.gz' if pair else 'GSE167186_counts.csv.gz'
 counts=pd.read_csv(RAW/file,index_col=0)
 assert len(counts.columns)==len(meta) and set(counts.columns)==set(meta.count_column)
 counts=counts.loc[:,meta.count_column]
 values=counts.to_numpy(dtype=float)
 assert np.isfinite(values).all() and (values>=0).all() and np.equal(values,np.floor(values)).all()
 duplicate_ids=int(counts.index.duplicated().sum());null_ids=int(counts.index.isna().sum())
 # Preserve original gene rows here. Filtering and symbol aggregation are frozen before analysis.
 counts.to_csv(OUT/f'{cohort}_counts.csv.gz',compression='gzip',index_label='gene_id')
 meta.to_csv(OUT/f'{cohort}_sample_manifest.csv',index=False)
 primary=meta[meta.primary_eligible]
 grp=[]
 for g,sub in meta.groupby('group'):
  grp.append(dict(group=g,n=len(sub),age_min=sub.age.min(),age_max=sub.age.max(),age_mean=sub.age.mean(),age_missing=int(sub.age.isna().sum())))
 lo=max(primary.groupby('group').age.min());hi=min(primary.groupby('group').age.max())
 summaries.append(dict(cohort=cohort,n_records=len(meta),n_primary=len(primary),n_genes=len(counts),duplicate_gene_ids=duplicate_ids,null_gene_ids=null_ids,
  all_integer=True,non_gene_summary_rows=int(counts.index.str.startswith('__').sum()),library_size_including_summary_rows_min=float(values.sum(axis=0).min()),library_size_including_summary_rows_max=float(values.sum(axis=0).max()),
  counts_source='STAR_HTSeq_union_reverse_q10_GRCh38p2' if pair else 'STAR_featureCounts_GRCh38',
  group_summary=grp,primary_group_counts=primary.groupby('group').size().to_dict(),primary_age_overlap=[lo,hi],available_covariates=['age'],sex='male; UNKNOWN for unclassified',batch='UNKNOWN',
  metadata_columns=meta.columns.tolist()))
(AUDIT/'public_cohort_summary.json').write_text(json.dumps(summaries,indent=2,default=float),encoding='utf-8')
pd.concat([a,b],ignore_index=True).to_csv(OUT/'all_sample_manifest.csv',index=False)
b[b.group.eq('UNCLASSIFIED')].to_csv(AUDIT/'public_GSE167186_unclassified.csv',index=False)
print(json.dumps(summaries,indent=2,default=float))
