"""Assemble submission-facing CSV supplements from frozen real results only."""
from pathlib import Path
import hashlib
import json
import re
import zipfile
import pandas as pd
import numpy as np

import os
R=Path(os.environ['C2C12_BRIEF_RUN_ROOT']).resolve()
S=Path(json.loads((R/'audit/INPUT_PROVENANCE.json').read_text())['source_root'])
O=R/'supplementary/tables'; O.mkdir(parents=True,exist_ok=True)
index=[]
def add(filename, table, group, title, source, caution):
    if isinstance(table,Path):table=pd.read_csv(table)
    # Paths are private provenance, not submitted table contents.
    text=table.to_csv(index=False)
    if re.search(r'(?<![A-Za-z])[A-Za-z]:[\\/]',text):
        raise ValueError('Local absolute path in '+filename)
    if re.search(r'(?i)(?:@gmail\.|@hotmail\.|@outlook\.|password\s*[=:]|api[_-]?key\s*[=:])',text):
        raise ValueError('Unexpected contact or credential-like content in '+filename)
    (O/filename).write_text(text,encoding='utf-8')
    index.append(dict(table=group,file=filename,title=title,rows=len(table),source_class=source,interpretation=caution))

add('S1_original_D_to_H.csv',R/'results/baseline_reproduction.csv','S1','Original four DEX-to-human associations and unchanged BH4','V3 reproduced','Original secondary route; ordinary age-adjusted t intervals; not prediction')
add('S2a_strict_reference_effects.csv',R/'results/strict_reference_effects.csv','S2','Strict reference effects with BH2 and non-evaluable registry','Post hoc supplement','All original cases and scores preserved; nested samples, not independent replication')
add('S2b_strict_reference_exclusions.csv',R/'results/strict_reference_exclusions.csv','S2','Participant-level strict-reference decisions','Post hoc supplement','Public GEO identifiers; explicit original flags only')
add('S2c_retained_original_scores.csv',R/'results/strict_reference_retained_scores.csv','S2','Retained scores and unchanged original score values','Post hoc verification','No subset restandardization or weight change')
add('S2d_age_distributions.csv',R/'results/reference_sensitivity_age_distributions.csv','S2','Original and strict sample age distributions by group','Post hoc description','No baseline significance testing')
add('S3_all_meta_estimates.csv',R/'results/meta_estimates.csv','S3','All fixed meta methods including mixed-phenotype illustration','Post hoc supplement','Three-cohort REML adhoc is focal; mixed four is not a common clinical estimand')
add('S4_leave_one_cohort_out.csv',R/'results/meta_leave_one_out.csv','S4','Three-cohort leave-one-cohort-out influence descriptions','Post hoc supplement','k=2, one t degree of freedom; no remained-significant criterion')
add('S5_fixed_signature_200.csv',S/'config/DEX_SIGNATURE_200.csv','S5','Complete frozen 200-gene signature and original weights','V3 frozen before original public associations','Selected on private Wald statistic; equal absolute signed weights; no new selection')
add('S6a_signature_coverage.csv',R/'results/signature_coverage.csv','S6','Fixed signature coverage by cohort','Verified V3 coverage','Available genes renormalized in original score; unequal coverage limits comparability')
add('S6b_signature_member_availability.csv',R/'results/signature_coverage_members.csv','S6','Per-gene availability of the fixed signature','Verified V3 coverage','Unavailable is not zero expression or a null effect')
add('S6c_module_coverage.csv',R/'results/module_coverage_all_six_contrasts.csv','S6','All nine modules across six contrasts','V3 original coverage','DEX M01 with nine genes and PEREZ M06/C01 remain not evaluable')
st=pd.read_csv(R/'results/module_direction_stability.csv').drop(columns=['source'])
add('S6d_direction_stability.csv',st,'S6','All nine discovery direction diagnostics','Prior diagnostic reused after source checks','2000 stratified HSS/JSS bootstraps; empirical flips not P values; no weight revision')
mf=json.loads((S/'config/modules_frozen.json').read_text())
module_rows=[];members=[]
for x in mf['modules']:
    module_rows.append(dict(module=x['id'],GO_ID=x['go_id'],name=x['name'],concept=x.get('concept'),
        frozen_members=len(x['members_human_symbols']),GO_release='2026-09-20',annotation_timestamp='2026-07-28 10:08',Ensembl_release=116,
        included_in_human_composite=True,minimum_mapped=10,minimum_fraction=.5,maximum_frozen_size=500))
    members += [dict(module=x['id'],human_symbol=g) for g in x['members_human_symbols']]
add('S6e_module_definitions.csv',pd.DataFrame(module_rows),'S6','Frozen module definitions and annotation versions','V3 official annotation','Drug response, stress, and differentiation were included, not removed controls')
add('S6f_module_members.csv',pd.DataFrame(members),'S6','Full frozen human module members','V3 official annotation','Full human module is coverage denominator; memberships can overlap')
add('S6g_discovery_weights.csv',S/'results/integration/human_discovery_module_weights.csv','S6','Original inverse-variance discovery effects and frozen signs','V3 original primary route','HSS/JSS discovery is not holdout validation')
ht=pd.read_csv(S/'results/integration/H_to_D_program_effects.csv')
ht['analysis_role']=np.where(ht.cohort.isin(['HSS','JSS']),'DISCOVERY_NOT_VALIDATION','UNCHANGED_TARGET_ASSOCIATION')
ht['independent_units']=np.where(ht.cohort.eq('GSE14901'),24,ht.N)
ht['P_value_family']='unadjusted_descriptive_composite_P_not_D_to_H_BH4'
add('S7a_human_program_transfer.csv',ht,'S7','Unchanged human-derived composite effects including discovery labels','V3 original primary route','Algorithms differ from DEX gene signature; 48 immobilization observations are 24 pairs')
add('S7b_private_candidate_panel.csv',S/'results/private/candidate_panel.csv','S7','Unchanged private candidate reporting panel','V3 limited-evidence estimated counts','RNA only; Fkbp5 stored P=0 is numerical underflow; Atp2a2 non-significance and S100a4 downregulation retained')
add('S7c_private_candidate_sensitivities.csv',S/'results/private/candidate_integrated_sensitivity.csv','S7','Archived candidate sensitivity results','V3 reused, not refitted','Missing sample-specific effective lengths not corrected by changing software')
add('S7d_private_sample_QC.csv',S/'results/private/sample_qc.csv','S7','Six-sample archived library and normalization summaries','V3 original processed QC','Not proof of independent cultures, no batch effect, or valid length correction')
sm=pd.read_csv(S/'results/private/sample_manifest.csv')
cols=['sample','group','organism','material','dose_uM','DEX_duration_h','biological_replicate_claim','independence_evidence','pairing','batch','vehicle','differentiation_days','serum','RNA_extraction_batch','library_prep_strategy','strandedness','reference_annotation','quantifier','included']
add('S7e_private_sample_metadata.csv',sm[cols],'S7','Six-sample metadata and unresolved experimental fields','V3 source manifest','Reported independent cultures not primary-record verified; UNKNOWN means unavailable')
for code,fn,label in [('f','camera_global54.csv','camera competitive module tests'),('g','mroast_global54.csv','mroast sensitivity module tests'),('h','module_score_effects_global54.csv','Module score group effects')]:
    add(f'S7{code}_{fn}',S/'results/integration'/fn,'S7',label+' with original BH54','V3 original unchanged','Non-evaluable slots retained in original family; no new module selection')
add('S7i_analysis_roles.csv',R/'results/analysis_roles.csv','S7','Original priorities and current display roles','V3 roles plus post hoc addendum','DEX-to-human was originally secondary despite present manuscript emphasis')
public=json.loads((S/'config/PUBLIC_ANALYSIS_LOCK.json').read_text())
private=json.loads((S/'config/PRIVATE_DE_PLAN_LOCK.json').read_text())
brief=json.loads((R/'ANALYSIS_ADDENDUM_LOCK.json').read_text())
timeline=pd.DataFrame([
 dict(stage='PRIVATE_V3_LOCK',recorded_utc=private['lock_time_utc'],exposure='Private previous results already exposed',meaning='Local lock before V3 private refits; not preregistration'),
 dict(stage='PUBLIC_V3_LOCK',recorded_utc=public['locked_utc'],exposure='Private findings and published human results already known; new public associations not yet computed',meaning='Fixed modules and 200-gene weights before original new public association output'),
 dict(stage='PRIOR_DIRECTION_DIAGNOSTIC',recorded_utc='2026-09-21; exact time not certified',exposure='V3 results already known',meaning='Post hoc HSS/JSS-only stability; no score replacement'),
 dict(stage='BRIEF_ADDENDUM_LOCK',recorded_utc=brief['created_utc'],exposure='V3 results and prior diagnostic already seen',meaning='POST_HOC_AFTER_V3_EXPOSURE_NOT_PREREGISTRATION; fixed before current new summaries'),
 dict(stage='CURRENT_SUPPLEMENT',recorded_utc='2026-09-21; execution recorded after commands completed',exposure='Original results retained',meaning='Baseline reproduced; strict and fixed meta completed; diagnostic reused without rerun')])
add('S7j_exposure_timeline.csv',timeline,'S7','Analysis exposure and local lock sequence','Recorded local provenance','Local chronology is not independently certified timestamp proof')
va=json.loads((S/'audit/private_vendor_audit.json').read_text(encoding='utf-8'))
metadata=json.loads((R/'audit/private_metadata_recheck.json').read_text(encoding='utf-8'))
provenance=[]
for ix,x in enumerate(va['sources'],1):
    provenance.append(dict(source_id=f'vendor_source_{ix}',file_name=Path(x['path'].replace('\\','/')).name,
        bytes=x['bytes'],sha256=x['sha256'],evidence_scope='Original supplier source preserved privately; no raw file included'))
add('S7k_QC_source_provenance.csv',pd.DataFrame(provenance),'S7','Supplier source identifiers and SHA256 without local paths','V3 original source audit','Evidence identity only; sequencing steps not rerun')
status=pd.DataFrame([
 dict(item='Count source',status='VERIFIED_GENE_ESTIMATES_SEPARATE_FROM_FPKM',meaning='Vendor six-sample counts match archived six-sample counts'),
 dict(item='Transcript quantification',status='NOT_FOUND_IN_AUTHORIZED_ROOTS',meaning='No quant.sf recovered; no automatic requantification'),
 dict(item='Sample-specific effective length',status='UNAVAILABLE',meaning='No length offset; fixed gene width is not a substitute'),
 dict(item='Culture independence',status='AUTHOR_CONFIRM',meaning='Reported in prior summary; primary lab records unavailable'),
 dict(item='Batch and vehicle',status='AUTHOR_CONFIRM',meaning='Unknown is not evidence of absence'),
 dict(item='Private sequence deposition',status='AUTHOR_CONFIRM',meaning='No accession invented and no upload performed'),
 dict(item='This search scope',status='BOUNDED_READ_ONLY',meaning=f"Inventoried authorized directories with {sum(x['files_inventoried'] for x in metadata['roots'])} files; not entire disk")])
add('S7l_technical_limitations.csv',status,'S7','Bounded technical provenance and outstanding records','Current source recheck','Submission requires author confirmation and deposition resolution')
add('S7m_private_six_sample_vendor_qc.csv',R/'results/private_six_sample_vendor_qc.csv','S7','Six-sample supplier sequencing QC','Current read-only source recheck','Supplier-reported read quality; not independently regenerated from FASTQ')
add('S7n_private_six_sample_vendor_mapping.csv',R/'results/private_six_sample_vendor_mapping.csv','S7','Six-sample supplier mapping summaries','Current read-only source recheck','Supplier-reported mapping; not proof of culture independence or valid gene-level length correction')
pd.DataFrame(index).to_csv(R/'supplementary/SUPPLEMENTARY_TABLE_INDEX.csv',index=False)
pd.DataFrame(index).to_csv(O/'SUPPLEMENTARY_TABLE_INDEX.csv',index=False)
manifest=[]
for p in sorted(O.glob('*.csv')):
    manifest.append(dict(file=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
(O/'MANIFEST.json').write_text(json.dumps(dict(files=manifest,privacy_scan='No local absolute paths; no private raw sequences or unrelated contacts',analysis='Frozen originals and bounded post hoc results; no new models'),indent=2),encoding='utf-8')
dest=R/'supplementary/Supplementary_Tables.zip'
with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(O.iterdir()):z.write(p,arcname=p.name)
with zipfile.ZipFile(dest) as z:
    assert z.testzip() is None
    for x in manifest:assert hashlib.sha256(z.read(x['file'])).hexdigest()==x['sha256']
(R/'audit/SUPPLEMENTARY_TABLE_QA.json').write_text(json.dumps(dict(status='PASS',indexed_tables=len(index),csv_files=len(manifest),zip_CRC_passed=True,zip_manifest_hashes_passed=True,no_absolute_paths=True,no_private_raw_or_contacts=True),indent=2),encoding='utf-8')
print(json.dumps(dict(status='SUPPLEMENTARY_TABLES_COMPLETE',indexed_tables=len(index),csv_files=len(manifest),zip=str(dest))))
