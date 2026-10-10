"""Independent paired-score numerical audit using scipy, without model refitting.
Checks paired-difference estimates against the saved R subject-adjusted results.
"""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib
import pandas as pd,numpy as np
from scipy import stats
R=Path(__file__).resolve().parents[1];O=R/'results/external/GSE14901'
checks=[]
def check(name,v,detail=None):checks.append(dict(check=name,passed=bool(v),detail=detail))
sc=pd.read_csv(O/'module_sample_scores.csv');ef=pd.read_csv(O/'module_score_effects.csv');de=pd.read_csv(O/'all_genes_effects.csv.gz')
lock=json.loads((R/'config/EXTERNAL_ANALYSIS_LOCK.json').read_text())
check('frozen_module_JSON_hash_unchanged',hashlib.sha256((R/'config/modules_frozen.json').read_bytes()).hexdigest()==lock['modules_hash'])
check('frozen_GMT_hash_unchanged',hashlib.sha256((R/'config/modules_human_symbols.gmt').read_bytes()).hexdigest()==lock['modules_gmt_hash'])
check('unique_gene_symbols',not de.symbol.duplicated().any());check('all_20848_gene_results',len(de)==20848)
check('gene_pvalue_and_FDR_ranges',de.PValue.between(0,1).all() and de.FDR.between(0,1).all())
check('gene_ci_contains_effect',((de.CI_low<=de.log2FC)&(de.log2FC<=de.CI_high)).all())
check('gene_effects_finite',np.isfinite(de[['log2FC','SE','CI_low','CI_high','statistic','PValue','FDR']].to_numpy()).all())
check('9_modules_432_scores',len(sc)==432 and sc.module.nunique()==9)
audit=[]
for m,g in sc.groupby('module'):
 p=g.pivot(index='subject_id',columns='group',values='z_score');d=p['14d']-p.Reference
 beta=d.mean();se=d.std(ddof=1)/np.sqrt(len(d));t=beta/se;pv=2*stats.t.sf(abs(t),len(d)-1);critical=stats.t.ppf(.975,len(d)-1)
 expected=np.array([beta,se,beta-critical*se,beta+critical*se,t,pv]);row=ef[(ef.module==m)&(ef.model=='paired_subject')].iloc[0];saved=row[['beta','SE','CI_low','CI_high','statistic','PValue']].to_numpy(float)
 check(m+'_24_unique_complete_pairs',len(p)==24 and p.notna().all().all())
 err=float(abs(expected-saved).max());check(m+'_R_equals_independent_pair_difference',err<1e-10,err)
 audit.append(dict(module=m,beta_pair_difference=beta,SE_pair_difference=se,PValue_pair_difference=pv,max_abs_error=err))
pd.DataFrame(audit).to_csv(R/'audit/annotation_external_independent_pair_check.csv',index=False)
out=dict(created_utc=datetime.now(timezone.utc).isoformat(),n_checks=len(checks),n_passed=sum(c['passed'] for c in checks),checks=checks,method='Independent direct paired differences with scipy Student t, compared with R lm subject fixed-effects; not an independent cohort and not a new tuning step')
(R/'audit/annotation_external_validation.json').write_text(json.dumps(out,indent=2))
print(out['n_passed'], '/',out['n_checks'])
assert all(c['passed'] for c in checks)
