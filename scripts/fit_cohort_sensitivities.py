#!/usr/bin/env python3
"""Reproduce archived age-adjusted effects; optionally add locked strict-reference sensitivity.
Does not refit a signature, renormalize expression, or restandardize any retained score.
"""
from __future__ import annotations
import argparse, hashlib, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT=Path(__file__).resolve().parents[1]
MASS='low muscle mass'
FUNCTION='low muscle strength and/or low physical performance'
COHORTS=['HSS','JSS','SSS','PEREZ']

def bh(values, family_size=None):
    p=np.asarray(values,dtype=float); out=np.full(p.shape,np.nan)
    idx=np.flatnonzero(np.isfinite(p)); m=len(idx) if family_size is None else family_size
    if len(idx)>m: raise ValueError('Declared multiplicity family smaller than tests.')
    if np.any((p[idx]<0)|(p[idx]>1)): raise ValueError('Invalid p value')
    if not len(idx): return out
    order=idx[np.argsort(p[idx],kind='stable')]
    q=np.minimum.accumulate((p[order]*m/np.arange(1,len(order)+1))[::-1])[::-1]
    out[order]=np.minimum(q,1);return out

def fit_age_group(d: pd.DataFrame) -> dict:
    required=['program_score_z','age','group']
    if d[required].isna().any().any(): raise ValueError('Unexpected missing model field: do not silently change N.')
    if not set(d.group.unique()).issubset({'Reference','Impaired'}): raise ValueError('Unexpected group label.')
    y=pd.to_numeric(d.program_score_z,errors='raise').to_numpy(float)
    age=pd.to_numeric(d.age,errors='raise').to_numpy(float)
    case=d.group.eq('Impaired').to_numpy(float)
    if not (np.isfinite(y).all() and np.isfinite(age).all()):raise ValueError('Nonfinite data')
    if len(np.unique(case))!=2:raise ValueError('Both groups required')
    X=np.column_stack([np.ones(len(d)),case,age-age.mean()])
    if np.linalg.matrix_rank(X)!=3 or len(d)<=3:raise ValueError('Singular design or insufficient residual df')
    b=np.linalg.lstsq(X,y,rcond=None)[0]; df=len(d)-3
    residual=y-X@b; sig2=float(residual@residual/df)
    se=float(np.sqrt((np.linalg.inv(X.T@X)*sig2)[1,1]))
    if not np.isfinite(se) or se<=0:raise ValueError('Invalid standard error')
    critical=stats.t.ppf(.975,df); beta=float(b[1])
    return {'beta':beta,'SE':se,'CI_low':beta-critical*se,'CI_high':beta+critical*se,
            'PValue':float(2*stats.t.sf(abs(beta/se),df)),'N':len(d),'df':df,
            'N_case':int(case.sum()),'N_reference':int(len(d)-case.sum()),
            'age_min':float(age.min()),'age_max':float(age.max())}

def explicit_no(x) -> bool:
    if pd.isna(x): return False
    return str(x).strip().casefold()=='no'

def strict_reference(d: pd.DataFrame) -> tuple[pd.DataFrame,pd.DataFrame]:
    if MASS not in d or FUNCTION not in d: raise ValueError('Missing strict-reference fields')
    keep=(d.group=='Impaired') | ((d.group=='Reference') & d[MASS].map(explicit_no) & d[FUNCTION].map(explicit_no))
    reason=[]
    for _,row in d.iterrows():
        if row.group=='Impaired': reason.append('RETAIN_ORIGINAL_CASE')
        elif explicit_no(row[MASS]) and explicit_no(row[FUNCTION]): reason.append('RETAIN_EXPLICIT_NORMAL_REFERENCE')
        elif pd.isna(row[MASS]) or pd.isna(row[FUNCTION]): reason.append('EXCLUDE_REFERENCE_MISSING_FLAGS')
        else: reason.append('EXCLUDE_REFERENCE_NOT_EXPLICITLY_NORMAL_BOTH_FLAGS')
    log=d[['cohort','sample_id','group',MASS,FUNCTION]].copy()
    log['retained']=keep.to_numpy();log['reason']=reason
    selected=d.loc[keep].copy()
    # Do not recompute the score or its standardization on this smaller subset.
    if not np.array_equal(selected.program_score_z.to_numpy(), d.loc[keep,'program_score_z'].to_numpy()):
        raise AssertionError('A retained score changed')
    return selected,log

def sha256(p: Path) -> str:return hashlib.sha256(p.read_bytes()).hexdigest()

def ensure_lock(out: Path) -> tuple[Path,dict]:
    lock=json.loads((out/'ANALYSIS_ADDENDUM_LOCK.json').read_text(encoding='utf-8'))
    provenance=json.loads((out/'audit/INPUT_PROVENANCE.json').read_text(encoding='utf-8'))
    source=Path(provenance['source_root'])
    for rel,h in lock['fingerprint']['source_hashes'].items():
        if sha256(source/rel)!=h:raise ValueError(f'Input hash changed: {rel}')
    for rel,h in lock['fingerprint']['plan_hashes'].items():
        if sha256(ROOT/rel)!=h:raise ValueError(f'Locked plan/script changed: {rel}')
    return source,lock

def main() -> int:
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run-root',default='BRIEF_RUN')
    p.add_argument('--baseline-only',action='store_true')
    args=p.parse_args(); out=Path(args.run_root)
    if not out.is_absolute():out=ROOT/out
    out=out.resolve()
    # Path adapter: isolated run roots may be outside the code repository.
    if out==ROOT or out in ROOT.parents:raise ValueError('Run output must not contain the code repository')
    source,lock=ensure_lock(out)
    d=pd.read_csv(source/'results/integration/D_to_H_program_sample_scores.csv')
    old=pd.read_csv(source/'results/integration/D_to_H_program_effects.csv').set_index('cohort')
    if set(d.cohort)!=set(COHORTS):raise ValueError('Unexpected cohort set')
    if d.duplicated(['cohort','sample_id']).any():raise ValueError('Duplicate sample rows')
    rows=[];checks=[]
    for c in COHORTS:
        e=fit_age_group(d[d.cohort==c]);e.update(cohort=c,analysis_role='ORIGINAL_V3_SECONDARY_UNCHANGED')
        rows.append(e)
        for field in ['beta','SE','CI_low','CI_high','PValue','N','df']:
            passed=bool(np.isclose(e[field],old.loc[c,field],rtol=1e-7,atol=1e-9))
            checks.append({'cohort':c,'field':field,'observed':e[field],'archived':old.loc[c,field],'passed':passed})
    base=pd.DataFrame(rows);base['FDR_4']=bh(base.PValue.to_numpy(),4)
    for _,r in base.iterrows():
        checks.append({'cohort':r.cohort,'field':'FDR_4','observed':r.FDR_4,'archived':old.loc[r.cohort,'FDR_4'],
            'passed':bool(np.isclose(r.FDR_4,old.loc[r.cohort,'FDR_4'],rtol=1e-7,atol=1e-9))})
    check=pd.DataFrame(checks);check.to_csv(out/'audit/baseline_checks.csv',index=False)
    if not check.passed.all():raise ValueError('Baseline reproduction failed; do not proceed to added analyses.')
    base.to_csv(out/'results/baseline_reproduction.csv',index=False)
    if args.baseline_only:
        print(json.dumps({'status':'BASELINE_REPRODUCED','checks':len(check),'added_analyses_run':False}))
        return 0
    strict=[];logs=[]
    for c in COHORTS:
        dd=d[d.cohort==c].copy()
        if c not in ['HSS','JSS']:
            strict.append({'cohort':c,'status':'NOT_EVALUABLE','reason':'Matching original individual low-mass/low-function flags unavailable; no imputation',
                           'analysis_role':'POST_HOC_REFERENCE_SENSITIVITY'})
            continue
        dd,log=strict_reference(dd);logs.append(log)
        e=fit_age_group(dd);e.update(cohort=c,status='EVALUATED',analysis_role='POST_HOC_REFERENCE_SENSITIVITY',
            delta_beta_descriptive=e['beta']-float(base.loc[base.cohort==c,'beta'].iloc[0]),
            score_scale='UNCHANGED_V3_COHORT_Z', case_count_unchanged=int(dd.group.eq('Impaired').sum())==int((d[d.cohort==c].group=='Impaired').sum()))
        if not e['case_count_unchanged']:raise AssertionError('Strict reference changed cases')
        strict.append(e)
    result=pd.DataFrame(strict);result['FDR_strict_2']=bh(pd.to_numeric(result.PValue,errors='coerce'),2)
    result.to_csv(out/'results/strict_reference_effects.csv',index=False)
    pd.concat(logs,ignore_index=True).to_csv(out/'results/strict_reference_exclusions.csv',index=False)
    casechecks={c:int(sum(d[d.cohort==c].group=='Impaired')) for c in COHORTS}
    (out/'audit/cohort_supplement_execution.json').write_text(json.dumps({
        'status':'EXECUTED','original_secondary_effects_unchanged':True,'strict_reference_cohorts':['HSS','JSS'],
        'new_test_family':2,'original_case_counts':casechecks,'new_results_are_post_hoc':True,
        'no_score_restandardization':True,'source_selection_uncertainty_propagated':False},indent=2),encoding='utf-8')
    print(json.dumps({'status':'COHORT_SUPPLEMENTS_COMPLETE','output':str(out),'post_hoc':True}))
    return 0

if __name__=='__main__':
    try:sys.exit(main())
    except (OSError,ValueError,KeyError,AssertionError) as e:
        print(f'COHORT_ANALYSIS_BLOCKED: {e}',file=sys.stderr);sys.exit(2)
