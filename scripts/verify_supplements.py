"""Bounded independent numerical verification and reuse of the archived diagnostic.

This entry never refits expression, selects genes, bootstraps, or changes scores.
It reads the immutable original V3 source and writes only to this BRIEF_RUN.
"""
from pathlib import Path
import hashlib
import itertools
import json
import shutil
import zipfile
import numpy as np
import pandas as pd
from scipy import optimize, stats

import os
CODE = Path(__file__).resolve().parents[1]
RUN = Path(os.environ['C2C12_BRIEF_RUN_ROOT']).resolve()
ROOT = RUN.parent
SRC = Path(json.loads((RUN/'audit/INPUT_PROVENANCE.json').read_text())['source_root'])
CHECKS=[]
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def check(name, value, detail=''):
    CHECKS.append(dict(check=name,passed=bool(value),detail=str(detail)))
def close(name, observed, expected, atol=1e-7, rtol=1e-6):
    check(name,np.allclose(observed,expected,atol=atol,rtol=rtol,equal_nan=True),
          f'observed={observed}; expected={expected}')

def independent_meta(y,se,method,test):
    y=np.asarray(y,float); v=np.asarray(se,float)**2; k=len(y)
    def objective(tau):
        vv=v+tau; w=1/vv; b=np.sum(w*y)/sum(w)
        return .5*(np.log(vv).sum()+np.log(w.sum())+np.sum(w*(y-b)**2))
    tau=0.
    if method=='REML':
        fit=optimize.minimize_scalar(objective,bounds=(0,max(1.,np.var(y)*10)),
            method='bounded',options={'xatol':1e-13})
        if objective(fit.x)<objective(0.): tau=float(fit.x)
    w=1/(v+tau); b=float(np.sum(w*y)/sum(w)); rawse=np.sqrt(1/sum(w))
    qhk=float(np.sum(w*(y-b)**2)/(k-1))
    factor=max(1.,qhk) if test=='adhoc' else qhk if test=='knha' else 1.
    err=rawse*np.sqrt(factor)
    dist=stats.norm if test=='z' else stats.t(k-1)
    crit=dist.ppf(.975); p=2*dist.sf(abs(b/err))
    wf=1/v; bf=np.sum(wf*y)/sum(wf); Q=float(np.sum(wf*(y-bf)**2))
    vt=(k-1)*sum(wf)/(sum(wf)**2-np.sum(wf**2))
    res=dict(beta=b,SE=err,CI_low=b-crit*err,CI_high=b+crit*err,
             PValue=p,tau2=tau,I2=100*tau/(tau+vt),Q=Q,Q_p=stats.chi2.sf(Q,k-1))
    if method!='EE':
        res.update(PI_low=b-crit*np.sqrt(tau+err**2),PI_high=b+crit*np.sqrt(tau+err**2))
    return res

def main():
    for d in ['analysis','audit','results','logs','reports']:(RUN/d).mkdir(exist_ok=True)
    base=pd.read_csv(RUN/'results/baseline_reproduction.csv')
    strict=pd.read_csv(RUN/'results/strict_reference_effects.csv')
    scores=pd.read_csv(SRC/'results/integration/D_to_H_program_sample_scores.csv')
    close('BH4_independent_scipy',stats.false_discovery_control(base.PValue),base.FDR_4,atol=1e-13)
    ok=strict.status.eq('EVALUATED')
    close('BH2_independent_scipy',stats.false_discovery_control(strict.loc[ok,'PValue']),strict.loc[ok,'FDR_strict_2'],atol=1e-13)
    models=pd.concat([pd.read_csv(RUN/'results/meta_estimates.csv'),pd.read_csv(RUN/'results/meta_leave_one_out.csv')],ignore_index=True)
    manual=[]
    for _,row in models.iterrows():
        b=base.set_index('cohort').loc[row.cohorts.split(';')]
        est=independent_meta(b.beta,b.SE,row.method,row.test)
        for field,val in est.items(): close(f'meta_independent:{row.scope}:{row.omitted}:{row.test}:{field}',val,row[field],atol=2e-7,rtol=2e-6)
        manual.append(dict(scope=row.scope,omitted=row.omitted,method=row.method,test=row.test,**est))
    pd.DataFrame(manual).to_csv(RUN/'audit/meta_independent_scipy.csv',index=False)
    # Identity and overlap auditing cannot determine unreported shared method bias.
    overlap=[]
    for a,b in itertools.combinations(['HSS','JSS','SSS','PEREZ'],2):
        for key in ['sample_id','subject_id','geo_accession']:
            shared=set(scores.loc[scores.cohort.eq(a),key]) & set(scores.loc[scores.cohort.eq(b),key])
            overlap.append(dict(cohort_a=a,cohort_b=b,identifier=key,n_overlap=len(shared),overlap=';'.join(sorted(shared))))
            check(f'no_cross_cohort_overlap:{a}:{b}:{key}',not shared)
    check('171_unique_human_samples',len(scores)==171 and scores.sample_id.nunique()==171)
    check('171_unique_human_subject_ids',scores.subject_id.nunique()==171)
    pd.DataFrame(overlap).to_csv(RUN/'audit/cohort_identifier_overlap.csv',index=False)
    retained=[]
    exclusions=pd.read_csv(RUN/'results/strict_reference_exclusions.csv')
    for c in ['HSS','JSS']:
        full=scores[scores.cohort.eq(c)].copy()
        flags=full['low muscle mass'].eq('no')&full['low muscle strength and/or low physical performance'].eq('no')
        keep=full.group.eq('Impaired')|(full.group.eq('Reference')&flags)
        kept=full[keep].copy()
        logs=exclusions[exclusions.cohort.eq(c)]
        check(f'exact_strict_members:{c}',set(kept.sample_id)==set(logs.loc[logs.retained,'sample_id']))
        check(f'cases_preserved:{c}',set(kept.loc[kept.group.eq('Impaired'),'sample_id'])==set(full.loc[full.group.eq('Impaired'),'sample_id']))
        kept['score_origin']='UNCHANGED_ORIGINAL_V3_COHORT_Z'
        kept['original_score_z']=full.set_index('sample_id').loc[kept.sample_id,'program_score_z'].to_numpy()
        check(f'bitwise_original_score_preserved:{c}',np.array_equal(kept.program_score_z.to_numpy().view(np.uint64),kept.original_score_z.to_numpy().view(np.uint64)))
        retained.append(kept[['cohort','sample_id','group','age','program_score_z','original_score_z','score_origin']])
        # An independent Frisch-Waugh-Lovell calculation verifies the group coefficient.
        a=kept.age.to_numpy(float); g=kept.group.eq('Impaired').to_numpy(float); y=kept.program_score_z.to_numpy(float)
        Z=np.column_stack([np.ones(len(a)),a]); Q=np.linalg.qr(Z,mode='reduced')[0]
        gy=g-Q@(Q.T@g); yy=y-Q@(Q.T@y); beta=gy@yy/(gy@gy)
        err=yy-beta*gy; se=np.sqrt((err@err)/(len(y)-3)/(gy@gy))
        row=strict[strict.cohort.eq(c)].iloc[0]
        close(f'FWL_beta:{c}',beta,row.beta,atol=1e-12)
        close(f'FWL_SE:{c}',se,row.SE,atol=1e-12)
        close(f'strict_case_N:{c}',sum(g),row.N_case)
        close(f'strict_reference_N:{c}',len(g)-sum(g),row.N_reference)
    pd.concat(retained).to_csv(RUN/'results/strict_reference_retained_scores.csv',index=False)
    # Reuse the supplied diagnostic, connecting exact archived inputs to the original source.
    with zipfile.ZipFile(SRC/'MUSCLE_V3_REVIEW_PACKAGE.zip') as z:
        names=[x for x in z.namelist() if x.endswith('REVIEW_PACKAGE_MANIFEST.json')]
        check('one_original_archive_manifest',len(names)==1)
        manifest=json.loads(z.read(names[0]))
    entries={x['path'].replace('\\','/'):x for x in manifest['files'] if x['status']=='INCLUDED'}
    files=['config/modules_human_symbols.gmt','config/modules_frozen.json',
        'results/integration/human_discovery_module_weights.csv','scripts/integrate_programs.py',
        'config/PUBLIC_ANALYSIS_LOCK.json']
    for c in ['HSS','JSS']:
        files += [f'results/public/{c}/{f}' for f in ['voom_logCPM.csv.gz','sample_manifest.csv','symbol_rows_selected.csv','module_sample_scores.csv','module_score_effects.csv']]
    provenance=[]
    for rel in files:
        current=sha(SRC/rel); expected=entries[rel]['sha256']
        check('diagnostic_archived_input_hash:'+rel,current==expected)
        provenance.append(dict(path=rel,current_sha256=current,archive_sha256=expected,match=current==expected))
    pd.DataFrame(provenance).to_csv(RUN/'audit/stability_reuse_input_hashes.csv',index=False)
    stability=pd.read_csv(ROOT/'reference_audit/numeric/discovery_sign_stability_DIAGNOSTIC.csv')
    w=pd.read_csv(SRC/'results/integration/human_discovery_module_weights.csv').set_index('module').loc[stability.module]
    close('diagnostic_frozen_beta',stability.frozen_beta,w.discovery_beta,atol=1e-12)
    close('diagnostic_frozen_SE',stability.frozen_SE,w.discovery_SE,atol=1e-12)
    close('diagnostic_frozen_sign',stability.frozen_sign,w.weight_sign,atol=0)
    check('diagnostic_2000_valid_all9',len(stability)==9 and stability.n_valid.eq(2000).all())
    check('diagnostic_flip_counts_integer',np.allclose(stability.flip_sign_fraction*2000,np.round(stability.flip_sign_fraction*2000)))
    code=(ROOT/'reference_audit/audit_rebuild.py').read_text(encoding='utf-8')
    check('diagnostic_fixed_seed_source','default_rng(20260921)' in code)
    check('diagnostic_discovery_sampling_source',"draw('HSS')" in code and "draw('JSS')" in code)
    stability['bootstrap_seed']=20260921;stability['bootstrap_n']=2000
    stability['bootstrap_failures']=2000-stability.n_valid
    stability['source']='reference_audit/numeric/discovery_sign_stability_DIAGNOSTIC.csv'
    stability['reuse_status']='REUSED_MATCHED_ARCHIVE_INPUTS_AND_FROZEN_EFFECTS_NOT_RERUN'
    stability.to_csv(RUN/'results/module_direction_stability.csv',index=False)
    diagnostic_dir=RUN/'analysis/reused_diagnostic';diagnostic_dir.mkdir(exist_ok=True)
    for fn in ['audit_rebuild.py','FULL_AUDIT_CN.md','SOURCE_EVIDENCE_CN.md','QA_SUMMARY.json']:
        shutil.copyfile(ROOT/'reference_audit'/fn,diagnostic_dir/fn)
    shutil.copyfile(ROOT/'reference_audit/numeric/discovery_sign_stability_DIAGNOSTIC.csv',diagnostic_dir/'discovery_sign_stability_DIAGNOSTIC.csv')
    # Fixed-signature coverage from stored outcome-free expression row mapping.
    sig=pd.read_csv(SRC/'config/DEX_SIGNATURE_200.csv')
    stored=pd.read_csv(SRC/'results/integration/D_to_H_coverage.csv').set_index('cohort')
    coverage=[];members=[]
    for c in ['HSS','JSS','SSS','PEREZ']:
        sel=pd.read_csv(SRC/f'results/public/{c}/symbol_rows_selected.csv')
        available=sig.human_symbol.isin(sel.symbol);n=int(available.sum())
        close('signature_mapped:'+c,n,stored.loc[c,'mapped'],atol=0)
        coverage.append(dict(cohort=c,program='D_to_H_fixed200',mapped=n,frozen=200,coverage=n/200,
            missing=200-n,status='EVALUABLE' if n>=100 else 'NOT_EVALUABLE',minimum_mapped=100,
            source='frozen_signature_and_archived_symbol_rows_selected',weight_renormalization='original_available_gene_absolute_weight_sum'))
        members += [dict(cohort=c,human_symbol=r.human_symbol,gene_id=r.gene_id,weight=r.weight,available=bool(a)) for (_,r),a in zip(sig.iterrows(),available)]
    pd.DataFrame(coverage).to_csv(RUN/'results/signature_coverage.csv',index=False)
    pd.DataFrame(members).to_csv(RUN/'results/signature_coverage_members.csv',index=False)
    mc=pd.read_csv(SRC/'results/integration/coverage_all_six_contrasts.csv')
    check('DEX_M01_9_not_evaluable',len(mc[(mc.cohort=='DEX')&(mc.module=='M01')&(mc.mapped_size==9)&(~mc.evaluable)])==1)
    mc.to_csv(RUN/'results/module_coverage_all_six_contrasts.csv',index=False)
    roles=[
      dict(analysis='H_to_D_sign_oriented_9_modules',original_priority='V3_PRIMARY',brief_role='unchanged_secondary_context_in_paper_presentation',status='ORIGINAL_RESULT_REUSED',note='HSS/JSS discovery; no direction changes; distinct scoring algorithm from D_to_H'),
      dict(analysis='D_to_H_fixed200_per_cohort',original_priority='V3_SECONDARY',brief_role='focal_paper_question',status='ORIGINAL_RESULT_REPRODUCED_UNCHANGED',note='Age adjusted; BH4 retained; focal writing does not make prospectively primary'),
      dict(analysis='three_cohort_REML_adhoc',original_priority='NOT_IN_V3',brief_role='focal_post_hoc_summary',status='POST_HOC_AFTER_V3_EXPOSURE',note='HSS/JSS/SSS same-study distinct cohorts; PEREZ separate'),
      dict(analysis='HK_EE_LOO_and_mixed4',original_priority='NOT_IN_V3',brief_role='post_hoc_sensitivity_and_description',status='POST_HOC_AFTER_V3_EXPOSURE',note='No method choice by significance; mixed4 not common clinical estimand'),
      dict(analysis='strict_reference_HSS_JSS',original_priority='NOT_IN_V3',brief_role='post_hoc_reference_sensitivity',status='POST_HOC_AFTER_V3_EXPOSURE',note='Nested samples; unchanged original scores; BH2'),
      dict(analysis='discovery_direction_stability',original_priority='PRIOR_POSTHOC_DIAGNOSTIC',brief_role='reused_conditional_diagnostic',status='REUSED_NOT_RERUN',note='Not a new signature, P value, or true direction error probability')]
    pd.DataFrame(roles).to_csv(RUN/'results/analysis_roles.csv',index=False)
    for fn in ['fit_cohort_sensitivities.py','meta_brief.R']:
        shutil.copyfile(CODE/'scripts'/fn,RUN/'analysis'/('executed_source_'+fn))
    check('original_signature_hash_unchanged',sha(SRC/'config/DEX_SIGNATURE_200.csv')=='c6e6ad7aaa7d640ad24c3ab85be3645745bb64a5f085997781875bb6711378fa')
    report=dict(status='PASS' if all(x['passed'] for x in CHECKS) else 'FAIL',checks=len(CHECKS),
        failed=[x for x in CHECKS if not x['passed']],new_bootstrap_runs=0,historical_full_audit_reruns=0,
        counts_are_computational_checks_not_independent_biological_validations=True,
        stability_reuse=dict(bootstrap_seed=20260921,bootstrap_n=2000,valid=2000,
            original_script_sha256=sha(ROOT/'reference_audit/audit_rebuild.py'),
            supplied_diagnostic_sha256=sha(ROOT/'reference_audit/numeric/discovery_sign_stability_DIAGNOSTIC.csv'),
            limitations='Package-provided diagnostic linked to matching archived source inputs and frozen effects; not notarized proof of past execution'),
        mixed4_defensibility='Only descriptive scale-aligned cohort-z associations; phenotype and coverage differ, so no common clinical estimand',
        inference_limits='Intervals conditional on fixed signature and original preprocessing; do not propagate discovery gene selection, private quantification, or cohort standardization uncertainty')
    (RUN/'audit/SUPPLEMENT_VERIFICATION.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    pd.DataFrame(CHECKS).to_csv(RUN/'audit/supplement_verification_checks.csv',index=False)
    (RUN/'results/STATISTICAL_SUMMARY.json').write_text(json.dumps(dict(baseline=base.to_dict('records'),strict=strict.replace({np.nan:None}).to_dict('records'),meta=models.replace({np.nan:None}).to_dict('records'),verification=report),indent=2),encoding='utf-8')
    print(json.dumps(report,indent=2))
    if report['status']!='PASS':raise SystemExit(2)

if __name__=='__main__':main()
