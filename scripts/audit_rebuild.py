#!/usr/bin/env python3
"""Independent read-only V3 audit, from archived expression/annotation to scores.
Does not fit DESeq2/voom/camera/mroast or access the original raw inputs.
Run: python audit_rebuild.py --input EXTRACTED_PACKAGE --output NEW_AUDIT_DIR
"""
from __future__ import annotations
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
import argparse, ast, hashlib, itertools, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats, optimize


def sha(p: Path) -> str: return hashlib.sha256(p.read_bytes()).hexdigest()
def zscore(a):
    a=np.asarray(a,float)
    return (a-a.mean(axis=0))/a.std(axis=0,ddof=1)
def bh(p, total=None):
    p=np.asarray(p,float); out=np.full(p.shape,np.nan); good=np.flatnonzero(np.isfinite(p))
    order=good[np.argsort(p[good])]; n=total if total is not None else len(good)
    out[order]=np.minimum(1,np.minimum.accumulate((p[order]*n/np.arange(1,len(order)+1))[::-1])[::-1])
    return out

def regress(y, case, age=None, subjects=None):
    y=np.asarray(y,float); case=np.asarray(case,float)
    X=np.column_stack((np.ones(len(y)),case))
    if age is not None:
        age=np.asarray(age,float); X=np.column_stack((X,age-age.mean()))
    if subjects is not None:
        X=np.column_stack((X,pd.get_dummies(np.asarray(subjects),drop_first=True,dtype=float).to_numpy()))
    keep=np.isfinite(y)&np.isfinite(X).all(axis=1); X=X[keep]; y=y[keep]
    rank=np.linalg.matrix_rank(X); df=len(y)-rank
    if rank != X.shape[1] or df <= 0: raise ValueError('Rank deficient regression')
    inv=np.linalg.inv(X.T@X); beta=inv@X.T@y; resid=y-X@beta
    se=np.sqrt((resid@resid)/df*inv[1,1]); crit=stats.t.ppf(.975,df)
    return dict(beta=beta[1],SE=se,CI_low=beta[1]-crit*se,CI_high=beta[1]+crit*se,PValue=2*stats.t.sf(abs(beta[1]/se),df),N=len(y),df=df)

def main():
    a=argparse.ArgumentParser();a.add_argument('--input',type=Path,required=True);a.add_argument('--output',type=Path,required=True);a.add_argument('--bootstrap',type=int,default=2000);args=a.parse_args()
    r=args.input.resolve();out=args.output.resolve()
    if out==r or out.is_relative_to(r):raise ValueError('Output must be outside immutable input')
    out.mkdir(parents=True,exist_ok=True); checks=[]; table=[]; matrices={}; metadata={}; ranks_by={}; memberships=[]
    def check(name,passed,detail=''):
        checks.append(dict(check=name,passed=bool(passed),detail=str(detail)))
    def equal(name,x,y,atol=2e-9):
        x=np.asarray(x,float);y=np.asarray(y,float)
        ok=x.shape==y.shape and np.allclose(x,y,rtol=2e-8,atol=atol,equal_nan=True)
        delta=np.nanmax(abs(x-y)) if x.shape==y.shape and np.any(np.isfinite(x-y)) else np.nan
        check(name,ok,f'max_abs_delta={delta}')
    manifest=json.loads((r/'REVIEW_PACKAGE_MANIFEST.json').read_text())
    for row in manifest['files']:
        if row['status']!='INCLUDED':continue
        f=r/row['path'];check('archive:'+row['path'],f.exists() and f.stat().st_size==row['bytes'] and sha(f)==row['sha256'])
    for f in sorted((r/'scripts').glob('*.py')):
        try: ast.parse(f.read_text(encoding='utf-8'));check('python_syntax:'+f.name,True)
        except SyntaxError as e:check('python_syntax:'+f.name,False,str(e))
    locks=[]
    for fn in ['PUBLIC_ANALYSIS_LOCK.json','EXTERNAL_ANALYSIS_LOCK.json','PRIVATE_DE_PLAN_LOCK.json']:
        d=json.loads((r/'config'/fn).read_text())
        for rel,h in d.get('source_hashes',d.get('source_sha256',{})).items():
            p=r/rel.replace('\\','/'); status='MATCH' if p.exists() and sha(p)==h else 'MISMATCH' if p.exists() else 'NOT_PACKAGED'
            locks.append(dict(lock=fn,path=rel,status=status))
            if p.exists():check('frozen_input:'+rel,status=='MATCH')
    pd.DataFrame(locks).to_csv(out/'locked_input_status.csv',index=False)
    check('public_lock_self_hash',sha(r/'config/PUBLIC_ANALYSIS_LOCK.json')==(r/'config/PUBLIC_ANALYSIS_LOCK.sha256').read_text().split()[0])
    extlock=json.loads((r/'config/EXTERNAL_ANALYSIS_LOCK.json').read_text())
    check('external_script_frozen_hash',sha(r/'scripts/annotation_external_analyze.R')==extlock['script_sha256'])
    sets={}
    for line in (r/'config/modules_human_symbols.gmt').read_text().splitlines():
        mid,desc,*genes=line.split('\t');sets[mid]=set(genes);check('gmt_unique:'+mid,len(genes)==len(set(genes)))
    frozen=json.loads((r/'config/modules_frozen.json').read_text())
    for m in frozen['modules']:check('module_json_vs_gmt:'+m['id'],sets[m['id']]==set(m['members_human_symbols']))
    orth=pd.read_csv(r/'data/annotation/mouse_human_one_to_one.csv')
    check('orthology_bijection',not orth.mouse_ensembl.duplicated().any() and not orth.human_ensembl.duplicated().any() and orth.orthology_type.eq('ortholog_one2one').all())
    raworth=pd.read_csv(r/'data/annotation/mouse_human_ensembl116_all.tsv',sep='\t').fillna('');raworth.columns=orth.columns
    ro=raworth.drop_duplicates();ro=ro[ro.orthology_type.eq('ortholog_one2one')&ro.human_ensembl.ne('')&ro.mouse_ensembl.ne('')]
    ro=ro[~ro.mouse_ensembl.duplicated(keep=False)&~ro.human_ensembl.duplicated(keep=False)]
    check('orthology_recreated_from_download',set(zip(ro.mouse_ensembl,ro.human_ensembl))==set(zip(orth.mouse_ensembl,orth.human_ensembl)))
    # Rebuild the fixed signature from the full private differential table, not its selected panel.
    private=pd.read_csv(r/'results/private/all_genes_effects.csv.gz')
    expected=private.merge(orth,left_on='gene_id',right_on='mouse_ensembl',validate='one_to_one')
    expected=expected[expected.passed_primary_filter & np.isfinite(expected.stat)].copy();expected['abs_stat']=expected.stat.abs()
    expected=expected.sort_values(['abs_stat','gene_id'],ascending=[False,True]).head(200)
    sig=pd.read_csv(r/'config/DEX_SIGNATURE_200.csv')
    check('DEX_signature_exact200_reselection',expected.gene_id.tolist()==sig.gene_id.tolist())
    equal('DEX_signature_weights',np.sign(expected.stat)/200,sig.weight)
    check('DEX_signature_unique_human_symbols',sig.human_symbol.nunique()==200)
    sources={c:r/'results/public'/c for c in ['HSS','JSS','SSS','PEREZ']}
    sources['DEX']=r/'results/private/modules';sources['GSE14901']=r/'results/external/GSE14901'
    for c,p in sources.items():
        scores=pd.read_csv(p/'module_sample_scores.csv');scores=scores.rename(columns={'sample':'sample_id'})
        meta=scores.drop_duplicates('sample_id').set_index('sample_id')
        if c in ['HSS','JSS','SSS','PEREZ']:
            sm=pd.read_csv(p/'sample_manifest.csv');check('one_subject_per_row:'+c,sm.subject_id.nunique()==len(sm));check('human_male_only:'+c,sm.sex.str.lower().eq('male').all())
            E=pd.read_csv(p/'voom_logCPM.csv.gz');samplecols=sm.count_column.tolist();selected=pd.read_csv(p/'symbol_rows_selected.csv')
        elif c=='DEX':
            sm=pd.DataFrame({'sample_id':['V1','V2','V3','DEX1','DEX2','DEX3'],'count_column':['V1','V2','V3','DEX1','DEX2','DEX3']})
            E=pd.read_csv(p/'voom_logCPM.csv.gz');samplecols=sm.count_column.tolist();selected=pd.read_csv(p/'module_symbol_rows_selected.csv')
            check('private_exact_six_columns',set(E.columns)-{'gene_id','symbol'}==set(samplecols))
        else:
            sm=pd.read_csv(p/'sample_manifest.csv');E=pd.read_csv(p/'log2_MAS5_selected_genes.csv.gz');samplecols=sm.sample_id.tolist();E['symbol']=E.gene_id
            selected=E[['gene_id','symbol']]
            check('external_24_valid_pairs',sm.subject_id.nunique()==24 and len(sm)==48 and sm.groupby('subject_id').group.nunique().eq(2).all())
        if c!='GSE14901':
            oo=E[['gene_id','symbol']].copy();oo['mean']=E[samplecols].mean(axis=1);oo=oo.sort_values(['mean','gene_id'],ascending=[False,True]);oo=oo[oo.symbol.notna()&oo.symbol.ne('')].drop_duplicates('symbol')
            check('outcome_free_symbol_selection:'+c,set(zip(oo.gene_id,oo.symbol))==set(zip(selected.gene_id,selected.symbol)))
            # Archived decimal printing may change ordering of distinct genes with tied means.
            # Selection is a gene-to-symbol mapping; order is not part of the score definition.
            equal('selected_gene_mean:'+c,E.set_index('gene_id').loc[selected.gene_id,samplecols].mean(axis=1),selected.mean_logCPM)
        geneE=E.set_index('gene_id').loc[selected.gene_id,samplecols].copy();geneE.index=selected.symbol
        ranks=(geneE.rank(axis=0,method='average')-.5)/len(geneE);ranks_by[c]=ranks
        storedcov=pd.read_csv(p/'module_coverage.csv').set_index('module')
        mat={}
        for mid,genes in sets.items():
            avail=sorted(genes&set(ranks.index));eligible=len(avail)>=10 and len(avail)/len(genes)>=.5 and len(genes)<=500
            check('coverage:'+c+':'+mid,len(avail)==storedcov.loc[mid,'mapped_size'] and bool(storedcov.loc[mid,'evaluable'])==eligible)
            memberships.extend(dict(cohort=c,module=mid,gene=g) for g in avail)
            if not eligible:continue
            raw=ranks.loc[avail].mean(axis=0).to_numpy();zz=zscore(raw)
            stored=scores[scores.module.eq(mid)].set_index('count_column').loc[samplecols]
            equal('rank_score:'+c+':'+mid,raw,stored.raw_rank_score)
            equal('z_score:'+c+':'+mid,zz,stored.z_score)
            mat[mid]=raw
            md=meta.loc[sm.sample_id];case=md.group.isin(['Impaired','DEX','14d']).astype(float).to_numpy()
            age=md.age.to_numpy() if c in sources and c not in ['DEX','GSE14901'] else None
            subjects=md.subject_id.to_numpy() if c=='GSE14901' else None
            ef=regress(zz,case,age,subjects);ef.update(cohort=c,module=mid);table.append(ef)
            re=pd.read_csv(p/'module_score_effects.csv');pr=re[re.module.eq(mid)&re.model.isin(['age_linear','group','paired_subject'])].iloc[0]
            equal('OLS_effect:'+c+':'+mid,[ef[k] for k in ('beta','SE','CI_low','CI_high','PValue')],pr[['beta','SE','CI_low','CI_high','PValue']])
        matrices[c]=pd.DataFrame(mat,index=sm.sample_id.tolist()).sort_index()
        metadata[c]=meta.loc[matrices[c].index]
    pd.DataFrame(table).to_csv(out/'recomputed_module_effects.csv',index=False)
    pd.DataFrame(memberships).to_csv(out/'measured_module_membership.csv',index=False)
    ef=pd.DataFrame(table); w=[]
    for mid in sets:
        xx=ef[ef.module.eq(mid)&ef.cohort.isin(['HSS','JSS'])];iv=1/xx.SE**2
        b=np.sum(iv*xx.beta)/sum(iv); se=np.sqrt(1/sum(iv));w.append(dict(module=mid,beta=b,SE=se,sign=np.sign(b)))
    ww=pd.DataFrame(w).set_index('module');savedw=pd.read_csv(r/'results/integration/human_discovery_module_weights.csv').set_index('module').loc[ww.index]
    equal('human_discovery_weights_recomputed',ww[['beta','SE','sign']],savedw[['discovery_beta','discovery_SE','weight_sign']])
    hrows=[];drows=[]
    for c,mat in matrices.items():
        mids=list(mat.columns);md=metadata[c];ss=zscore(zscore(mat.to_numpy())@ww.loc[mids,'sign'].to_numpy()/len(mids))
        age=md.age if c not in ['DEX','GSE14901'] else None;sub=md.subject_id if c=='GSE14901' else None
        h=regress(ss,md.group.isin(['Impaired','DEX','14d']),age,sub);h.update(cohort=c,n_modules=len(mids));hrows.append(h)
        st=pd.read_csv(r/'results/integration/H_to_D_program_effects.csv').set_index('cohort').loc[c]
        equal('H_to_D_final:'+c,[h[k] for k in ('beta','SE','CI_low','CI_high','PValue')],st[['beta','SE','CI_low','CI_high','PValue']])
        if c not in ['DEX','GSE14901']:
            ranks=ranks_by[c];sg=sig[sig.human_symbol.isin(ranks.index)];v=sg.weight.to_numpy()@ranks.loc[sg.human_symbol].to_numpy()/sg.weight.abs().sum()
            sm=pd.read_csv(sources[c]/'sample_manifest.csv');de=regress(zscore(v),sm.group.eq('Impaired'),sm.age);de.update(cohort=c,n_mapped=len(sg));drows.append(de)
            sd=pd.read_csv(r/'results/integration/D_to_H_program_effects.csv').set_index('cohort').loc[c]
            equal('D_to_H_final:'+c,[de[k] for k in ('beta','SE','CI_low','CI_high','PValue')],sd[['beta','SE','CI_low','CI_high','PValue']])
    pd.DataFrame(hrows).to_csv(out/'recomputed_H_to_D.csv',index=False);pd.DataFrame(drows).to_csv(out/'recomputed_D_to_H.csv',index=False)
    for fn,col,n in [('camera_global54.csv','FDR_global_54',54),('mroast_global54.csv','FDR_global_54',54),('module_score_effects_global54.csv','FDR_global_54',54),('D_to_H_program_effects.csv','FDR_4',4),('functional_TUG_family10.csv','FDR_10',10)]:
        d=pd.read_csv(r/'results/integration'/fn);equal('BH:'+fn,bh(d.PValue,n),d[col],atol=2e-12)
    # Row-level check of stored differential output, not a refit of RNA-seq models.
    for c in ['HSS','JSS','SSS','PEREZ','GSE14901']:
        d=pd.read_csv(sources[c]/'all_genes_effects.csv.gz');tested=d[d.status.eq('TESTED')]
        equal('gene_BH:'+c,bh(tested.PValue),tested.FDR,atol=2e-12)
        equal('gene_t_ratio:'+c,tested.log2FC/tested.SE,tested.statistic,atol=1e-7)
    equal('private_Wald_ratio',private.log2FoldChange/private.lfcSE,private.stat)
    equal('private_Wald_p',2*stats.norm.sf(abs(private.stat)),private.pvalue,atol=1e-12)
    pp=private[private.padj.notna()];equal('private_BH_nonNA_family',bh(pp.pvalue),pp.padj,atol=2e-12)
    # Exact published geometry uses effect magnitudes, whereas the composite uses signs.
    def multief(c,idx=None,permutation=None):
        mat=matrices[c];md=metadata[c];idx=np.arange(len(md)) if idx is None else np.asarray(idx)
        vals=zscore(mat.to_numpy()[idx]);m=md.iloc[idx];case=m.group.isin(['Impaired','DEX','14d']).astype(float).to_numpy() if permutation is None else permutation
        X=np.column_stack((np.ones(len(m)),case))
        if c not in ['DEX','GSE14901']:X=np.column_stack((X,m.age.to_numpy()-m.age.mean()))
        if c=='GSE14901':
            subjects=m.subject_id.to_numpy() if len(np.unique(idx))==len(idx) else np.repeat(np.arange(len(idx)//2),2)
            X=np.column_stack((X,pd.get_dummies(subjects,drop_first=True,dtype=float).to_numpy()))
        if np.linalg.matrix_rank(X)<X.shape[1]:raise np.linalg.LinAlgError('Rank deficient')
        inv=np.linalg.inv(X.T@X);b=inv@X.T@vals;rr=vals-X@b;se=np.sqrt((rr*rr).sum(axis=0)/(len(m)-X.shape[1])*inv[1,1]);return pd.Series(b[1],index=mat.columns),pd.Series(se,index=mat.columns)
    h,se_h=multief('HSS');j,se_j=multief('JSS');pooled=(h/se_h**2+j/se_j**2)/(1/se_h**2+1/se_j**2)
    exact=[];m=matrices['DEX'].columns;tr=pooled.loc[m].to_numpy();obs=tr@multief('DEX')[0].to_numpy()
    for comb in itertools.combinations(range(6),3):
        g=np.zeros(6);g[list(comb)]=1;exact.append(tr@multief('DEX',permutation=g)[0].to_numpy())
    ep=np.mean(abs(np.asarray(exact))>=abs(obs)-1e-10);st=pd.read_csv(r/'results/integration/module_vector_uncertainty.csv').set_index('target')
    equal('private_exact20_projection',exact,pd.read_csv(r/'results/integration/private_exact20_projection.csv').human_fixed_vector_dot_private_effect)
    equal('private_exact20_P',ep,st.loc['DEX','exact_two_sided_P'])
    for c in ['SSS','PEREZ','DEX','GSE14901']:
        target=multief(c)[0];co=pooled.loc[target.index].to_numpy()@target.to_numpy()/np.linalg.norm(pooled.loc[target.index])/np.linalg.norm(target)
        equal('cosine_point:'+c,co,st.loc[c,'cosine'])
    # Discovery-only post-hoc diagnostic. No new signature, cutpoint, target fit or p-value.
    rng=np.random.default_rng(20260921);bs=[]
    def draw(c):
        md=metadata[c];groups=md.group.to_numpy();return np.concatenate([rng.choice(np.flatnonzero(groups==g),np.sum(groups==g),replace=True) for g in sorted(np.unique(groups))])
    for b in range(args.bootstrap):
        try:
            h,sh=multief('HSS',draw('HSS'));j,sj=multief('JSS',draw('JSS'));bb=(h/sh**2+j/sj**2)/(1/sh**2+1/sj**2);bs.append(bb.to_numpy())
        except np.linalg.LinAlgError:pass
    bs=np.asarray(bs);diagnostics=[]
    for k,mid in enumerate(matrices['HSS'].columns):
        same=np.mean(np.sign(bs[:,k])==ww.loc[mid,'sign']);diagnostics.append(dict(module=mid,frozen_beta=ww.loc[mid,'beta'],frozen_SE=ww.loc[mid,'SE'],frozen_sign=ww.loc[mid,'sign'],n_valid=len(bs),same_sign_fraction=same,flip_sign_fraction=1-same,bootstrap_beta_q025=np.quantile(bs[:,k],.025),bootstrap_beta_q975=np.quantile(bs[:,k],.975),status='POSTHOC_DISCOVERY_ONLY_DIAGNOSTIC_NO_MODEL_REPLACEMENT'))
    pd.DataFrame(diagnostics).to_csv(out/'discovery_sign_stability_DIAGNOSTIC.csv',index=False)
    # Module membership overlap is descriptive; does not infer expression covariance.
    overlap=[]
    for aa,bb in itertools.combinations(sets,2):
        inter=len(sets[aa]&sets[bb]);overlap.append(dict(module_a=aa,module_b=bb,n_overlap=inter,jaccard=inter/len(sets[aa]|sets[bb]),fraction_of_smaller=inter/min(len(sets[aa]),len(sets[bb]))))
    pd.DataFrame(overlap).to_csv(out/'module_membership_overlap.csv',index=False)
    summary=dict(check_count=len(checks),passed=sum(x['passed'] for x in checks),failed=[x for x in checks if not x['passed']],archive_payload_files=sum(x['status']=='INCLUDED' for x in manifest['files']),archive_manifest_additional=1,private_exact_P=ep,bootstrap_diagnostic_valid=len(bs),scope='Archived expression matrices, annotations, fixed signatures, scores, regressions, FDR, exact projection; no raw RNA-seq refit and no independent lab verification',not_done=['FASTQ QC or alignment','effective-length recovery','DESeq2/edgeR/voom/limma/camera/mroast refit','experimental replicate verification','full original bootstrap confidence interval regeneration'],details=checks)
    (out/'AUDIT_SUMMARY.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8');pd.DataFrame(checks).to_csv(out/'checks.csv',index=False)
    print(json.dumps({k:summary[k] for k in ['check_count','passed','failed','archive_payload_files','private_exact_P','bootstrap_diagnostic_valid']},ensure_ascii=False,indent=2))
    print(pd.DataFrame(diagnostics).to_string(index=False))
if __name__=='__main__':main()
