"""Execute fixed cohort-level and cross-species comparisons; never pool raw species data."""
import pathlib,json,itertools,hashlib,os
for _key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[_key]='1'
import numpy as np,pandas as pd
from scipy import stats
from checkpoint import checkpoint
from muscle_paths import run_root
R=run_root();O=R/'results/integration';O.mkdir(exist_ok=True)
COHORTS=['HSS','JSS','SSS','PEREZ','DEX','GSE14901'];MODS=['M01','M02','M03','M04','M05','M06','C01','C02','C03']
def bh(p,n=None):
    p=np.asarray(p,float);out=np.full(len(p),np.nan);ix=np.flatnonzero(np.isfinite(p));m=n or len(ix)
    order=ix[np.argsort(p[ix])];q=np.minimum.accumulate((p[order]*m/np.arange(1,len(order)+1))[::-1])[::-1];out[order]=np.minimum(q,1);return out
def fit(y,case,age=None,subject=None):
    y=np.asarray(y,float);case=np.asarray(case,float);cols=[np.ones(len(y)),case]
    if age is not None:cols.append(np.asarray(age,float)-np.mean(age))
    if subject is not None:cols.extend(pd.get_dummies(subject,drop_first=True).to_numpy(dtype=float).T)
    X=np.array(cols).T;ok=np.isfinite(y)&np.isfinite(X).all(axis=1);X=X[ok];y=y[ok];rank=np.linalg.matrix_rank(X);df=len(y)-rank
    if rank<X.shape[1] or df<1:return dict(beta=np.nan,SE=np.nan,CI_low=np.nan,CI_high=np.nan,PValue=np.nan,N=len(y),df=df)
    b=np.linalg.lstsq(X,y,rcond=None)[0];res=y-X@b;V=np.linalg.inv(X.T@X)*np.sum(res**2)/df;se=np.sqrt(V[1,1]);crit=stats.t.ppf(.975,df);t=b[1]/se
    return dict(beta=b[1],SE=se,CI_low=b[1]-crit*se,CI_high=b[1]+crit*se,PValue=2*stats.t.sf(abs(t),df),N=len(y),df=df)
def zscore(x):return (x-np.mean(x))/np.std(x,ddof=1)
def find(base,names):
    for n in names:
        p=base/n
        if p.exists():return p
    return None
def main():
    lock=R/'config/PUBLIC_ANALYSIS_LOCK.json';cfg=json.loads(lock.read_text());assert hashlib.sha256((R/'config/DEX_SIGNATURE_200.csv').read_bytes()).hexdigest()==cfg['D_to_H']['signature_sha256']
    sources={k:R/'results/public'/k for k in COHORTS[:4]};sources['DEX']=R/'results/private/modules';sources['GSE14901']=R/'results/external/GSE14901'
    cam=[];rot=[];effects=[];samples={};missing=[]
    for c,b in sources.items():
        for method,acc in [('camera',cam),('mroast',rot)]:
            p=b/(method+'.csv')
            if p.exists():
                d=pd.read_csv(p);d['cohort']=c;acc.append(d)
            else:missing.append(str(p))
        p=b/'module_score_effects.csv'
        if p.exists():
            d=pd.read_csv(p);d['cohort']=c
            if 'model' not in d:d['model']='group'
            effects.append(d)
        else:missing.append(str(p))
        p=b/'module_sample_scores.csv'
        if p.exists():samples[c]=pd.read_csv(p)
    for name,acc in [('camera',cam),('mroast',rot)]:
        if not acc:continue
        d=pd.concat(acc,ignore_index=True);d['FDR_global_54']=bh(d.PValue,54)
        template=pd.MultiIndex.from_product([COHORTS,MODS],names=['cohort','module']).to_frame(index=False)
        d=template.merge(d,on=['cohort','module'],how='left');d['status']=np.where(d.PValue.notna(),'EVALUATED','NOT_EVALUABLE_OR_NOT_DONE');d.to_csv(O/f'{name}_global54.csv',index=False)
    eff=pd.concat(effects,ignore_index=True);primary=eff[eff.model.isin(['age_linear','group','paired_subject','primary'])].copy();primary['FDR_global_54']=bh(primary.PValue,54);primary.to_csv(O/'module_score_effects_global54.csv',index=False);eff.to_csv(O/'module_score_effects_all_sensitivities.csv',index=False)
    w=[]
    for m in MODS:
        d=primary[(primary.module==m)&primary.cohort.isin(['HSS','JSS'])].dropna(subset=['beta','SE'])
        if len(d)!=2:continue
        iv=1/d.SE**2;b=float(np.sum(iv*d.beta)/sum(iv));se=float(np.sqrt(1/sum(iv)))
        w.append(dict(module=m,discovery_beta=b,discovery_SE=se,weight_sign=float(np.sign(b)),n_discovery_cohorts=2))
    w=pd.DataFrame(w);w.to_csv(O/'human_discovery_module_weights.csv',index=False)
    # Equal magnitude, sign-oriented modules are chosen from discovery only. Test cohorts cannot tune them.
    composite=[];compscores=[]
    for c,s in samples.items():
        if 'sample_id' not in s and 'sample' in s:s=s.rename(columns={'sample':'sample_id'})
        selected=s[s.module.isin(w.module)];wide=selected.pivot(index='sample_id',columns='module',values='z_score')
        available=[m for m in w.module if m in wide.columns]
        if len(available)<max(2,len(w)//2):continue
        signs=w.set_index('module').loc[available,'weight_sign'];score=zscore(wide[available].to_numpy()@signs.to_numpy()/len(available));meta=selected.drop_duplicates('sample_id').set_index('sample_id').loc[wide.index]
        case=meta.group.isin(['Impaired','DEX','14d','POST14','Post']).astype(float).to_numpy()
        age=meta.age.to_numpy() if 'age' in meta and c not in ['DEX','GSE14901'] else None
        subject=meta.subject_id.to_numpy() if c=='GSE14901' and 'subject_id' in meta else None
        if c=='GSE14901':
            assert subject is not None and len(np.unique(subject))==24
            assert (meta.groupby('subject_id').size()==2).all() and (meta.groupby('subject_id').group.nunique()==2).all()
        e=fit(score,case,age,subject);e.update(cohort=c,n_modules=len(available),program='H_to_D_frozen_discovery_signs',interpretation='cohort_standardized_association_not_prediction');composite.append(e)
        t=meta.reset_index();t['program_score_z']=score;t['cohort']=c;compscores.append(t)
    if composite:pd.DataFrame(composite).to_csv(O/'H_to_D_program_effects.csv',index=False)
    if compscores:pd.concat(compscores).to_csv(O/'H_to_D_program_sample_scores.csv',index=False)
    sig=pd.read_csv(R/'config/DEX_SIGNATURE_200.csv');dresults=[];dscores=[];coverage=[]
    for c in COHORTS[:4]:
        b=sources[c];ex=pd.read_csv(b/'voom_logCPM.csv.gz');sel=pd.read_csv(b/'symbol_rows_selected.csv');meta=pd.read_csv(b/'sample_manifest.csv')
        E=ex.set_index('gene_id').loc[sel.gene_id,meta.count_column];E.index=sel.symbol
        ranks=E.rank(axis=0,method='average').sub(.5).div(len(E))
        ss=sig[sig.human_symbol.isin(ranks.index)].copy();coverage.append(dict(cohort=c,mapped=len(ss),frozen=200,coverage=len(ss)/200,status='EVALUABLE' if len(ss)>=100 else 'NOT_EVALUABLE'))
        if len(ss)<100:continue
        weights=ss.weight.to_numpy();score=zscore(weights@ranks.loc[ss.human_symbol].to_numpy()/np.sum(abs(weights)))
        e=fit(score,(meta.group=='Impaired').astype(float),meta.age);e.update(cohort=c,program='D_to_H_200',n_mapped=len(ss));dresults.append(e)
        t=meta.copy();t['program_score_z']=score;t['cohort']=c;dscores.append(t)
        if c=='PEREZ':
            tug=pd.to_numeric(meta['time up and go (s)'],errors='coerce');ok=tug.notna();f=fit(score[ok],zscore(tug[ok]),meta.age[ok]);f.update(cohort=c,module='D_to_H_200',exposure='TUG_seconds_z_higher_worse',validation_status='DESCRIPTIVE_NONINDEPENDENT');pd.DataFrame([f]).to_csv(O/'D_to_H_TUG.csv',index=False)
    dd=pd.DataFrame(dresults);dd['FDR_4']=bh(dd.PValue,4);dd.to_csv(O/'D_to_H_program_effects.csv',index=False);pd.DataFrame(coverage).to_csv(O/'D_to_H_coverage.csv',index=False);pd.concat(dscores).to_csv(O/'D_to_H_program_sample_scores.csv',index=False)
    fp=R/'results/public/TUG_module_associations.csv'
    if fp.exists():
        d=pd.concat([pd.read_csv(fp),pd.read_csv(O/'D_to_H_TUG.csv')],ignore_index=True);d['FDR_10']=bh(d.PValue,10);d.to_csv(O/'functional_TUG_family10.csv',index=False)
    # Whole-gene cross-species effect agreement remains descriptive: genes are not patients.
    mouse=pd.read_csv(R/'results/private/all_genes_effects.csv.gz');orth=pd.read_csv(R/'data/annotation/mouse_human_one_to_one.csv');mouse=mouse.merge(orth,left_on='gene_id',right_on='mouse_ensembl',validate='one_to_one');gene_summary=[]
    for c in COHORTS[:4]:
        human=pd.read_csv(sources[c]/'all_genes_effects.csv.gz');left='human_symbol' if c=='PEREZ' else 'human_ensembl';right='symbol' if c=='PEREZ' else 'gene_id'
        if c!='PEREZ':human['gene_id']=human.gene_id.str.replace(r'\.\d+$','',regex=True)
        mm=mouse.merge(human,left_on=left,right_on=right,suffixes=('_mouse','_human')).dropna(subset=['log2FoldChange','log2FC'])
        mm.to_csv(O/f'gene_effect_pairs_DEX_{c}.csv.gz',index=False)
        gene_summary.append(dict(cohort=c,n_one_to_one_effect_pairs=len(mm),spearman_r=stats.spearmanr(mm.log2FoldChange,mm.log2FC).statistic,same_direction_fraction=float(np.mean(np.sign(mm.log2FoldChange)==np.sign(mm.log2FC))),inferential_P='NOT_COMPUTED_GENES_NOT_PATIENTS'))
    pd.DataFrame(gene_summary).to_csv(O/'cross_species_gene_effect_agreement.csv',index=False)
    (R/'audit/integration_execution.json').write_text(json.dumps({'status':'EXECUTED','missing_paths':missing,'global_family_size':54,'no_raw_species_pool':True,'signature_sha256':cfg['D_to_H']['signature_sha256']},indent=2))
    checkpoint('INTEGRATION','COMPLETED','Executed frozen discovery directions, 200-gene DEX transfer, global54 module FDR, functional TUG10 family and one-to-one gene effect comparisons.','Run vector uncertainty, human meta-analysis, independent audit and final reporting.')
if __name__=='__main__':main()
