import pathlib,itertools,json,os
for _key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[_key]='1'
import numpy as np,pandas as pd
from muscle_paths import run_root
R=run_root();O=R/'results/integration';rng=np.random.default_rng(20260921)
def load(c):
    p=R/'results/public'/c/'module_sample_scores.csv' if c in ['HSS','JSS','SSS','PEREZ'] else R/'results/private/modules/module_sample_scores.csv' if c=='DEX' else R/'results/external/GSE14901/module_sample_scores.csv'
    t=pd.read_csv(p);t=t.rename(columns={'sample':'sample_id'}) if 'sample_id' not in t else t
    s=t.pivot(index='sample_id',columns='module',values='raw_rank_score');m=t.drop_duplicates('sample_id').set_index('sample_id').loc[s.index]
    if c=='GSE14901':
        assert 'subject_id' in m and m.subject_id.nunique()==24
        assert (m.groupby('subject_id').size()==2).all() and (m.groupby('subject_id').group.nunique()==2).all()
    return s,m
def estimate(s,m,indices=None,permutation=None):
    is_paired='subject_id' in m and m.subject_id.duplicated().any()
    if indices is None:indices=np.arange(len(m))
    y=s.to_numpy()[indices];y=(y-y.mean(axis=0))/y.std(axis=0,ddof=1)
    m=m.iloc[indices];case=m.group.isin(['Impaired','DEX','14d']).to_numpy(float) if permutation is None else permutation
    cols=[np.ones(len(m)),case]
    if 'age' in m and m.age.notna().all():cols.append(m.age.to_numpy(float)-m.age.mean())
    if is_paired:
        # For bootstrap pairs, duplicate sampled subject copies need distinct intercepts.
        if indices is not None and len(np.unique(indices))<len(indices):sub=np.repeat(np.arange(len(indices)//2),2)
        else:sub=m.subject_id.to_numpy()
        cols.extend(pd.get_dummies(sub,drop_first=True).to_numpy(float).T)
    X=np.array(cols).T
    if np.linalg.matrix_rank(X)<X.shape[1]:return np.full(s.shape[1],np.nan),np.full(s.shape[1],np.nan)
    b=np.linalg.lstsq(X,y,rcond=None)[0];res=y-X@b;var=(res**2).sum(axis=0)/(len(m)-X.shape[1]);se=np.sqrt(np.linalg.inv(X.T@X)[1,1]*var);return b[1],se
def resample(m):
    if 'subject_id' in m and m.subject_id.duplicated().any():
        subjects=m.subject_id.unique();ss=rng.choice(subjects,len(subjects),replace=True);return np.concatenate([np.flatnonzero(m.subject_id.to_numpy()==s) for s in ss])
    g=m.group.to_numpy();return np.concatenate([rng.choice(np.flatnonzero(g==v),np.sum(g==v),replace=True) for v in np.unique(g)])
def pooled(a,b):
    ba,sa=a;bb,sb=b;wa=1/sa**2;wb=1/sb**2;return (wa*ba+wb*bb)/(wa+wb)
def cos(a,b):
    n=np.linalg.norm(a)*np.linalg.norm(b)
    return float(a@b/n) if np.isfinite(n) and n>1e-6 else np.nan
def main():
    data={c:load(c) for c in ['HSS','JSS','SSS','PEREZ','DEX','GSE14901']};rows=[]
    for c in ['SSS','PEREZ','DEX','GSE14901']:
        mods=sorted(set(data['HSS'][0].columns)&set(data['JSS'][0].columns)&set(data[c][0].columns))
        if len(mods)<2:continue
        sub={k:(data[k][0][mods],data[k][1]) for k in ['HSS','JSS',c]}
        train=pooled(estimate(*sub['HSS']),estimate(*sub['JSS']));target=estimate(*sub[c])[0]
        sims=[];norms=[]
        for _ in range(1000):
            try:
                h=pooled(estimate(*sub['HSS'],resample(sub['HSS'][1])),estimate(*sub['JSS'],resample(sub['JSS'][1])))
                t=estimate(*sub[c],resample(sub[c][1]))[0];sims.append(cos(h,t));norms.append(np.linalg.norm(t))
            except np.linalg.LinAlgError:sims.append(np.nan);norms.append(np.nan)
        row=dict(target=c,n_modules=len(mods),modules=';'.join(mods),cosine=cos(train,target),discovery_norm=np.linalg.norm(train),target_norm=np.linalg.norm(target),bootstrap_valid=int(np.isfinite(sims).sum()),cosine_CI_low=np.nanquantile(sims,.025),cosine_CI_high=np.nanquantile(sims,.975),target_norm_CI_low=np.nanquantile(norms,.025),target_norm_CI_high=np.nanquantile(norms,.975),interpretation='DESCRIPTIVE_ANGLE_SUBJECT_BOOTSTRAP_NOT_GENE_N')
        if c=='DEX':
            vals=[]
            for idx in itertools.combinations(range(6),3):
                g=np.zeros(6);g[list(idx)]=1;v=estimate(*sub[c],permutation=g)[0];vals.append(float(train@v))
            observed=float(train@target);row.update(exact_assignments=20,exact_two_sided_P=sum(abs(v)>=abs(observed)-1e-10 for v in vals)/20,projection_statistic=observed)
            pd.DataFrame({'assignment_index':range(20),'human_fixed_vector_dot_private_effect':vals}).to_csv(O/'private_exact20_projection.csv',index=False)
        rows.append(row)
    pd.DataFrame(rows).to_csv(O/'module_vector_uncertainty.csv',index=False)
if __name__=='__main__':main()
