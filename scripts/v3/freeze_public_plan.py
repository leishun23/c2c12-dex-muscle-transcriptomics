"""Run only after annotation audit and private DE/signature preparation, before public fits."""
import pathlib,json,hashlib,datetime,pandas as pd,numpy as np
from checkpoint import checkpoint
from muscle_paths import run_root
R=run_root()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def freeze_signature():
    p=R/'config/DEX_SIGNATURE_200.csv'
    if p.exists():return p
    d=pd.read_csv(R/'results/private/all_genes_effects.csv.gz')
    o=pd.read_csv(R/'data/annotation/mouse_human_one_to_one.csv')
    z=d.merge(o,left_on='gene_id',right_on='mouse_ensembl',validate='one_to_one')
    z=z[z.passed_primary_filter & np.isfinite(z.stat)].copy()
    z['abs_stat']=z.stat.abs();z=z.sort_values(['abs_stat','gene_id'],ascending=[False,True]).head(200)
    assert len(z)==200 and z.human_ensembl.nunique()==200 and not(z.stat==0).any()
    z['weight']=np.sign(z.stat)/200
    z[['gene_id','gene_name','human_ensembl','human_symbol','log2FoldChange','stat','weight']].to_csv(p,index=False)
    return p
def main():
    target=R/'config/PUBLIC_ANALYSIS_LOCK.json'
    if target.exists():raise SystemExit('Refuse to overwrite existing public lock')
    modules=R/'config/modules_frozen.json';mod=json.loads(modules.read_text(encoding='utf-8'))
    sig=freeze_signature()
    files=[modules,sig,R/'config/modules_human_symbols.gmt',R/'config/modules_mouse_ensembl.gmt',R/'data/annotation/mouse_human_one_to_one.csv']
    files+=list((R/'data/public/prepared').glob('*counts.csv.gz'))+list((R/'data/public/prepared').glob('*sample_manifest.csv'))
    obj={
      'locked_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'LOCKED_BEFORE_NEW_PUBLIC_ASSOCIATIONS_AFTER_PRIVATE_RESULT_EXPOSURE',
      'public_new_associations_seen':False,'seed':20260921,'threads':1,
      'cohorts':{'HSS':'discovery; 4 impaired + 36 reference','JSS':'discovery; 9 impaired + 30 reference','SSS':'entire-cohort within-study holdout; 19 impaired+20 reference; Sample3 excluded based on original published low-read/low-uniquely-mapped QC, before new associations; n40 sensitivity','PEREZ':'separate-estimand cross-study replication; 24 impaired + 29 older healthy; 19 young secondary descriptive; 4 UNCLASSIFIED excluded'},
      'design':'within each cohort ~ centered age + group; Impaired minus Reference. All male; no sex coefficient; batch unknown, not imputed. No pairing. No cross-cohort raw-expression pool.',
      'age_sensitivity':'rankscore adjusted effects also age squared; main all eligible adults, no result-based exclusions',
      'normalization':'Remove HTSeq __ summary rows before library sizes; edgeR filterByExpr(design), then TMM and limma voom; eBayes trend=FALSE robust=FALSE',
      'gene_test':'moderated t; per-cohort BH over retained genes; retain filtered/NA rows and t-based 95% CI',
      'gene_id_mapping':'official Ensembl116; exact stable ID strip version; unknown symbols retained unmatched; no speculative punctuation replacement; duplicate symbol choose highest mean logCPM, stable geneID tie break independent of labels',
      'modules_file_sha256':sha(modules),'modules':[{'id':m['id'],'go_id':m['go_id']} for m in mod['modules']],
      'module_eligibility':{'min_mapped':10,'min_coverage':0.5,'max_full_frozen_size':500,'coverage_denominator':'full human official frozen module; private one-to-one mapping loss counts against coverage','failure':'NOT_EVALUABLE, do not replace/prune'},
      'module_primary':{'method':'limma camera','inter_gene_cor':0.01,'direction':'mixed sign not claimed if directional competitive test not supported'},
      'module_sensitivity':{'method':'limma mroast','rotations':9999,'seed':20260921,'cohort_seed_offsets':{'HSS':1,'JSS':2,'SSS':3,'PEREZ':4,'DEX':5},'statistic':'mean','interpretation':'model rotations, not independent n=6 label permutations'},
      'FDR_families':{'primary_camera':'BH n=54 across 9 modules x (4 human cohorts + private DEX + GSE14901); non-evaluable slots retain multiplicity','mroast':'separate sensitivity BH n=54','rankscore_group_effect':'secondary BH n=54','human_camera_36':'secondary within-human family only','gene_DE':'within each cohort full retained universe','TUG':'9 modules plus DEX signature, BH n=10, descriptive not independent validation'},
      'rank_score':'unweighted mean of within-sample percentile ranks of measured module genes against all mapped unique expressed symbols; z-standardize each score across a cohort, then OLS age+group; ordinary t CI; this is cohort-transductive not deployable prediction',
      'H_to_D':{'priority':'primary','discovery':'HSS+JSS module score effects inverse-variance common-effect combination; no P-value selection','holdout':'SSS and separate PEREZ results never tune modules or weights','weights':'sign of HSS+JSS pooled module beta, equal absolute weights over evaluable fixed modules','private':'same frozen human directions applied to private modules, already exposed perturbation support not blinded validation'},
      'D_to_H':{'priority':'secondary','signature_file':'config/DEX_SIGNATURE_200.csv','signature_sha256':sha(sig),'selection':'top exactly 200 absolute finite private Wald statistics among primary-filtered one-to-one genes; stable geneID tie break; weight=sign(stat)/200; no public-driven TopN search','score':'signed mean percentile ranks, reweight L1 over available genes; minimum 100 mapped (50%); cohort z-standardized, age+group OLS','function':'PEREZ older53, signature_z ~ age + TUG_z; TUG seconds, descriptive and possibly selection-related'},
      'human_meta':'HSS,JSS,SSS only same sarcopenia estimand; REML random effects with Hartung-Knapp t interval and tau2/I2; k=3 uncertain. PEREZ separate impairment construct, no common pooled causal estimand. Leave-one-cohort descriptive fits.',
      'cross_species':'official one-to-one effect and module comparisons; mouse and human estimates separate, no common count pool/meta',
      'vector_uncertainty':'cosine descriptive; report norm and each component CI; 1000 subject-level stratified bootstrap for human/private module vectors; private exact 20 distinct 3-vs3 assignments for fixed human-vector directional statistic, no pseudo-10000 label count',
      'target_out':'recompute ATP2A2-containing modules excluding ATP2A2/Atp2a2 and repeat module-score effects; independent sensitivity not target mechanistic proof',
      'geometric_extension':'NOT_PLANNED_PRIMARY; skip optional fitted axis because only 13 discovery cases and limited confounder metadata; no private age direction and no neural model',
      'external':'GSE14901 only; paired14d-PRECAST24subjects; lock official annotation and preprocessing separately before external DE. GSE217576 source-audit only.',
      'missingness':'complete observations for model-specific variables; no invented batch/sex/units; no sample exclusion based on effect or p',
      'stop_rule':'report all effects/uncertainty/heterogeneity, no changing genes/modules/seeds for significance','source_hashes':{str(p.relative_to(R)):sha(p) for p in files}}
    target.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
    (target.with_suffix('.sha256')).write_text(sha(target)+'  PUBLIC_ANALYSIS_LOCK.json\n')
    checkpoint('PUBLIC_PLAN_LOCK','COMPLETED','Official module members, 200-gene private signature, cohort roles, age adjustment, all test families and parameters frozen before new public fits.','Execute locked public within-cohort models sequentially; then external and integration.','Private count-source branch C remains limited despite verified STAR/Salmon report; public results cannot retrospectively tune signature.')
if __name__=='__main__':main()
