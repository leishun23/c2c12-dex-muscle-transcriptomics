#!/usr/bin/env python3
"""Run preserved scientific stages in an isolated prepared workspace.

Default brief stage reproduces the four age-adjusted effects, the two strictly
defined reference sensitivities and the REML/safeguarded Hartung-Knapp estimates.
Earlier stages require the complete archived inputs described in inputs.md.
"""
from pathlib import Path
import argparse, os, subprocess, sys, json, datetime

CODE=Path(__file__).resolve().parents[1]
STAGES=['brief','integration','vector','private','public','external','bootstrap','verify','tables','figures','vendor']
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',type=Path,required=True);p.add_argument('--stage',choices=STAGES,default='brief')
    p.add_argument('--rscript',default='Rscript');p.add_argument('--r-library',type=Path)
    p.add_argument('--audit-input',type=Path,help='Exact extracted historical V3 review package, required by bootstrap audit')
    a=p.parse_args();w=a.work.resolve();v=w/'V3_RUN';b=w/'BRIEF_RUN'
    if not (b/'ANALYSIS_ADDENDUM_LOCK.json').exists(): raise FileNotFoundError('Run prepare_local_run.py first')
    env=os.environ.copy();env.update(C2C12_RUN_ROOT=str(v),C2C12_BRIEF_RUN_ROOT=str(b),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
    if a.r_library: env['R_LIBS_USER']=str(a.r_library.resolve())
    py=lambda n: [sys.executable,str(CODE/'scripts'/n)]
    rr=lambda n,*args: [a.rscript,str(CODE/'scripts'/n),*map(str,args)]
    if a.stage=='brief': commands=[py('fit_cohort_sensitivities.py')+['--run-root',str(b),'--baseline-only'],py('fit_cohort_sensitivities.py')+['--run-root',str(b)],rr('meta_brief.R',b)]
    elif a.stage=='integration': commands=[py('v3/integrate_programs.py')]
    elif a.stage=='vector': commands=[py('v3/vector_uncertainty.py')]
    elif a.stage=='private':
        if a.r_library is None: raise ValueError('--r-library is required by historical private entry')
        commands=[rr('v3/private_reanalysis.R',v,a.r_library),rr('v3/private_modules.R',v),py('v3/private_finalize.py')]
    elif a.stage=='public': commands=[rr('v3/public_analyze.R',v,v/'data/annotation/human_gene_symbol_map.tsv',v/'config/modules_human_symbols.gmt','20260921','9999')]
    elif a.stage=='external': commands=[rr('v3/annotation_external_analyze.R',v)]
    elif a.stage=='bootstrap':
        if a.audit_input is None: raise ValueError('--audit-input exact review package is required')
        commands=[py('audit_rebuild.py')+['--input',str(a.audit_input.resolve()),'--output',str(w/'bootstrap_audit'),'--bootstrap','2000']]
    elif a.stage=='verify':commands=[py('verify_supplements.py'),py('build_age_distributions.py')]
    elif a.stage=='figures':commands=[py('make_brief_figures.py')]
    elif a.stage=='vendor':commands=[py('finalize_private_evidence.py')]
    else:commands=[py('build_supplementary_tables.py')]
    logs=w/'execution_logs';logs.mkdir(exist_ok=True);record=[]
    for i,command in enumerate(commands):
        log=logs/f'{a.stage}_{i+1}.log'
        started=datetime.datetime.now(datetime.timezone.utc).isoformat()
        with log.open('w',encoding='utf-8') as h:
            result=subprocess.run(command,env=env,cwd=w,stdout=h,stderr=subprocess.STDOUT)
        record.append(dict(stage=a.stage,step=i+1,started_utc=started,exit_code=result.returncode,log=log.name))
        (logs/f'{a.stage}_execution.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
        print(f'{a.stage} step {i+1}: exit {result.returncode}; local log {log.name}',flush=True)
        if result.returncode: return result.returncode
    return 0
if __name__=='__main__':sys.exit(main())
