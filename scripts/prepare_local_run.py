#!/usr/bin/env python3
"""Create an isolated workspace from authorized real archived inputs.

This performs copying and path/hash binding only. Historical source fingerprints
are retained; binding portable script hashes is not a new analysis preregistration.
No input matrices or participant-level records are added to the code repository.
"""
from pathlib import Path
import argparse, hashlib, json, shutil

CODE=Path(__file__).resolve().parents[1]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def prepare(source: Path, work: Path, brief_support=None, diagnostic_input=None, legacy_compact=None):
    source=source.expanduser().resolve();work=work.expanduser().resolve()
    if not source.is_dir(): raise FileNotFoundError(source)
    if work.exists(): raise FileExistsError('Choose a new work directory; existing results are never overwritten')
    if work==source or work.is_relative_to(source) or source.is_relative_to(work):
        raise ValueError('Source and run directories must be separate')
    if work==CODE or work.is_relative_to(CODE) or CODE.is_relative_to(work):
        raise ValueError('Use a work directory outside the repository')
    history=json.loads((CODE/'config/historical_addendum_fingerprint.json').read_text())
    for rel,expected in history['fingerprint']['source_hashes'].items():
        f=source/rel
        if not f.is_file() or sha(f)!=expected: raise ValueError('Frozen source input missing or changed: '+rel)
    v3=work/'V3_RUN';brief=work/'BRIEF_RUN'
    # Only scientific inputs/config/results are copied, without original code/logs.
    for name in ('data','config','results','docs/evidence_public','scripts','audit'):
        p=source/name
        if p.exists(): shutil.copytree(p,v3/name)
    for name in ('MUSCLE_V3_REVIEW_PACKAGE.zip','REVIEW_PACKAGE_MANIFEST.json'):
        p=source/name
        if p.exists(): shutil.copy2(p,v3/name)
    for rel in ('audit','results/integration','results/public','results/private','results/external'):
        (v3/rel).mkdir(parents=True,exist_ok=True)
    for rel in ('audit','results','environment','supplementary'):
        (brief/rel).mkdir(parents=True,exist_ok=True)
    if brief_support:
        support=Path(brief_support).resolve()
        shutil.copytree(support/'results',brief/'results',dirs_exist_ok=True)
        for name in ('private_metadata_recheck.json',):
            shutil.copy2(support/'audit'/name,brief/'audit'/name)
    for rel in ('reports','analysis','logs'):(brief/rel).mkdir(exist_ok=True)
    if diagnostic_input:
        shutil.copytree(Path(diagnostic_input).resolve(),work/'reference_audit')
    if legacy_compact:
        legacy=Path(legacy_compact).resolve()
        if not (legacy/'tables/deseq2_6sample_control_vs_dex_full.csv').is_file():
            raise FileNotFoundError('Legacy six-sample comparison table missing')
        (work/'config').mkdir(exist_ok=True)
        (work/'config/paths.json').write_text(json.dumps({'private_compact_root':str(legacy)},indent=2),encoding='utf-8')
    portable=json.loads((CODE/'config/portable_code_manifest.json').read_text())
    lock={k:v for k,v in history.items() if k in ('status','created_utc','fingerprint')}
    lock['historical_plan_hashes']=history['fingerprint']['plan_hashes']
    lock['fingerprint']={'source_hashes':history['fingerprint']['source_hashes'],'plan_hashes':portable['hashes']}
    lock['portability_note']='Historical source hashes retained exactly; code/path binding only, no statistical changes or new preregistration'
    (brief/'ANALYSIS_ADDENDUM_LOCK.json').write_text(json.dumps(lock,indent=2),encoding='utf-8')
    provenance={'source_root':str(v3),'source_mode':'ISOLATED_AUTHORIZED_COPY','critical_hashes':history['fingerprint']['source_hashes'],'read_only_inputs':True}
    (brief/'audit/INPUT_PROVENANCE.json').write_text(json.dumps(provenance,indent=2),encoding='utf-8')
    (work/'LOCAL_INPUT_RECEIPT.json').write_text(json.dumps({'original_input':str(source),'isolated_copy':str(v3),'checked_source_files':len(history['fingerprint']['source_hashes']),'original_inputs_written':False},indent=2),encoding='utf-8')
    return v3,brief
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--work',type=Path,required=True)
    p.add_argument('--brief-support',type=Path,help='Archived BRIEF_RUN support results and vendor-source metadata, for complete tables')
    p.add_argument('--diagnostic-input',type=Path,help='Historical reference_audit for unchanged reuse checks')
    p.add_argument('--legacy-compact',type=Path,help='Historical six-sample output directory, required only for private comparison')
    a=p.parse_args();v,b=prepare(a.input,a.work,a.brief_support,a.diagnostic_input,a.legacy_compact);print('PREPARED: isolated V3 and Brief workspaces; no source writes')
