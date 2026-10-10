"""Append-only stage events and atomic current state for the V3 execution."""
import json, datetime, pathlib, argparse, os
from muscle_paths import run_root
ROOT=run_root()
def checkpoint(stage, status, detail, next_action, deviation=None):
    now=datetime.datetime.now(datetime.timezone.utc).isoformat()
    p=ROOT/'PROJECT_STATE.json'
    state=json.loads(p.read_text(encoding='utf-8')) if p.exists() else {'project':'MUSCLE_COMMON_PROGRAM_V3','status':'RUNNING','stages':{},'inputs_read_only':True,'prior_result_exposure':True}
    state['updated_utc']=now; state['current_stage']=stage
    state['stages'][stage]={'status':status,'detail':detail,'updated_utc':now}
    if status in ['PARTIAL_WITH_EVIDENCE','COMPLETE_NEGATIVE_OR_HETEROGENEOUS','COMPLETE_SUPPORTED_IN_DEFINED_SCOPE','COMPLETE_DESCRIPTIVE_ONLY','BLOCKED_WITH_EVIDENCE']:state['status']=status
    tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(state,ensure_ascii=False,indent=2),encoding='utf-8');os.replace(tmp,p)
    with (ROOT/'RUN_LOG.md').open('a',encoding='utf-8') as f:f.write(f'\n## {now} | {stage} | {status}\n\n{detail}\n')
    (ROOT/'NEXT_ACTION.md').write_text(f'# Next action\n\nUpdated {now}\n\n{next_action}\n',encoding='utf-8')
    dp=ROOT/'DEVIATIONS.md'
    if not dp.exists():dp.write_text('# Deviations and limitations\n\nPreviously exposed private results are not preregistered or blinded validation.\n',encoding='utf-8')
    if deviation:
        with dp.open('a',encoding='utf-8') as f:f.write(f'\n- {now} [{stage}] {deviation}\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('stage');ap.add_argument('status');ap.add_argument('detail');ap.add_argument('next_action');ap.add_argument('--deviation');a=ap.parse_args();checkpoint(**vars(a))
