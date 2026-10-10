"""Path-only adapter: keep all run writes outside the code directory."""
import os
from pathlib import Path
def run_root():
    value=os.environ.get('C2C12_RUN_ROOT')
    if not value: raise RuntimeError('Set C2C12_RUN_ROOT to an isolated analysis workspace')
    root=Path(value).expanduser().resolve()
    code=Path(__file__).resolve().parents[2]
    if root==code or root in code.parents: raise RuntimeError('Run root must not contain the repository')
    for rel in ('config','data/annotation','data/private','data/public','results','audit'):
        (root/rel).mkdir(parents=True,exist_ok=True)
    return root
