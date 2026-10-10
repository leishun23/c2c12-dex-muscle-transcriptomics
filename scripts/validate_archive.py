#!/usr/bin/env python3
"""Read-only syntax/hash/size/credential screening of the packaged archive."""
from pathlib import Path
import ast, hashlib, json, re, sys
ROOT=Path(__file__).resolve().parents[1]
def main():
    checks=[]
    def add(name,ok):checks.append({'check':name,'passed':bool(ok)})
    for p in sorted((ROOT/'scripts').rglob('*.py')):
        try:ast.parse(p.read_text(encoding='utf-8'));add('syntax:'+str(p.relative_to(ROOT)),True)
        except SyntaxError:add('syntax:'+str(p.relative_to(ROOT)),False)
    manifest=json.loads((ROOT/'config/portable_code_manifest.json').read_text())
    for rel,h in manifest['hashes'].items():add('hash:'+rel,hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()==h)
    patterns=[r'gh[pousr]_[A-Za-z0-9_]{20,}',r'github_pat_[A-Za-z0-9_]{20,}',r'-----BEGIN (?:OPENSSH |RSA |EC )?PRIVATE KEY-----',r'(?i)[?&]token=[A-Za-z0-9_-]{6,}',r'(?i)(?<![A-Za-z0-9])[A-Z]:[\\/][^\s]']
    forbidden={'.bam','.sam','.cram','.fastq','.fq','.pem','.key','.rds','.rdata','.zip','.docx'}
    for p in sorted(ROOT.rglob('*')):
        if not p.is_file() or '.git' in p.relative_to(ROOT).parts:continue
        rel=str(p.relative_to(ROOT));add('size:'+rel,p.stat().st_size<5*1024*1024)
        add('excluded-format:'+rel,p.suffix.lower() not in forbidden)
        text=p.read_text(encoding='utf-8',errors='replace')
        add('secret-or-local-path:'+rel,not any(re.search(x,text) for x in patterns))
    failed=[c['check'] for c in checks if not c['passed']]
    print(json.dumps({'checks':len(checks),'passed':len(checks)-len(failed),'failed':failed},indent=2))
    return int(bool(failed))
if __name__=='__main__':sys.exit(main())
