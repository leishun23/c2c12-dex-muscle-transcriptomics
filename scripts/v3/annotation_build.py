"""Obtain official versioned GO sets and Ensembl mouse-human orthologues.
No expression files or association results are accessed by this script.
"""
from pathlib import Path
from urllib.request import urlopen, Request
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import csv, json, hashlib, io, time, collections

from muscle_paths import run_root
ROOT=run_root()
AD=ROOT/'data'/'annotation'; AD.mkdir(parents=True, exist_ok=True)
AUD=ROOT/'audit'; CFG=ROOT/'config'
LOG=[]
MODULES=[
 ('M01','sarcoplasmic_reticulum_calcium_transport','GO:0070296'),
 ('M02','striated_muscle_contraction','GO:0006941'),
 ('M03','oxidative_phosphorylation','GO:0006119'),
 ('M04','proteasomal_protein_catabolic_process','GO:0010498'),
 ('M05','autophagy','GO:0006914'),
 ('M06','extracellular_matrix_organization','GO:0030198'),
 ('C01','response_to_glucocorticoid','GO:0051384'),
 ('C02','response_to_endoplasmic_reticulum_stress','GO:0034976'),
 ('C03','myoblast_differentiation','GO:0045445')]
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def get(url,path,accept='application/json'):
 if path.exists():
  LOG.append(dict(url=url,path=str(path.relative_to(ROOT)),status='CACHE_REUSED',sha256=sha(path),bytes=path.stat().st_size,time=now()))
  return path.read_bytes()
 for attempt in range(1,4):
  try:
   with urlopen(Request(url,headers={'Accept':accept,'User-Agent':'V3MuscleResearch/1.0 public-annotation'}),timeout=90) as r:
    b=r.read(); headers=dict(r.headers)
   if len(b)==0:raise ValueError('Empty download')
   path.write_bytes(b)
   LOG.append(dict(url=url,path=str(path.relative_to(ROOT)),status='DOWNLOADED',sha256=sha(path),bytes=len(b),headers=headers,time=now(),attempt=attempt))
   return b
  except Exception as e:
   LOG.append(dict(url=url,status='ERROR',error=str(e),attempt=attempt,time=now()))
   if attempt==3:raise
   time.sleep(2)
def dump(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False),encoding='utf-8')
def main():
 goabout=json.loads(get('https://www.ebi.ac.uk/QuickGO/services/ontology/go/about',AD/'go_release.json'))
 annotation_about=json.loads(get('https://www.ebi.ac.uk/QuickGO/services/annotation/about',AD/'go_annotation_release.json'))
 terms=json.loads(get('https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/'+','.join(x[2] for x in MODULES),AD/'go_terms.json'))
 termdict={x['id']:x for x in terms['results']}
 def termjob(v):
  mid,concept,go=v; params=dict(goId=go,taxonId='9606',taxonUsage='exact',goUsage='descendants',goUsageRelationships='is_a,part_of',geneProductType='protein')
  search=json.loads(get('https://www.ebi.ac.uk/QuickGO/services/annotation/search?'+urlencode(params|dict(limit=1)),AD/f'{mid}_human_count.json'))
  raw=get('https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?'+urlencode(params),AD/f'{mid}_human_annotations.tsv','text/tsv')
  rows=list(csv.DictReader(io.StringIO(raw.decode()),delimiter='\t'))
  if len(rows)!=search['numberOfHits']:raise ValueError(f'{mid} annotation download incomplete: {len(rows)} vs {search["numberOfHits"]}')
  good=[r for r in rows if 'NOT' not in r['QUALIFIER'].split('|') and r['SYMBOL'] and r['TAXON ID']=='9606']
  symbols=sorted(set(r['SYMBOL'] for r in good))
  result=dict(id=mid,concept=concept,go_id=go,name=termdict[go]['name'],is_obsolete=termdict[go]['isObsolete'],n_annotations=len(rows),excluded_negative_annotations=len(rows)-len(good),n_human_symbols=len(symbols),members_human_symbols=symbols,source='QuickGO official annotation service',url='https://www.ebi.ac.uk/QuickGO/term/'+go,annotation_sha256=sha(AD/f'{mid}_human_annotations.tsv'),gene_set_static_status='ELIGIBLE_SIZE' if 10<=len(symbols)<=500 else 'NOT_EVALUABLE_SIZE')
  print(mid,len(symbols),flush=True);return result
 with ThreadPoolExecutor(max_workers=3) as pool:mods=list(pool.map(termjob,MODULES))
 dump(CFG/'modules_provisional_official.json',dict(created_utc=now(),go_release=goabout,annotation_release=annotation_about,modules=mods,scope='Fixed concepts resolved before expression association; NO outcome-based member selection',relationships=['is_a','part_of'],excluded_qualifier='NOT',electronic_annotations_included=True))
 attrs=['ensembl_gene_id','external_gene_name','hsapiens_homolog_ensembl_gene','hsapiens_homolog_associated_gene_name','hsapiens_homolog_orthology_type','hsapiens_homolog_orthology_confidence','hsapiens_homolog_perc_id','hsapiens_homolog_perc_id_r1']
 xml='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="mmusculus_gene_ensembl" interface="default">'+''.join('<Attribute name="'+a+'"/>' for a in attrs)+'</Dataset></Query>'
 (AD/'ensembl116_query.xml').write_text(xml,encoding='utf-8')
 get('https://useast.ensembl.org/biomart/martservice?type=registry',AD/'ensembl_registry.xml','text/xml')
 data=get('https://useast.ensembl.org/biomart/martservice?'+urlencode(dict(query=xml)),AD/'mouse_human_ensembl116_all.tsv','text/plain')
 rows=list(csv.reader(io.StringIO(data.decode()),delimiter='\t'))
 if len(rows)<10000 or any(len(x)!=8 for x in rows):raise ValueError('BioMart mapping invalid or incomplete: '+data[:300].decode())
 keys=['mouse_ensembl','mouse_symbol','human_ensembl','human_symbol','orthology_type','confidence','mouse_identity','human_identity']
 mapping=[dict(zip(keys,x)) for x in rows[1:]]
 unique={tuple(r.values()):r for r in mapping}; mapping=list(unique.values())
 one=[r for r in mapping if r['orthology_type']=='ortholog_one2one' and r['human_ensembl'] and r['mouse_ensembl']]
 mc=collections.Counter(r['mouse_ensembl'] for r in one);hc=collections.Counter(r['human_ensembl'] for r in one)
 clean=[r for r in one if mc[r['mouse_ensembl']]==hc[r['human_ensembl']]==1]
 clean_keys={tuple(r.values()) for r in clean}
 for filename,rs in [('mouse_human_one_to_one.csv',clean),('mouse_human_excluded.csv',[r for r in mapping if tuple(r.values()) not in clean_keys])]:
  with (AD/filename).open('w',newline='',encoding='utf-8') as f:
   w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
 for mod in mods:
  member=set(mod['members_human_symbols'])
  orth=[r for r in clean if r['human_symbol'] in member]
  mod['members_mouse_symbols']=sorted({r['mouse_symbol'] for r in orth if r['mouse_symbol']})
  mod['members_human_ensembl']=sorted({r['human_ensembl'] for r in orth})
  mod['members_mouse_ensembl']=sorted({r['mouse_ensembl'] for r in orth})
  mod['n_one_to_one_human_symbols']=len(set(r['human_symbol'] for r in orth))
  mod['n_mouse_symbols']=len(mod['members_mouse_symbols'])
  mod['orthologue_coverage']=mod['n_one_to_one_human_symbols']/mod['n_human_symbols']
  mod['cross_species_static_status']='ELIGIBLE_STATIC' if mod['gene_set_static_status']=='ELIGIBLE_SIZE' and mod['n_mouse_symbols']>=10 and mod['orthologue_coverage']>=0.5 else 'NOT_EVALUABLE_STATIC'
 for suffix,membercol in [('human_symbols','members_human_symbols'),('mouse_symbols','members_mouse_symbols'),('human_ensembl','members_human_ensembl'),('mouse_ensembl','members_mouse_ensembl')]:
  (CFG/f'modules_{suffix}.gmt').write_text('\n'.join('\t'.join([m['id'],m['go_id']+'|'+m['name']]+m[membercol]) for m in mods)+'\n',encoding='utf-8')
 out=dict(created_utc=now(),status='FROZEN_OFFICIAL_MEMBERS_BEFORE_NEW_PUBLIC_ASSOCIATION',go_release=goabout,annotation_release=annotation_about,ensembl_release=116,orthology_source='Ensembl Genes 116 BioMart mmusculus_gene_ensembl',orthology_file='data/annotation/mouse_human_one_to_one.csv',orthology_sha256=sha(AD/'mouse_human_one_to_one.csv'),modules=mods,thresholds=dict(min_genes=10,min_coverage=0.5,max_genes=500),rules=dict(universe='human QuickGO protein symbols; mouse members via official one-to-one mapping only',descendants='is_a,part_of only',negative_annotations='excluded NOT',electronic_annotations='included',duplicate_symbols='set semantics; expression duplicates require independent prespecified rule',coverage='observed_unique_members divided by full frozen human module size; additionally audit species orthologue coverage',C02='ER-stress operationalization; does not represent all ISR branches',C03='myoblast-differentiation operationalization; not a generic cell-cycle score',M04='proteasomal catabolic process operationalization; not all ubiquitin signaling',M05='autophagy operationalization; not all lysosomal functions',selection='No expression or outcome inspected; no size-driven pruning/replacement'))
 dump(CFG/'modules_frozen.json',out)
 dump(AUD/'annotation_mapping_summary.json',dict(time=now(),raw_rows=len(mapping),one_to_one_rows=len(one),unique_one_to_one_rows=len(clean),excluded_rows=len(mapping)-len(clean),type_counts=dict(collections.Counter(r['orthology_type'] or 'no_human_homologue' for r in mapping)),note='Orthology class and bijection required; confidence retained but not used as additional exclusion. No symbol capitalization used.'))
 with (AUD/'annotation_module_summary.csv').open('w',newline='',encoding='utf-8') as f:
  ks=['id','go_id','name','n_human_symbols','n_mouse_symbols','orthologue_coverage','gene_set_static_status','cross_species_static_status'];w=csv.DictWriter(f,fieldnames=ks,extrasaction='ignore');w.writeheader();w.writerows(mods)
 print('COMPLETE',len(clean),flush=True)
if __name__=='__main__':
 try:main()
 finally:dump(AUD/'annotation_download_manifest.json',LOG)
