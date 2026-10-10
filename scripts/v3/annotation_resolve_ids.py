"""Normalize official protein annotations to stable Ensembl genes before freeze.
Fixes QuickGO SYMBOL fields that can be protein accessions/obsolete synonyms.
This is an annotation-only correction; no study expression is accessed.
"""
import annotation_build as a
from pathlib import Path
from urllib.parse import urlencode
from collections import defaultdict
import csv,io,json

attrs=['ensembl_gene_id','external_gene_name','uniprotswissprot','uniprotsptrembl']
xml='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default">'+''.join('<Attribute name="'+x+'"/>' for x in attrs)+'</Dataset></Query>'
(a.AD/'ensembl116_human_uniprot_query.xml').write_text(xml)
raw=a.get('https://useast.ensembl.org/biomart/martservice?'+urlencode(dict(query=xml)),a.AD/'ensembl116_human_uniprot_all.tsv','text/plain')
rows=list(csv.reader(io.StringIO(raw.decode()),delimiter='\t'))
assert len(rows)>20000 and all(len(r)==4 for r in rows)
up=defaultdict(set); ensym={}
for eid,sym,sw,tr in rows[1:]:
 ensym[eid]=sym
 for p in [sw,tr]:
  if p:up[p].add(eid)
with (a.AD/'human_gene_symbol_map.tsv').open('w',newline='',encoding='utf-8') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['gene_id','symbol'])
 for eid in sorted(ensym):w.writerow([eid,ensym[eid]])
prov=json.loads((a.CFG/'modules_provisional_official.json').read_text())
oldpath=a.CFG/'modules_frozen.json'
if oldpath.exists() and not (a.AD/'modules_before_id_resolution.json').exists():
 (a.AD/'modules_before_id_resolution.json').write_bytes(oldpath.read_bytes())
one=list(csv.DictReader((a.AD/'mouse_human_one_to_one.csv').open()))
byhuman={r['human_ensembl']:r for r in one}
mods=[];resolved=[];excluded=[]
for m0 in prov['modules']:
 m=m0.copy();annotations=list(csv.DictReader((a.AD/f"{m['id']}_human_annotations.tsv").open(),delimiter='\t'));eids=set()
 for r in annotations:
  if 'NOT' in r['QUALIFIER'].split('|'):continue
  uid=r['GENE PRODUCT ID'];es=up.get(uid,set())
  rec={'module_id':m['id'],'uniprot_id':uid,'original_quickgo_symbol':r['SYMBOL'],'go_term':r['GO TERM'],'evidence':r['GO EVIDENCE CODE']}
  if len(es)!=1:
   excluded.append(rec|{'reason':'UNMAPPED_UNIPROT' if not es else 'AMBIGUOUS_MULTIGENE_UNIPROT','mapped_genes':'|'.join(sorted(es))});continue
  eid=next(iter(es));eids.add(eid);resolved.append(rec|dict(human_ensembl=eid,human_symbol=ensym[eid]))
 orth=[byhuman[e] for e in sorted(eids) if e in byhuman]
 m['raw_quickgo_symbol_count']=m['n_human_symbols']
 m['members_human_ensembl']=sorted(eids)
 m['members_human_symbols']=sorted({ensym[e] for e in eids if ensym[e]})
 m['members_mouse_ensembl']=sorted({r['mouse_ensembl'] for r in orth})
 m['members_mouse_symbols']=sorted({r['mouse_symbol'] for r in orth if r['mouse_symbol']})
 m['n_human_genes']=len(eids);m['n_human_symbols']=len(m['members_human_symbols']);m['n_mouse_symbols']=len(m['members_mouse_symbols']);m['n_one_to_one_human_symbols']=len({r['human_symbol'] for r in orth})
 m['orthologue_coverage']=len(orth)/len(eids)
 m['gene_set_static_status']='ELIGIBLE_SIZE' if 10<=len(eids)<=500 else 'NOT_EVALUABLE_SIZE'
 m['cross_species_static_status']='ELIGIBLE_STATIC' if m['gene_set_static_status']=='ELIGIBLE_SIZE' and len(orth)>=10 and m['orthologue_coverage']>=.5 else 'NOT_EVALUABLE_STATIC'
 mods.append(m)
 print(m['id'],m['raw_quickgo_symbol_count'],'->',m['n_human_genes'],m['n_mouse_symbols'],m['gene_set_static_status'],flush=True)
for filename,rs in [('go_gene_membership_resolved.csv',resolved),('go_protein_mapping_excluded.csv',excluded)]:
 with (a.AD/filename).open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
for suffix,col in [('human_symbols','members_human_symbols'),('mouse_symbols','members_mouse_symbols'),('human_ensembl','members_human_ensembl'),('mouse_ensembl','members_mouse_ensembl')]:
 (a.CFG/f'modules_{suffix}.gmt').write_text('\n'.join('\t'.join([m['id'],m['go_id']+'|'+m['name']]+m[col]) for m in mods)+'\n',encoding='utf-8')
out=dict(created_utc=a.now(),status='FROZEN_OFFICIAL_MEMBERS_BEFORE_NEW_PUBLIC_ASSOCIATION',annotation_normalization_revision=2,go_release=prov['go_release'],annotation_release=prov['annotation_release'],ensembl_release=116,orthology_source='Ensembl Genes 116 BioMart mmusculus_gene_ensembl',orthology_file='data/annotation/mouse_human_one_to_one.csv',orthology_sha256=a.sha(a.AD/'mouse_human_one_to_one.csv'),modules=mods,thresholds=dict(min_genes=10,min_coverage=.5,max_genes=500),rules=dict(universe='Official QuickGO human UniProtKB protein annotation mapped by Ensembl116 UniProt accession to unique human stable gene ID; mouse membership via official one-to-one only',protein_to_gene='UniProt accession mapping; drop unmapped and multigene ambiguous proteins; never uppercase mouse symbol',descendants='is_a,part_of only',negative_annotations='excluded NOT',electronic_annotations='included',coverage='observed_unique_member_gene_count divided by frozen full human module stable gene count; audit species-specific denominator additionally',C02='ER-stress operationalization; does not represent all ISR branches',C03='myoblast differentiation; not a generic cell-cycle score',M04='proteasomal catabolic process; not all ubiquitin signaling',M05='autophagy; not all lysosomal functions',selection='No expression or association accessed; no size-driven pruning/replacement',correction='QuickGO SYMBOL may be protein accession or legacy synonym; normalized ALL sets uniformly through official stable-ID mapping before public outcome lock'))
a.dump(a.CFG/'modules_frozen.json',out)
with (a.AUD/'annotation_module_summary.csv').open('w',newline='',encoding='utf-8') as f:
 ks=['id','go_id','name','raw_quickgo_symbol_count','n_human_genes','n_human_symbols','n_mouse_symbols','orthologue_coverage','gene_set_static_status','cross_species_static_status'];w=csv.DictWriter(f,fieldnames=ks,extrasaction='ignore');w.writeheader();w.writerows(mods)
a.dump(a.AUD/'annotation_id_resolution_audit.json',dict(time=a.now(),source_url='https://useast.ensembl.org/biomart/martservice',source_sha256=a.sha(a.AD/'ensembl116_human_uniprot_all.tsv'),resolved_annotations=len(resolved),excluded_annotations=len(excluded),correction='Uniform stable gene normalization before public outcome lock',downloads=a.LOG))
with (a.CFG/'modules_membership.csv').open('w',newline='',encoding='utf-8') as f:
 w=csv.writer(f);w.writerow(['module_id','go_id','human_ensembl','human_symbol','mouse_ensembl','mouse_symbol','one_to_one_mapped'])
 for m in mods:
  for e in m['members_human_ensembl']:
   o=byhuman.get(e,{});w.writerow([m['id'],m['go_id'],e,ensym[e],o.get('mouse_ensembl',''),o.get('mouse_symbol',''),bool(o)])
