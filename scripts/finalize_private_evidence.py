from pathlib import Path
import csv,json,hashlib
import os
R=Path(os.environ['C2C12_BRIEF_RUN_ROOT']).resolve()
V=Path(json.loads((R/'audit/INPUT_PROVENANCE.json').read_text())['source_root'])
vendor=Path(os.environ['C2C12_VENDOR_REPORT'])
expected={'NGS03132.html':'3c40e1a20998ed5ef22c60a81d98f93858784f645f3c97cb13b97cc7ab79dcd8','02_Counts/count_fpkm_matrix.tsv':'e97df62a52346c6d1c5014d9a385359b6109caa77c56a62c67b4ade973b5b5d3','01_QC/qc.txt':'9d4b7e47a360e02f531aa7b6b048c629cf7e3da9cd5b6b314ee459d4acdb041a','01_QC/mapped.txt':'0c903ca49836c5e12ebcd93222d85f8f567463753f5d742a098b6af3353b8bf8'}
audit=[]
for name,sha in expected.items():
 p=vendor/name
 actual=hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None
 audit.append({'relative_source':name,'expected_sha256':sha,'actual_sha256':actual,'matches_v3':actual==sha})
assert all(x['matches_v3'] for x in audit)
(R/'audit/vendor_source_hash_recheck.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
qc=list(csv.DictReader((vendor/'01_QC/qc.txt').open(encoding='utf-8-sig'),delimiter='\t'))
mp=list(csv.DictReader((vendor/'01_QC/mapped.txt').open(encoding='utf-8-sig'),delimiter='\t'))
print('qc_fields',list(qc[0]),'map_fields',list(mp[0]))
targets={'V1','V2','V3','DEX1','DEX2','DEX3'}
for label,rows in [('private_six_sample_vendor_qc',qc),('private_six_sample_vendor_mapping',mp)]:
 key=list(rows[0])[0];subset=[r for r in rows if r[key] in targets]
 assert len(subset)==6
 with (R/f'results/{label}.csv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(subset)
(R/'reports/PRIVATE_SOURCE_RECHECK_CN.md').write_text('''# 私有输入补充核验

在已授权三个目录内只读扫描：onlyDEX 87 个文件、原始数据目录 36 个、供应商报告目录 2291 个。新检索没有发现 quant.sf、样本特异有效长度、tx2gene/完整参考注释或原始培养/批次记录。没有重新定量。四个供应商核心文件当前 SHA-256 与 V3 已审计版本逐一相同，因此复用原 V3 的计数来源核验，未重选固定 200 基因。

精简目录的 sample_manifest.csv 写有 independent_culture，并把来源标为 user_confirmation_2026-09-21；它是既有派生清单，不能替代培养/分样/批次原始记录。本稿仍写每组 3 个样本，独立生物重复性保留 AUTHOR_CONFIRM。数值编号不建立配对。

补充导出的两个 QC 表只含 V1/V2/V3 和 DEX1/DEX2/DEX3。供应商 clean_total_reads 计读段，STAR total_reads 数值为其一半，符合成对片段计数差异；这不是样本丢失证据。Q30 和 unique-mapping 百分比保持供应商口径，不用来证明实验独立或排除批次混杂。平台、链特异性、RNA 完整性、培养条件及完整命令未知，不凭经验补填。

未上传私有数据，未读取私人凭证，未修改原文件。缺项形成作者请求清单；科学分析未因此被静默替换。
''',encoding='utf-8')
print('VENDOR_HASHES_4_OF_4_PASS')
