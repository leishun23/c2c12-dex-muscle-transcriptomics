from pathlib import Path
import json,hashlib
from datetime import datetime,timezone
import pandas as pd
import numpy as np
from muscle_paths import run_root
R=run_root();ROOT=R.parent;D=R/'results/private'
e=pd.read_csv(D/'all_genes_effects.csv.gz'); n=pd.read_csv(D/'normalized_expression.csv.gz');man=pd.read_csv(D/'sample_manifest.csv');q=pd.read_csv(D/'sample_qc.csv');loo=pd.read_csv(D/'leave_one_sample_out_all_genes.csv.gz');ls=pd.read_csv(D/'leave_one_sample_out_stability_candidates.csv');ed=pd.read_csv(D/'edger_fractional_ql_sensitivity.csv.gz');a=pd.read_csv(D/'deseq2_filterByExpr_sensitivity.csv.gz')
s=json.loads((R/'audit/private_execution_summary.json').read_text());lock=json.loads((R/'config/PRIVATE_DE_PLAN_LOCK.json').read_text()); counts=pd.read_csv(R/'data/private/counts_fractional_control_dex_6samples_all_genes.csv');S=lock['samples']
checks=[]
def check(name,v):checks.append({'check':name,'passed':bool(v)})
check('all_78298_genes_preserved',len(e)==78298 and len(n)==78298)
check('unique_stable_gene_ids',e.gene_id.is_unique)
check('six_exact_samples',man['sample'].tolist()==S and q['sample'].tolist()==S)
check('six_LOSO_models',set(loo.drop_sample)==set(S) and s['n_LOSO']==6)
check('LOSO_each_14292_genes',all(loo.groupby('drop_sample').size()==14292))
check('legacy_filter_exact',np.array_equal(e.passed_primary_filter, (np.rint(counts[S]).ge(10).sum(axis=1)>=3)))
check('normalization_from_six_samples_only',np.allclose(n[S].to_numpy(),np.rint(counts[S].to_numpy())/q.sizeFactor.to_numpy(),rtol=1e-12,atol=1e-9))
check('valid_p_FDR_ranges',all(e[k].dropna().between(0,1).all() for k in ['pvalue','padj']))
tested=e[e.log2FoldChange.notna()];check('finite_effect_SE_and_CI',np.isfinite(tested[['log2FoldChange','lfcSE','CI95_low','CI95_high']]).all().all())
check('CI_contains_estimate',((tested.CI95_low<=tested.log2FoldChange)&(tested.log2FoldChange<=tested.CI95_high)).all())
check('all_genes_have_explicit_status',e.status.notna().all())
check('primary_hash_unchanged',hashlib.sha256((R/'data/private/counts_fractional_control_dex_6samples_all_genes.csv').read_bytes()).hexdigest()==lock['input_sha256'])
check('lock_precedes_execution',pd.Timestamp(lock['lock_time_utc'])<pd.Timestamp(s['completed_utc'],tz='UTC'))
check('source_method_verified',man.quantifier.str.contains('verified_vendor').all())
check('independence_not_overstated',man.independence_evidence.str.contains('prior_summary').all())
check('no_assumed_pairing',(man.pairing=='NOT_ASSUMED').all())
check('alternative_model_same_gene_set',set(ed.gene_id)==set(e.loc[e.passed_primary_filter,'gene_id']))
check('all_outlier_and_low_count_NA_retained',len(e.status.value_counts())>=2)
qc={'time_utc':datetime.now(timezone.utc).isoformat(),'passed':sum(x['passed'] for x in checks),'total':len(checks),'checks':checks}
(R/'audit/private_QC.json').write_text(json.dumps(qc,indent=2),encoding='utf8')
panel=e[e.gene_name.isin(lock['candidate_panel'])].copy().set_index('gene_name').loc[lock['candidate_panel']].reset_index()
panel=panel.merge(ed[['gene_id','logFC','FDR']],on='gene_id',how='left').merge(ls[['gene_id','LOSO_same_direction','LOSO_min_log2FC','LOSO_max_log2FC']],on='gene_id',how='left').merge(a[['gene_id','log2FoldChange','padj']].rename(columns={'log2FoldChange':'filterByExpr_log2FC','padj':'filterByExpr_FDR'}),on='gene_id',how='left')
panel.to_csv(D/'candidate_integrated_sensitivity.csv',index=False)
head='|基因|DEX/Control FC|log2FC [95% CI]|DESeq2 FDR|edgeR FDR|LOSO同方向次数|\n|---|---:|---|---:|---:|---:|\n'
def p(v):return 'NA' if pd.isna(v) else f'{v:.4g}'
table=head+'\n'.join(f'|{r.gene_name}|{r.fold_change_DEX_over_Control:.4f}|{r.log2FoldChange:.3f} [{r.CI95_low:.3f}, {r.CI95_high:.3f}]|{p(r.padj)}|{p(r.FDR)}|{int(r.LOSO_same_direction)}/6|' for r in panel.itertuples())
text=f'''# 自有DEX六样本再分析：有限证据扰动参照

本轮已实际从完整78,298行矩阵重新运行DESeq2、一个edgeR QL敏感性、预设filterByExpr过滤敏感性和6次全基因留一样本拟合。Atp2a2仍未达到全基因FDR<0.05，S100a4仍下调。**本轮是分支C的旧estimated-count一致性再分析，尚未恢复样本特异有效长度，不能称为已修复全部RNA-seq定量偏倚。**

## 输入与实际统计单位

仅V1/V2/V3（Control，供应商标签Vehicle）和DEX1/DEX2/DEX3（DEX），成熟分化C2C12、DEX 75 μM×24 h。共有6个测序样本；独立培养3+3来自既有摘要，未升级为原实验记录已核验。没有编号配对。溶剂成分、分化天数/血清、提取/建库批次、链特异性、参考注释版本仍未知。首个FASTQ read提示两种flowcell分布，各组均涉及两种，但只读首条不能代表完整测序批次。

供应商STAR→Salmon记录、原count/FPKM区别、目标六count列逐值等同性、来源SHA及样本组别表均已核验。其他组不参与任何本轮模型。详见`audit/PROVENANCE_CHAIN.md`与`audit/private_vendor_audit.json`。

## 已锁定并实际运行的方法

真实锁定时间：{lock['lock_time_utc']}，发生在V3新拟合之前；已知私有结果暴露，不是假装盲法或预注册。旧round(count)>=10且至少3/6样本的过滤保留{s['n_retained']:,}行；直接对fractional count使用相同阈值为14,261行，两者不能混写。DESeq2 {s['deseq2_version']} `~group`、DEX-Control、Wald、BH、alpha=0.05，未收缩log2FC，保留95% Wald CI及P/FDR的NA原因，不改变样本或阈值。edgeR {s['edgeR_version']}为fractional counts、TMM、同基因集、明确legacy QL模型，属于同一长度限制下的敏感性，不能独立修复来源偏倚。

另外以edgeR filterByExpr预设规则保留{s['n_filterByExpr']:,}行并执行同一DESeq2，保留全部结果，不选择较显著版本。6次LOSO每次重新估计size factors/离散度，固定原14,292行基因宇宙；每次2对3个样本，属于影响诊断，不能称独立复现。没有深度学习、WGCNA或临床预测。

## 新拟合结果

主旧一致性分支FDR<0.05共{s['n_primary_FDR05']:,}行，上调{s['n_primary_up_FDR05']:,}、下调{s['n_primary_down_FDR05']:,}。这个大数量说明处理相关RNA差异广泛，也可能包含未知批次/成熟度/细胞状态差异；不是共同病因证据。

{table}

表中FDR=0为数值下溢，不能解释为真概率0。完整候选敏感性表是`results/private/candidate_integrated_sensitivity.csv`，包含替代过滤和LOSO最小/最大效应。

与旧onlyDEX DESeq2全基因结果比较：最大绝对log2FC差{s['max_abs_legacy_log2FC_delta']:.6g}，最大绝对FDR差{s['max_abs_legacy_padj_delta']:.6g}。实际运行的R/包版本和完整日志已经保留，不强制数值完全吻合旧版本。

## QC、遗漏和有效解释

全78,298行及未检验原因已保存，不只报告14,292受检行或38候选。无重复稳定ID、负数或非有限输入；非空symbol有317重复，不能按symbol任意拼接。无基于显著性或PCA删除的样本。供应商六样本clean Q30范围95.27%–95.84%、唯一比对比例91.51%–93.41%，是供应商原QC复核，不是本轮重比对。PCA与相关/距离表用于异常线索，不作为肌萎缩或方法成功证明。

本轮程序核查{qc['passed']}/{qc['total']}通过（`audit/private_QC.json`），不代表实验独立性、批次或长度问题已经解决。12个目标PE FASTQ共20.79 GiB真实存在，保存供应商MD5并检查首记录；未重新计算全FASTQ校验和。当前可用RAM、缺量化软件/参考和建库信息等回源证据见来源链。没有重新比对FASTQ，也没有构造tximport有效长度。

因此可以把结果用于**受限证据等级的DEX RNA扰动排序和固定程序比较**。Atp2a2不显著不证明SERCA2活性正常；S100a4 RNA下调不证明分泌下降；Fbxo32/Trim63升高是转录响应，未检测的MyHC、肌管直径、蛋白活性、Ca2+、Cys674修饰和因果关系一律不补造。仅此6样本不能分离DEX直接药理效应和萎缩介导效应。

## 输出与恢复命令

- `results/private/all_genes_effects.csv.gz`：全基因效应、SE/CI、统计量、P/FDR、NA理由。
- `results/private/normalized_expression.csv.gz`：6样本DESeq2归一化表达；无长度校正。
- `results/private/leave_one_sample_out_all_genes.csv.gz`：全部6次LOSO。
- `results/private/edger_fractional_ql_sensitivity.csv.gz`与`deseq2_filterByExpr_sensitivity.csv.gz`。
- `results/private/sample_manifest.csv`、QC/图来源表、`figures/private_QC_and_candidates.png`。
- `config/PRIVATE_DE_PLAN_LOCK.json`及来源addendum；`logs/private_reanalysis.log`；`audit/private_R_sessionInfo.txt`。

恢复时优先检查现有`audit/private_execution_summary.json`、源哈希和QC；均匹配则复用，不重跑模型。仅复核报告命令：`V3_RUN/.venv/Scripts/python.exe V3_RUN/scripts/private_finalize.py`。
'''
if (D/'modules/module_coverage.csv').exists():
 cov=pd.read_csv(D/'modules/module_coverage.csv');cam=pd.read_csv(D/'modules/camera.csv');rot=pd.read_csv(D/'modules/mroast.csv');me=pd.read_csv(D/'modules/module_score_effects.csv');me=me[me.model=='group']
 mt=cov.merge(cam[['module','Direction','PValue']].rename(columns={'PValue':'camera_P'}),on='module',how='left').merge(rot[['module','PValue']].rename(columns={'PValue':'mroast_P'}),on='module',how='left').merge(me[['module','beta','CI_low','CI_high']],on='module',how='left')
 mh='|模块|可用/冻结symbol|camera方向|camera原始P|mroast原始P|rank分数组差[95% CI]|\n|---|---:|---|---:|---:|---|\n'
 rows=[]
 for z in mt.itertuples():
  direction=z.Direction if pd.notna(z.Direction) else 'NOT_EVALUABLE'
  effect=f'{z.beta:.3f} [{z.CI_low:.3f}, {z.CI_high:.3f}]' if pd.notna(z.beta) else 'NOT_EVALUABLE'
  rows.append(f'|{z.module}|{z.mapped_size}/{z.frozen_size}|{direction}|{p(z.camera_P)}|{p(z.mroast_P)}|{effect}|')
 text+='\n## 冻结模块的私有扰动响应\n\n已在公共新关联方案锁定之后、固定官方映射和模块下完成TMM-voom（同14,292主受检基因）、camera（相关性0.01）、mroast（9,999次模型旋转、seed=20260926）和六样本内标准化rank分数OLS。这里的旋转不是把6样本伪称为上万独立标签置换。11,279个可表达一对一同源去重symbol进入rank背景；人鼠原始表达没有拼接。下表的P为原始值，正式判定使用根整合结果中各独立检验家族的BH n=54；不能以局部软件默认FDR替代全家族校正。\n\n'+mh+'\n'.join(rows)+'\n\nM01钙转运模块只有9个可用映射基因，未满足事前最少10个标准，因此**不可评价**，不能用Atp2a2单基因方向替代模块结论。M02收缩和M03氧化磷酸化的camera方向为下；GC/应激对照在rank/mroast与competitive camera中的不同结果反映检验对象不同，不能挑选显著方法宣称特异性。ATP2A2去目标基因敏感性在可评价且去除后仍≥10个成员的M05/C02已执行；M01不因去除目标而放宽阈值。完整结果含原始分数、z分数、SE/CI、coverage和不可评价状态，均在`results/private/modules/`。\n'
(R/'reports/PRIVATE_DEX_REANALYSIS_CN.md').write_text(text,encoding='utf8')
print(json.dumps(qc,indent=2));print(panel[['gene_name','fold_change_DEX_over_Control','padj','FDR','LOSO_same_direction']].to_string(index=False))
assert qc['passed']==qc['total'],'Private QC has failures'
