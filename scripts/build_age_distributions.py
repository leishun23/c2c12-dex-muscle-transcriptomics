"""Exact age-table calculation extracted from the historical handoff renderer.
The renderer's static execution narratives are not executed or used as new logs.
"""
from pathlib import Path
import os, json
import pandas as pd
R=Path(os.environ['C2C12_BRIEF_RUN_ROOT']).resolve()
S=Path(json.loads((R/'audit/INPUT_PROVENANCE.json').read_text())['source_root'])
original=pd.read_csv(S/'results/integration/D_to_H_program_sample_scores.csv')
retained=pd.read_csv(R/'results/strict_reference_retained_scores.csv')
ages=[]
for label,data in [('ORIGINAL',original),('STRICT',retained)]:
    for (cohort,group),dd in data.groupby(['cohort','group']):
        ages.append(dict(analysis=label,cohort=cohort,group=group,N=len(dd),age_min=dd.age.min(),
            age_q25=dd.age.quantile(.25),age_median=dd.age.median(),age_q75=dd.age.quantile(.75),age_max=dd.age.max(),age_mean=dd.age.mean(),age_SD=dd.age.std(ddof=1)))
pd.DataFrame(ages).to_csv(R/'results/reference_sensitivity_age_distributions.csv',index=False)
