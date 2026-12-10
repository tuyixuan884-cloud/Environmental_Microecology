"""Flag feature-specific fit warnings; retain raw output and create validated tables."""
from pathlib import Path
import re,sys
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
out=Path(sys.argv[1]); records=[];summaries=[]
for kind in ['bacteria','fungi']:
    base=out/kind/'DA';valid={}
    for f in base.glob('*__all_three.csv'):
        key=f.name.removesuffix('__all_three.csv');bad=set()
        for ref in ['Home','Office']:
            log=base/(key+'__'+ref)/'maaslin2.log'
            last=None
            for line in log.read_text().splitlines():
                hit=re.search(r'Fitting model to feature number (\d+), (.+)$',line)
                if hit:last=hit.group(2)
                if 'a warning was issued' in line or 'returning NA' in line:
                    if last:bad.add(last);records.append(dict(kingdom=kind,model=key,reference=ref,feature=last,log_message=line))
        d=pd.read_csv(f);d['fit_review_required']=d.feature.isin(bad)|~np.isfinite(d.pval)|~np.isfinite(d.coef)
        ps=d.pval.mask(d.fit_review_required,1.).to_numpy()
        d['q_validated_all_three_BH']=false_discovery_control(ps,method='bh')
        d['supported_validated']=(d.q_validated_all_three_BH<.05)&~d.fit_review_required
        d.to_csv(base/(key+'__validated.csv'),index=False);valid[key]=d
        if key=='with_sampling_batch__with_task':
            d[d.feature.isin(['Staphylococcus','Pseudomonas','Malassezia'])].to_csv(base/'focus_genera_validated.csv',index=False)
    x=valid['with_sampling_batch__without_task'];y=valid['with_sampling_batch__with_task']
    d=x.merge(y,on=['feature','contrast'],suffixes=('_without_task','_with_task'),how='outer')
    d['same_direction']=np.sign(d.coef_without_task)==np.sign(d.coef_with_task)
    d.to_csv(base/'comparison_task_validated.csv',index=False)
    for c,g in d.groupby('contrast'):
        a=g.supported_validated_without_task;b=g.supported_validated_with_task
        summaries.append(dict(kingdom=kind,contrast=c,tests=len(g),significant_without_task=int(a.sum()),significant_with_task=int(b.sum()),retained=int((a&b).sum()),retained_same_direction=int(g.loc[a&b,'same_direction'].sum()),lost=int((a&~b).sum()),gained=int((~a&b).sum())))
pd.DataFrame(records).to_csv(out/'DA_feature_warning_audit.csv',index=False)
pd.DataFrame(summaries).to_csv(out/'DA_comparison_summary_validated.csv',index=False)
