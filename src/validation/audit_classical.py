import pandas as pd
import numpy as np
from pathlib import Path
R=Path(__file__).resolve().parent; O=R/'results'
b=pd.read_csv(O/'bic.csv'); t=pd.read_csv(R/'data/reported_table_3.csv'); rows=[]
for (kind,d),g in b.groupby(['input','PC']):
 col=f'{kind} ({d} PCs)'; orig=t[col].to_numpy(); g=g.sort_values('K'); vals=g.BIC.to_numpy()
 for k,a,v in zip(g.K,orig,vals): rows.append((kind,d,k,a,v,v-a,k==np.argmin(orig)+1,k==np.argmin(vals)+1))
pd.DataFrame(rows,columns=['input','PC','K','reported','reproduced','difference','reported_selected','reproduced_selected']).to_csv(O/'table3_audit.csv',index=False)
w=pd.read_csv(O/'weight_grid_complete.csv'); assert len(w)==1008 and not w.duplicated(['weight','PC','omitted']).any(); assert w.groupby(['weight','PC']).size().eq(24).all()
s=w.groupby(['weight','PC']).agg(K=('K','first'),mean_ARI=('ARI','mean'),min_ARI=('ARI','min')).reset_index(); s.to_csv(O/'weight_grid_audit.csv',index=False)
p=s.pivot(index='weight',columns='PC',values='mean_ARI'); p.columns=['mean_2PC','mean_3PC']; p['difference']=p.mean_2PC-p.mean_3PC; p.to_csv(O/'weight_dimension_comparison.csv')
l=pd.read_csv(O/'integrated_loo_verified.csv'); assert len(l)==48; l=l.groupby('PC').ARI.agg(['mean','min']).reset_index(); l['reported_mean']=[.983,.747]; l['difference']=l['mean']-l.reported_mean; l.to_csv(O/'integrated_loo_audit.csv',index=False)
