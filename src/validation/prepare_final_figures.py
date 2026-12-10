"""Derive final figure inputs from saved refits and partitions."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[2]; r=root/'results'
p=r/'figure11_final'; p.mkdir(exist_ok=True)
a=pd.read_csv(r/'primary_loo_verified.csv'); assert len(a)==144
s=a.groupby(['input','PC'],sort=False).ARI.agg(['mean','min','size']).reset_index(); s.to_csv(p/'figure11_primary_summary.csv',index=False)
w=pd.read_csv(r/'weight_grid_complete.csv'); assert len(w)==1008
w.groupby(['weight','PC']).agg(K=('K','first'),BIC=('BIC','first'),mean_ARI=('ARI','mean'),min_ARI=('ARI','min'),n=('ARI','size')).to_csv(p/'figure11_weight_summary.csv')
p=r/'figure12_final'; p.mkdir(exist_ok=True)
a=pd.read_csv(r/'assignments.csv',index_col=0); m=pd.read_csv(root/'data/reservoir_mapping.csv').set_index('sample_id').loc[a.index]; names=['Sarvak','Kazhdumi','Light Gadvan','Heavy Gadvan','Fahliyan']; groups=[np.flatnonzero(m.reservoir_group==n) for n in names]; assert sorted(np.concatenate(groups))==list(range(24))
def co(z): return (z[:,:,None]==z[:,None,:]).mean(0)
cs=[]
for k in ['Biomarker','HRGC','Integrated']:
 g=a.filter(regex=f'^{k}_GMM_').to_numpy().T; h=a.filter(regex=f'^{k}_spectral_').to_numpy().T; assert g.shape==(2,24) and h.shape==(20,24); cs.append((co(g)+co(h))*50)
cs.append(np.mean(cs,axis=0))
for j,c in enumerate(cs):
 v=np.array([[c[np.ix_(g,h)][~np.eye(len(g),dtype=bool)].mean() if i==l else c[np.ix_(g,h)].mean() for l,h in enumerate(groups)] for i,g in enumerate(groups)])
 pd.DataFrame(c,index=a.index,columns=a.index).to_csv(p/f'sample_{j}.csv'); pd.DataFrame(v,index=names,columns=names).to_csv(p/f'reservoir_{j}.csv')
print('Prepared Figure 11 and 12 inputs from saved results.')
