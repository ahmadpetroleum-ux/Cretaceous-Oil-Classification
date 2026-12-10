from pathlib import Path
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1]; O=R/'results'
b=pd.read_csv(R/'data/biomarkers.csv',index_col=0); h=pd.read_csv(R/'data/hrgc_raw.csv',index_col=0)
assert b.shape==(24,15) and h.shape==(24,87) and b.index.equals(h.index)
assert np.isfinite(b).all().all() and np.isfinite(h).all().all() and (h>0).all().all()
a=pd.read_csv(O/'assignments.csv',index_col=0); assert a.shape==(24,66) and a.index.equals(b.index)
for name,n,keys in [('primary_loo_verified',144,['input','PC','omitted']),('spectral_loo_verified',1440,['input','PC','K','f','omitted']),('weight_grid_complete',1008,['weight','PC','omitted'])]:
 f=pd.read_csv(O/(name+'.csv')); assert len(f)==n and not f.duplicated(keys).any() and f.ARI.between(-1,1).all(); print(name,n,'OK')
for k in ['Biomarker','HRGC','Integrated']:
 for d in ([3] if k=='Integrated' else [2,3]):
  for c in [.5,1,2]:
   z=[np.load(O/f'{k}_{d}_{c}_chain{j}.npy',allow_pickle=False) for j in range(4)]; assert all(x.shape==(5000,24) for x in z)
   z=np.concatenate(z); co=(z[:,:,None]==z[:,None,:]).mean(0); assert np.allclose(co,np.load(O/f'{k}_{d}_{c}_co.npy'),atol=1e-12,rtol=0)
assert len(list(O.glob('*_chain*.npy')))==60
for i,k in enumerate(['Biomarker','HRGC','Integrated']):
 def co(z):return (z[:,:,None]==z[:,None,:]).mean(0)
 g=a.filter(regex=f'^{k}_GMM_').to_numpy().T; s=a.filter(regex=f'^{k}_spectral_').to_numpy().T
 assert g.shape==(2,24) and s.shape==(20,24)
 assert np.allclose((co(g)+co(s))/2,np.load(O/'consensus.npy')[i])
print('PASS: input matrices, 66 partitions, 2592 LOO records, 60 chains, 15 posterior matrices, 3 consensus matrices')
