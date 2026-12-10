"""Export manuscript tables from saved partitions, refits and posterior draws."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
D=ROOT/'data'; R=ROOT/'results'; T=ROOT/'tables'; T.mkdir(exist_ok=True)
a=pd.read_csv(R/'assignments.csv',index_col=0)
def members(s):
 return ['S'+str(i) for part in s.split(',') for ns in [list(map(int,re.findall(r'\d+',part)))] for i in range(ns[0],ns[-1]+1)]
def events(z,idx):
 same=z==z[:,idx[0],None]; together=same[:,idx].all(axis=1); return together,together&(same.sum(axis=1)==len(idx))
b=pd.read_csv(R/'bic.csv'); p=b.pivot(index='K',columns=['input','PC'],values='BIC'); p=p[[(k,d) for k in ['Biomarker','HRGC','Integrated'] for d in [2,3]]]; p.columns=[f'{k} ({d} PCs)' for k,d in p.columns]; p.to_csv(T/'table3.csv',float_format='%.2f')
f=pd.read_csv(D/'reported_table_4.csv'); groups={}
for i,row in f.iterrows():
 k,g,s=row.iloc[:3]; idx=a.index.get_indexer(members(s)); assert (idx>=0).all(); groups[k,g]=idx
 z=a[[c for c in a if c.startswith(k+'_spectral_')]].to_numpy().T; assert len(z)==20
 t,e=events(z,idx); assert f.iloc[i,4]==f'{t.sum()}/20' and f.iloc[i,5]==f'{e.sum()}/20'
 f.iloc[i,4:6]=[f'{t.sum()}/20',f'{e.sum()}/20']
f.to_csv(T/'table4.csv',index=False)
for n in [5,7]:
 f=pd.read_csv(D/f'reported_table_{n}.csv')
 for i,row in f.iterrows():
  k,g=row.iloc[:2]; idx=groups[k,g] if n==5 else a.index.get_indexer(g.split('–'))
  for j,c in enumerate([.5,1,2]):
   z=np.concatenate([np.load(R/f'{k}_3_{c}_chain{h}.npy') for h in range(4)]); assert z.shape==(20000,24)
   t,e=events(z,idx); f.iloc[i,2+2*j:4+2*j]=[100*t.mean(),100*e.mean()]
 f.to_csv(T/f'table{n}.csv',index=False,float_format='%.3f')
f=pd.read_csv(D/'reported_table_6.csv'); z=pd.read_csv(R/'table6_refits.csv')
for i,row in f.iterrows():
 q=z[z.group==row.iloc[0]]; n=int(q.exact.sum()); d=int(q.eligible.sum()); assert row.iloc[3]==f'{n}/{d}'; f.iloc[i,3:5]=[f'{n}/{d}',100*n/d]
f.to_csv(T/'table6.csv',index=False,float_format='%.2f')
for n,name in [(1,'hrgc_raw'),(2,'biomarkers')]:
 pd.read_csv(D/f'{name}.csv').to_csv(T/f'table{n}_input_matrix.csv',index=False)
print('Exported tables 1–7; Table 6 uses saved refit records.')
