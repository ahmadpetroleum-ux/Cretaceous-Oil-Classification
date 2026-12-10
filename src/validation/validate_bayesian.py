"""Resume independent chains; summarize only complete settings."""
from bayesian import sampler, scores, OUT, IDS, recovery
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
import argparse

def chain(task):
 kind,d,c,j=task
 path=OUT/f'{kind}_{d}_{c}_chain{j}.npy'
 if path.exists() and np.load(path).shape==(5000,24): return
 z=sampler(scores(kind,d),c,10600,1000+j,checkpoint=path.with_suffix(".checkpoint"))
 np.save(path,z)

def summarize():
 import arviz as az
 rows=[]; diagnostics=[]
 for kind in ['Biomarker','HRGC','Integrated']:
  for d in ([3] if kind=='Integrated' else [2,3]):
   for c in [.5,1,2]:
    paths=[OUT/f'{kind}_{d}_{c}_chain{j}.npy' for j in range(4)]
    if not all(p.exists() for p in paths):continue
    a=np.stack([np.load(p) for p in paths]); z=a.reshape(-1,24)
    np.save(OUT/f'{kind}_{d}_{c}_co.npy',np.mean(z[:,:,None]==z[:,None,:],axis=0))
    ref=pd.read_csv(OUT/'assignments.csv',index_col=0)[f'{kind}_GMM_{d}'].to_numpy()
    groups={','.join(IDS[g]):g for g in [np.flatnonzero(ref==k) for k in np.unique(ref)]+[np.array([5,6]),np.array([9,21])]}
    for name,g in groups.items():
     t,e=recovery(z,g);rows.append((kind,d,c,name,100*t.mean(),100*e.mean()))
    t,e=recovery(z,np.array([5,6])); occ=np.array([len(np.unique(q)) for q in z]);
    for name,q in [('occupied',occ),('pair',t),('exclusive',e)]:
     q=q.reshape(4,5000).astype(float); vals=[np.nan]*4 if np.ptp(q)==0 else [float(az.rhat(q)),float(az.ess(q,method='bulk')),float(az.ess(q,method='tail',prob=(.05,.95))),float(az.mcse(q))];diagnostics.append((kind,d,c,name,*vals))
 pd.DataFrame(rows,columns=['input','PC','c','members','together_pct','exact_pct']).to_csv(OUT/'bayesian_verified.csv',index=False)
 pd.DataFrame(diagnostics,columns=['input','PC','c','quantity','rhat','bulk_ess','tail_ess','mcse']).to_csv(OUT/'bayesian_diagnostics_verified.csv',index=False)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--all',action='store_true');p.add_argument('--workers',type=int,default=4);args=p.parse_args()
 tasks=[(k,d,c,j) for k in ['Biomarker','HRGC','Integrated'] for d in ([3] if k=='Integrated' else [2,3]) for c in [.5,1,2] for j in range(4)] if args.all else [('Biomarker',3,.5,j) for j in range(4)]
 with ProcessPoolExecutor(max_workers=args.workers) as pool:list(pool.map(chain,tasks))
 summarize()
