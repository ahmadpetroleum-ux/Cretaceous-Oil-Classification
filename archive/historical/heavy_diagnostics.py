import numpy as np, pandas as pd, arviz as az
from validate_bayesian import recovery, OUT
rows=[]
for c in [.5,1,2]:
 paths=[OUT/f'HRGC_3_{c}_chain{j}.npy' for j in range(4)]
 if not all(p.exists() for p in paths): continue
 a=np.stack([np.load(p) for p in paths]); t,e=recovery(a.reshape(-1,24),np.array([9,21]))
 for name,q in [('together',t),('exact',e)]:
  q=q.reshape(4,5000).astype(float); rows.append([c,name,q.mean()*100,float(az.rhat(q)),float(az.ess(q,method='bulk')),float(az.ess(q,method='tail',prob=(.05,.95))),float(az.mcse(q))*100])
f=pd.DataFrame(rows,columns=['c','event','percent','rhat','bulk_ess','tail_ess','mcse_percentage_points']);f.to_csv(OUT/'hrgc_heavy_diagnostics.csv',index=False);print(f.to_string(index=False))
