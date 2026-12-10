"""Reconstructed collapsed finite mixture sampler, manuscript section 3.5.
Integrates K (uniform 1..5), Dirichlet weights and NIW parameters.
"""
import numpy as np
import pandas as pd
from scipy.special import gammaln, logsumexp, multigammaln
from classical import scores, OUT, IDS, recovery
from functools import lru_cache

def sampler(x,c,iterations,seed,burn=600,thin=2,checkpoint=None,interval=500):
 n,d=x.shape; rng=np.random.default_rng(seed); k0=.25; nu=d+4; psi=(nu-d-1)*c*np.diag(x.var(axis=0,ddof=1)); sign,ld=np.linalg.slogdet(psi)
 @lru_cache(maxsize=100000)
 def marginal(mask):
  idx=[i for i in range(n) if mask>>i&1]; m=len(idx)
  if not m:return 0.
  a=x[idx]; mean=a.mean(0); centered=a-mean; post=psi+centered.T@centered+k0*m/(k0+m)*np.outer(mean,mean)
  return -m*d/2*np.log(np.pi)+d/2*np.log(k0/(k0+m))+nu/2*ld-(nu+m)/2*np.linalg.slogdet(post)[1]+multigammaln((nu+m)/2,d)-multigammaln(nu/2,d)
 # MFM partition coefficient V_n(t), gamma=1, K uniform
 v={t:logsumexp([gammaln(k+1)-gammaln(k-t+1)+gammaln(k)-gammaln(k+n)-np.log(5) for k in range(t,6)]) for t in range(1,6)}
 groups=[(1<<n)-1]; draws=[]
 start=0
 if checkpoint is not None:
  import pickle, os
  from pathlib import Path
  checkpoint=Path(checkpoint)
  if checkpoint.exists():
   with checkpoint.open('rb') as f: state=pickle.load(f)
   assert state['config']==(c,iterations,seed,burn,thin) and np.array_equal(state['x'],x)
   start,groups,draws=state['start'],state['groups'],state['draws'];rng.bit_generator.state=state['rng']
 for it in range(start,iterations):
  for i in rng.permutation(n):
   bit=1<<int(i); j=next(j for j,g in enumerate(groups) if g&bit);groups[j]^=bit
   if not groups[j]:groups.pop(j)
   t=len(groups); lp=[np.log(g.bit_count()+1)+marginal(g|bit)-marginal(g) for g in groups]
   if t<5:lp.append(v[t+1]-v[t]+marginal(bit))
   j=rng.choice(len(lp),p=np.exp(lp-logsumexp(lp)))
   if j==t:groups.append(bit)
   else:groups[j]|=bit
  if it>=burn and (it-burn)%thin==0:
   draws.append([next(j for j,g in enumerate(groups) if g>>i&1) for i in range(n)])
  if checkpoint is not None and ((it+1)%interval==0 or it+1==iterations):
   tmp=checkpoint.with_suffix('.tmp')
   with tmp.open('wb') as f: pickle.dump(dict(config=(c,iterations,seed,burn,thin),x=x,start=it+1,groups=groups,draws=draws,rng=rng.bit_generator.state),f)
   os.replace(tmp,checkpoint)
 return np.asarray(draws,dtype=np.int8)

def run(smoke=False):
 rows=[]; diag=[]
 for kind in ['Biomarker','HRGC','Integrated']:
  for d in ([3] if kind=='Integrated' else [2,3]):
   x=scores(kind,d)
   for c in [.5,1,2]:
    chains=np.array([sampler(x,c,30 if smoke else 10600,1000+j,5 if smoke else 600) for j in range(4)])
    prefix=f'{"smoke_" if smoke else ""}{kind}_{d}_{c}';np.save(OUT/f'{prefix}_draws.npy',chains);z=chains.reshape(-1,len(IDS));np.save(OUT/f'{prefix}_co.npy',np.mean(z[:,:,None]==z[:,None,:],axis=0))
    ref=pd.read_csv(OUT/'assignments.csv',index_col=0)[f'{kind}_GMM_{d}'].to_numpy(); groups=[np.flatnonzero(ref==k) for k in np.unique(ref)]+[np.array([5,6]),np.array([9,21])]
    for g in groups:
     a,e=recovery(z,g);rows.append((kind,d,c,','.join(IDS[g]),a.mean(),e.mean()))
    if not smoke:
     import arviz as az
     a,e=recovery(z,np.array([5,6])); quantities={'occupied':np.array([len(np.unique(q)) for q in z]),'pair':a,'exclusive':e}
     for name,q in quantities.items():
      q=q.reshape(chains.shape[:2]);diag.append((kind,d,c,name,float(az.rhat(q)),float(az.ess(q,method='bulk')),float(az.ess(q,method='tail')),float(az.mcse(q))))
 pd.DataFrame(rows,columns=['input','PC','c','members','together','exact']).to_csv(OUT/('smoke_bayesian.csv' if smoke else 'bayesian.csv'),index=False)
 if diag:pd.DataFrame(diag,columns=['input','PC','c','quantity','rhat','bulk_ess','tail_ess','mcse']).to_csv(OUT/'diagnostics.csv',index=False)
if __name__=='__main__':
 import sys;run('--smoke' in sys.argv)
