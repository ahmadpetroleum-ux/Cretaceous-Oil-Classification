from classical import *
from threadpoolctl import threadpool_limits
rows=[]; summary=[]; ref=pd.read_csv(OUT/'assignments.csv',index_col=0)
with threadpool_limits(limits=1):
 for kind in ['Biomarker','HRGC','Integrated']:
  for d in (2,3):
   x=scores(kind,d); reduced=[scores(kind,d,ALL[ALL!=i]) for i in ALL]
   for k in (3,4):
    for f in (.25,.5,1,2,4):
     q=spectral(x,k,f); assert ari(q,ref[f'{kind}_spectral_{d}_{k}_{f}'])>0.999999
     vals=[]
     for i,u in enumerate(reduced):
      idx=ALL[ALL!=i]; v=ari(q[idx],spectral(u,k,f)); vals.append(v); rows.append((kind,d,k,f,IDS[i],v))
     summary.append((kind,d,k,f,ari(q,ref[f'{kind}_GMM_{d}']),np.mean(vals),min(vals)))
pd.DataFrame(rows,columns=['input','PC','K','f','omitted','ARI']).to_csv(OUT/'spectral_loo_verified.csv',index=False)
s=pd.DataFrame(summary,columns=['input','PC','K','f','ARI','LOO_mean','LOO_min']);s.to_csv(OUT/'spectral_loo_summary.csv',index=False)
print(s.groupby(['input','PC']).agg({'ARI':['min','max'],'LOO_mean':['min','max'],'LOO_min':'min'}).to_string());print('refits',len(rows))
