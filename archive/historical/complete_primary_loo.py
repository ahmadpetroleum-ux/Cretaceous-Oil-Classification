from classical import *
from concurrent.futures import ProcessPoolExecutor
from threadpoolctl import threadpool_limits

def job(task):
 kind,d=task
 with threadpool_limits(limits=1):
  x=scores(kind,d); m,_=gmm(x); z=m.predict(x)
  rows=[]
  for i in ALL:
   idx=ALL[ALL!=i]; u=scores(kind,d,idx); a,_=gmm(u)
   rows.append((kind,d,IDS[i],a.n_components,ari(z[idx],a.predict(u))))
 return rows
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as pool:
  rows=sum(pool.map(job,[(k,d) for k in ('Biomarker','HRGC') for d in (2,3)]),[])
 f=pd.DataFrame(rows,columns=['input','PC','omitted','K','ARI']); assert len(f)==96
 f.to_csv(OUT/'biomarker_hrgc_loo_verified.csv',index=False)
 g=pd.read_csv(OUT/'integrated_loo_verified.csv').assign(input='Integrated'); f=pd.concat([f,g],ignore_index=True); assert len(f)==144
 f.to_csv(OUT/'primary_loo_verified.csv',index=False)
 s=f.groupby(['input','PC']).ARI.agg(['count','mean','min','max']); s.to_csv(OUT/'primary_loo_summary.csv'); print(s)
