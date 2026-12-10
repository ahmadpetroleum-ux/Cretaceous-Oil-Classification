"""Independent, resumable fixed-K weight sensitivity, 40 starts per fit."""
from classical import *
from threadpoolctl import threadpool_limits
from concurrent.futures import ProcessPoolExecutor

def one(task):
 j,d=task; w=j/20
 with threadpool_limits(limits=1):
  x=scores('Integrated',d,w=w); m,bic=gmm(x); z=m.predict(x); rows=[]
  for i in ALL:
   idx=ALL[ALL!=i]; u=scores('Integrated',d,idx,w=w); a,_=gmm(u,m.n_components)
   rows.append((w,d,IDS[i],m.n_components,min(bic),ari(z[idx],a.predict(u))))
 return rows

def run():
 path=OUT/'weight_grid_partial.csv'; cols=['weight','PC','omitted','K','BIC','ARI']; f=pd.read_csv(path) if path.exists() else pd.DataFrame(columns=cols)
 done={(round(w*20),int(d)) for (w,d),g in f.groupby(['weight','PC']) if len(g)==24}
 tasks=[(j,d) for j in [10]+[i for i in range(21) if i!=10] for d in (2,3) if (j,d) not in done]
 with ProcessPoolExecutor(max_workers=4) as pool:
  for rows in pool.map(one,tasks):
   f=pd.concat([f,pd.DataFrame(rows,columns=cols)],ignore_index=True); f.to_csv(path,index=False)
   f.groupby(['weight','PC']).agg(K=('K','first'),BIC=('BIC','first'),mean_ARI=('ARI','mean'),min_ARI=('ARI','min'),n=('ARI','size')).to_csv(OUT/'weight_grid_summary.csv')
if __name__=='__main__':run()
