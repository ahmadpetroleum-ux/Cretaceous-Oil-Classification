"""Reconstruct primary GMM LOO and fixed-K block-weight sensitivity."""
from classical import *
from threadpoolctl import threadpool_limits

def run():
 rows=[]; weights=[]
 with threadpool_limits(limits=1):
  for kind in ('Biomarker','HRGC','Integrated'):
   for d in (2,3):
    x=scores(kind,d);m,_=gmm(x);z=m.predict(x)
    for i in ALL:
     idx=ALL[ALL!=i];u=scores(kind,d,idx);a,_=gmm(u);rows.append((kind,d,IDS[i],a.n_components,ari(z[idx],a.predict(u))))
  f=pd.DataFrame(rows,columns=['input','PC','omitted','K','ARI']);f.to_csv(OUT/'primary_loo_verified.csv',index=False);f.groupby(['input','PC']).ARI.agg(['mean','min']).to_csv(OUT/'primary_loo_summary.csv')
  for w in np.linspace(0,1,21):
   for d in (2,3):
    x=scores('Integrated',d,w=w);m,bic=gmm(x);z=m.predict(x)
    for i in ALL:
     idx=ALL[ALL!=i];u=scores('Integrated',d,idx,w=w);a,_=gmm(u,m.n_components);weights.append((w,d,IDS[i],m.n_components,min(bic),ari(z[idx],a.predict(u))))
    pd.DataFrame(weights,columns=['weight','PC','omitted','K','BIC','ARI']).to_csv(OUT/'weight_loo_verified.csv',index=False)
  f=pd.DataFrame(weights,columns=['weight','PC','omitted','K','BIC','ARI']);f.groupby(['weight','PC']).agg(K=('K','first'),BIC=('BIC','first'),mean_ARI=('ARI','mean'),min_ARI=('ARI','min')).to_csv(OUT/'weights_verified.csv')
if __name__=='__main__':run()
