from classical import *
from concurrent.futures import ProcessPoolExecutor

def run(t):
 w,d,cov,tol,exponent=t
 def pc(idx):
  b=StandardScaler().fit_transform(B.iloc[idx])/np.sqrt(B.shape[1]);h=StandardScaler().fit_transform(np.log(H.iloc[idx]))/np.sqrt(H.shape[1]);return PCA(n_components=d,svd_solver='full').fit_transform(np.c_[w**exponent*b,(1-w)**exponent*h])
 def fit(x,k):return GaussianMixture(n_components=k,covariance_type=cov,n_init=40,reg_covar=1e-4,random_state=42,tol=tol,max_iter=500).fit(x)
 x=pc(ALL);m=min([fit(x,k) for k in range(1,5)],key=lambda a:a.bic(x));z=m.predict(x);v=[]
 for i in ALL:
  idx=ALL[ALL!=i];u=pc(idx);v.append(ari(z[idx],fit(u,m.n_components).predict(u)))
 return (*t,m.n_components,m.bic(x),np.mean(v),min(v))
if __name__=='__main__':
 tasks=[(.5,d,c,t,.5) for d in (2,3) for c,t in [('tied',.001),('full',.001),('diag',.001),('spherical',.001),('tied',.00001)]]+[(w,d,'tied',.001,e) for w in (.75,.85) for d in (2,3) for e in (.5,1)]
 with ProcessPoolExecutor(4) as p:
  rows=[]
  for r in p.map(run,tasks):
   rows.append(r);print(r,flush=True);pd.DataFrame(rows,columns=['weight','PC','covariance','tol','exponent','K','BIC','mean_ARI','min_ARI']).to_csv(OUT/'weight_protocol_probe.csv',index=False)
