from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.mixture import GaussianMixture
from sklearn.cluster import SpectralClustering
from sklearn.metrics import adjusted_rand_score as ari
from scipy.spatial.distance import cdist
ROOT=Path(__file__).resolve().parent
if not (ROOT/'data').is_dir(): ROOT=ROOT.parents[1]
OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
B=pd.read_csv(ROOT/'data/biomarkers.csv',index_col=0); H=pd.read_csv(ROOT/'data/hrgc_raw.csv',index_col=0)
assert B.index.equals(H.index)
IDS=B.index.to_numpy(); N=len(IDS); ALL=np.arange(N)
SEED=42

def matrix(kind,idx=ALL,w=None,drop=()):
 b=StandardScaler().fit_transform(B.iloc[idx]); h=StandardScaler().fit_transform(np.log(H.drop(columns=list(drop)).iloc[idx])); h=h/np.sqrt(h.shape[1]);
 if w is not None:return np.c_[np.sqrt(w)*b/np.sqrt(b.shape[1]),np.sqrt(1-w)*h]
 return {'Biomarker':b,'HRGC':h,'Integrated':np.c_[b/np.sqrt(b.shape[1]),h]}[kind]
def scores(kind,d,idx=ALL,w=None,drop=()):return PCA(n_components=d,svd_solver='full').fit_transform(matrix(kind,idx,w,drop))
def gmm(x,k=None):
 models=[GaussianMixture(n_components=j,covariance_type='tied',n_init=40,reg_covar=1e-4,random_state=SEED).fit(x) for j in (range(1,5) if k is None else [k])]; m=min(models,key=lambda m:m.bic(x));return m,np.array([a.bic(x) for a in models])
def spectral(x,k,f):
 D=cdist(x,x,'sqeuclidean'); M=np.median(D[np.triu_indices(len(x),1)]);return SpectralClustering(n_clusters=k,affinity='precomputed',assign_labels='cluster_qr',random_state=SEED).fit_predict(np.exp(-D/(f*M)))
def co(z):return np.mean(z[:,:,None]==z[:,None,:],axis=0)
def recovery(z,g):
 together=np.all(z[:,g]==z[:,g[0],None],axis=1); exact=together & (np.sum(z==z[:,g[0],None],axis=1)==len(g));return together,exact

def run(loo=False,weights=False):
 import matplotlib;matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 rows=[]; assignments={}; recover=[]; loo_rows=[]; spectra=[]; consensus=[]; refs={}
 for kind in ['Biomarker','HRGC','Integrated']:
  gs=[];ss=[]; X=matrix(kind); p=PCA().fit(X); cols=list(B.columns) if kind=='Biomarker' else list(H.columns) if kind=='HRGC' else list(B.columns)+list(H.columns)
  pd.DataFrame(p.components_.T,index=cols).to_csv(OUT/f'{kind}_pca_loadings.csv');pd.DataFrame({'variance_ratio':p.explained_variance_ratio_}).to_csv(OUT/f'{kind}_pca_variance.csv',index=False)
  for d in (2,3):
   x=scores(kind,d);m,bic=gmm(x);z=m.predict(x);gs.append(z);refs[kind,d]=z;assignments[f'{kind}_GMM_{d}']=z
   pd.DataFrame(x,index=IDS).to_csv(OUT/f'{kind}_PC{d}_scores.csv');pd.DataFrame(m.predict_proba(x),index=IDS).to_csv(OUT/f'{kind}_PC{d}_membership.csv')
   rows.extend((kind,d,k,v) for k,v in enumerate(bic,1))
   if loo:
    for i in ALL:
     idx=ALL[ALL!=i];u=scores(kind,d,idx);a,_=gmm(u);zz=a.predict(u);loo_rows.append((kind,d,IDS[i],a.n_components,ari(z[idx],zz)))
   for k in (3,4):
    for f in (.25,.5,1,2,4):
     q=spectral(x,k,f);ss.append(q);assignments[f'{kind}_spectral_{d}_{k}_{f}']=q
     vals=[]
     if loo:
      for i in ALL:
       idx=ALL[ALL!=i];vals.append(ari(q[idx],spectral(scores(kind,d,idx),k,f)))
     spectra.append((kind,d,k,f,ari(z,q),np.mean(vals) if vals else np.nan))
  for k in np.unique(gs[-1]):
   g=np.flatnonzero(gs[-1]==k);a,e=recovery(np.array(ss),g);recover.append((kind,','.join(IDS[g]),a.sum(),e.sum()))
  consensus.append((co(np.array(gs))+co(np.array(ss)))/2)
  if kind=='Biomarker':
   x=B.to_numpy();mu=x.mean(0);eta=sum(len(g)*(x[g].mean(0)-mu)**2 for k in np.unique(gs[-1]) for g in [np.flatnonzero(gs[-1]==k)])/((x-mu)**2).sum(0);pd.Series(eta,index=B.columns).to_csv(OUT/'biomarker_eta_squared.csv')
 pd.DataFrame(rows,columns=['input','PC','K','BIC']).to_csv(OUT/'bic.csv',index=False);pd.DataFrame(assignments,index=IDS).to_csv(OUT/'assignments.csv');pd.DataFrame(recover,columns=['input','members','together','exact']).to_csv(OUT/'spectral_recovery.csv',index=False);pd.DataFrame(spectra,columns=['input','PC','K','f','ARI','LOO_mean']).to_csv(OUT/'spectral.csv',index=False)
 pd.DataFrame(loo_rows,columns=['input','PC','omitted','K','ARI']).to_csv(OUT/'loo.csv',index=False)
 np.save(OUT/'consensus.npy',consensus)
 for i,c in enumerate(consensus+[np.mean(consensus,axis=0)]):pd.DataFrame(c,index=IDS,columns=IDS).to_csv(OUT/f'consensus_{i}.csv')
 if weights:
  out=[]
  for w in np.linspace(0,1,21):
   for d in (2,3):
    x=scores('Integrated',d,w=w);m,bic=gmm(x);z=m.predict(x);vals=[]
    for i in ALL:
     idx=ALL[ALL!=i];u=scores('Integrated',d,idx,w=w);a,_=gmm(u,m.n_components);vals.append(ari(z[idx],a.predict(u)))
    out.append((w,d,m.n_components,min(bic),np.mean(vals),min(vals)))
  pd.DataFrame(out,columns=['weight','PC','K','BIC','mean_ARI','min_ARI']).to_csv(OUT/'weights.csv',index=False)
 fig,ax=plt.subplots(1,4,figsize=(16,4),layout='constrained')
 for a,c,name in zip(ax,consensus+[np.mean(consensus,axis=0)],['Biomarker','HRGC','Integrated','Overall']):
  im=a.imshow(c*100,vmin=0,vmax=100,cmap='YlOrRd');a.set_title(name);a.set_xticks(range(N),IDS,rotation=90,fontsize=6);a.set_yticks(range(N),IDS,fontsize=6)
 fig.colorbar(im,ax=ax,label='Agreement (%)');fig.savefig(OUT/'sample_consensus.png',dpi=300);plt.close(fig)
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--loo',action='store_true');p.add_argument('--weights',action='store_true');a=p.parse_args();run(a.loo,a.weights)
