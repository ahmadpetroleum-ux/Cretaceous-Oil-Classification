from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
R=Path(__file__).resolve().parents[2]/'results'; F=R.parent/'figures';F.mkdir(exist_ok=True)
A=pd.read_csv(R/'assignments.csv',index_col=0); kinds=['Biomarker','HRGC','Integrated']; ids=A.index
plt.rcParams.update({'font.weight':'bold','axes.labelweight':'bold','axes.titleweight':'bold','font.size':11,'axes.linewidth':1.4,'figure.facecolor':'white'})
colors=['#2878b5','#e69f00','#009e73','#cc79a7']; cmap=ListedColormap(colors); norm=BoundaryNorm(np.arange(5)-.5,4)
ref=A.Biomarker_GMM_3.map({3:0,1:1,0:2,2:3}).to_numpy(); order=np.argsort(ref,kind='stable')
def align(z,r):
 u=np.unique(z); tab=np.array([[np.sum((z==a)&(r==b)) for b in range(4)] for a in u]); i,j=linear_sum_assignment(-tab); m=dict(zip(u[i],j));return np.array([m[a] for a in z])
def save(fig,n):
 fig.savefig(F/f'figure{n:02}_verified.png',dpi=600,bbox_inches='tight');plt.close(fig)
def title(ax,i,t=''):ax.set_title(f'({chr(97+i)}) {t}',loc='left')
def scatter(ax,k,d,z=None,formation=False):
 x=pd.read_csv(R/f'{k}_PC{d}_scores.csv',index_col=0);v=pd.read_csv(R/f'{k}_pca_variance.csv').variance_ratio*100
 if formation:
  groups=[[1,2,3,4,5,6,7,8,9,18,21],[12,13,20],[11,19,23],[10,22],[14,15,16,17,24]]
  for g,m,c in zip(groups,['^','s','D','D','o'],['#2878b5','#e69f00','#009e73','#cc79a7','#666666']):
   q=np.array(g)-1;ax.scatter(x.iloc[q,0],x.iloc[q,d-1],marker=m,c=c,s=55,edgecolors='black')
 else:
  for g in np.unique(z):
   q=z==g;ax.scatter(x.iloc[q,0],x.iloc[q,d-1],c=colors[g],marker=['o','s','^','D'][g],s=55,edgecolors='black')
 for s,a,b in zip(ids,x.iloc[:,0],x.iloc[:,d-1]):ax.annotate(s,(a,b),xytext=(3,3),textcoords='offset points',fontsize=7)
 ax.set_xlabel(f'PC1 ({v.iloc[0]:.2f}%)');ax.set_ylabel(f'PC{d} ({v.iloc[d-1]:.2f}%)')
fig,axs=plt.subplots(3,3,figsize=(15,12),layout='constrained')
for i,k in enumerate(kinds):
 v=pd.read_csv(R/f'{k}_pca_variance.csv').variance_ratio.iloc[:15]*100;ax=axs[i,0];ax.bar(range(1,16),v,color=['#d99b00']*3+['#f5d875']*12);ax.set(xlabel='PC',ylabel='Explained variance (%)');title(ax,3*i,k)
 for j,d in enumerate([2,3],1):scatter(axs[i,j],k,d,formation=True);title(axs[i,j],3*i+j,k)
save(fig,4)
fig,axs=plt.subplots(1,2,figsize=(13,9),layout='constrained')
for i,d in enumerate([2,3]):
 cols=[c for c in A if c==f'Biomarker_GMM_{d}' or c.startswith(f'Biomarker_spectral_{d}_')]; z=np.column_stack([align(A[c].to_numpy(),ref) for c in cols]);ax=axs[i];ax.imshow(z[order],cmap=cmap,norm=norm,aspect='auto');ax.set_yticks(range(24),ids[order]);ax.set_xticks(range(len(cols)),['GMM']+[c.split('_')[-2]+' / '+c.split('_')[-1] for c in cols[1:]],rotation=90);title(ax,i,f'{d} PCs; K / f')
save(fig,5)
fig,axs=plt.subplots(3,3,figsize=(15,14),layout='constrained')
for i,k in enumerate(kinds):
 for j,c in enumerate([.5,1,2]):
  a=np.load(R/f'{k}_3_{c}_co.npy');assert a.shape==(24,24) and np.allclose(a,a.T);ax=axs[i,j];im=ax.imshow(a*100,cmap='YlOrRd',vmin=0,vmax=100);ax.set_xticks(range(24),ids,rotation=90,fontsize=7);ax.set_yticks(range(24),ids,fontsize=7);title(ax,3*i+j,f'{k}, c={c}')
fig.colorbar(im,ax=axs,shrink=.7,label='Posterior co-membership (%)');save(fig,7)
cols=[f'{k}_GMM_{d}' for k in kinds for d in [2,3]];z=np.column_stack([align(A[c].to_numpy(),ref) for c in cols]);pd.DataFrame(z,index=ids,columns=cols).to_csv(R/'figure08_aligned_labels.csv');fig,ax=plt.subplots(figsize=(8,9),layout='constrained');ax.imshow(z[order],cmap=cmap,norm=norm,aspect='auto');ax.set_yticks(range(24),ids[order]);ax.set_xticks(range(6),[c.replace('_GMM_',' / ')+' PCs' for c in cols],rotation=45,ha='right');save(fig,8)
rows=[]
for n in [9,10]:
 fig,axs=plt.subplots(2,3,figsize=(15,10),layout='constrained')
 for i,d in enumerate([2,3]):
  for j,k in enumerate(kinds):
   g=A[f'{k}_GMM_{d}'].to_numpy();r=align(g,ref);q=g if n==9 else A[f'{k}_spectral_{d}_{len(np.unique(g))}_1'].to_numpy();z=align(q,r);scatter(axs[i,j],k,d,z);title(axs[i,j],3*i+j,k);rows.append((n,k,d,len(np.unique(g)),adjusted_rand_score(g,q)))
 save(fig,n)
pd.DataFrame(rows,columns=['figure','input','PC','K','ARI_vs_GMM']).to_csv(R/'figure_partition_audit.csv',index=False)
