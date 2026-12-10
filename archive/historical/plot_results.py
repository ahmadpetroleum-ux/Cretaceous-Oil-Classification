"""Reconstructed plots from computed outputs, not original artwork."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import adjusted_rand_score
ROOT=Path(__file__).resolve().parent; R=ROOT/'results'; F=ROOT/'figures';F.mkdir(exist_ok=True)
plt.rcParams.update({'font.weight':'bold','axes.labelweight':'bold','axes.titleweight':'bold','font.size':11,'axes.linewidth':1.4,'figure.facecolor':'white'})
K=['Biomarker','HRGC','Integrated']; A=pd.read_csv(R/'assignments.csv',index_col=0)
def save(fig,name):fig.savefig(F/(name+'.png'),dpi=600,bbox_inches='tight');plt.close(fig)
def panel(ax,i):ax.set_title('('+chr(97+i)+')',loc='left')
def scatter(ax,x,z,j):
 for g in np.unique(z):
  m=z==g;ax.scatter(x.iloc[m,0],x.iloc[m,j],s=45,label=f'Component {g+1}',edgecolors='black')
 for s,a,b in zip(x.index,x.iloc[:,0],x.iloc[:,j]):ax.annotate(s,(a,b),xytext=(3,3),textcoords='offset points',fontsize=7)
 ax.set_xlabel('PC1');ax.set_ylabel(f'PC{j+1}')
fig,axs=plt.subplots(3,3,figsize=(13,11),layout='constrained')
for i,k in enumerate(K):
 v=pd.read_csv(R/f'{k}_pca_variance.csv').variance_ratio.iloc[:15]*100;ax=axs[i,0];ax.bar(range(1,len(v)+1),v);ax.plot(range(1,len(v)+1),v.cumsum(),'o-',color='black',ms=3);ax.set(xlabel='PC',ylabel='Variance (%)');ax.set_title(k);panel(ax,i*3)
 for j,d in enumerate((2,3),1):
  x=pd.read_csv(R/f'{k}_PC{d}_scores.csv',index_col=0);scatter(axs[i,j],x,np.zeros(len(x),dtype=int),d-1);panel(axs[i,j],i*3+j)
save(fig,'figure04_pca_reconstructed')
fig,axs=plt.subplots(2,3,figsize=(13,8),layout='constrained')
for i,d in enumerate((2,3)):
 for j,k in enumerate(K):
  x=pd.read_csv(R/f'{k}_PC{d}_scores.csv',index_col=0);ax=axs[i,j];scatter(ax,x,A[f'{k}_GMM_{d}'].to_numpy(),d-1);ax.set_title(k);panel(ax,i*3+j)
save(fig,'figure09_gmm_reconstructed')
fig,axs=plt.subplots(1,2,figsize=(13,7),layout='constrained')
for ax,d in zip(axs,(2,3)):
 cols=[c for c in A if c==f'Biomarker_GMM_{d}' or c.startswith(f'Biomarker_spectral_{d}_')];ax.imshow(A[cols],aspect='auto',cmap='tab10',interpolation='nearest');ax.set_yticks(range(len(A)),A.index);ax.set_xticks(range(len(cols)),[c.replace('Biomarker_','') for c in cols],rotation=90);ax.set_title(f'{d} PCs (local component labels)')
save(fig,'figure05_membership_unaligned')
fig,ax=plt.subplots(figsize=(7,8),layout='constrained');cols=[c for c in A if '_GMM_' in c];ax.imshow(A[cols],aspect='auto',cmap='tab10',interpolation='nearest');ax.set_yticks(range(len(A)),A.index);ax.set_xticks(range(len(cols)),cols,rotation=90);ax.set_title('Local component labels (not aligned)');save(fig,'figure08_membership_unaligned')
fig,axs=plt.subplots(1,4,figsize=(16,4.5),layout='constrained');cs=np.load(R/'consensus.npy');
for i,(ax,c,k) in enumerate(zip(axs,[*cs,cs.mean(0)],[*K,'Overall'])):
 im=ax.imshow(c*100,cmap='YlOrRd',vmin=0,vmax=100);ax.set_xticks(range(len(A)),A.index,rotation=90,fontsize=7);ax.set_yticks(range(len(A)),A.index,fontsize=7);ax.set_title(k);panel(ax,i)
fig.colorbar(im,ax=axs,label='Agreement (%)');save(fig,'figure12_sample_consensus')
s=pd.read_csv(R/'spectral.csv');fig,axs=plt.subplots(3,2,figsize=(10,10),layout='constrained')
for i,k in enumerate(K):
 for j,col in enumerate(('ARI','LOO_mean')):
  ax=axs[i,j]
  for (d,g),v in s[s.input==k].groupby(['PC','K']):ax.plot(v.f,v[col],'o-',label=f'{d} PCs, K={g}')
  ax.set(xlabel='RBF multiplier',ylabel=col,title=k);ax.legend(fontsize=7);panel(ax,i*2+j)
  if s[col].isna().all():ax.text(.5,.5,'Not yet computed',transform=ax.transAxes,ha='center')
save(fig,'figure06_spectral_agreement_partial')
