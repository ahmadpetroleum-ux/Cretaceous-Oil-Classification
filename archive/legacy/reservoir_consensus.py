import glob,numpy as np
from docx import Document
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.mixture import GaussianMixture
from sklearn.cluster import SpectralClustering
from scipy.spatial.distance import cdist
from sklearn.metrics import adjusted_rand_score
D=Document(glob.glob('/mnt/data/*9*docx')[0]);t=D.tables
B=np.array([[float(c.text) for c in r.cells[1:]] for r in t[2].rows[2:17]]+[[float(c.text) for c in r.cells[1:]] for r in t[2].rows[20:35]]).reshape(2,15,12).transpose(1,0,2).reshape(15,24).T
H=np.array([[float(c.text) for c in r.cells[2:]] for j in [0,1] for r in t[j].rows[1:]]).T
B=StandardScaler().fit_transform(B);H=StandardScaler().fit_transform(np.log(H)); mats=[B,H/np.sqrt(87),np.c_[B/np.sqrt(15),H/np.sqrt(87)]]
cs=[]; assignments=[]
for X in mats:
 g=[];s=[]
 for d in [2,3]:
  U=PCA(n_components=d).fit_transform(X); models=[GaussianMixture(k,covariance_type='tied',n_init=40,reg_covar=1e-4,random_state=42).fit(U) for k in range(1,5)];print([round(m.bic(U),2) for m in models]); z=min(models,key=lambda m:m.bic(U)).predict(U);g.append(z); print('groups',[[i+1 for i in np.where(z==k)[0]] for k in np.unique(z)])
  D2=cdist(U,U,'sqeuclidean');M=np.median(D2[np.triu_indices(24,1)])
  for k in [3,4]:
   for f in [.25,.5,1,2,4]:
    zz=SpectralClustering(k,affinity='precomputed',assign_labels='cluster_qr',random_state=42).fit_predict(np.exp(-D2/(f*M)));s.append(zz)
 def co(z):return np.mean([x[:,None]==x[None,:] for x in z],axis=0)
 cs.append((co(g)+co(s))/2); assignments.extend(g+s)
 for group in [[14,15,16,17],[11,12,13,19,20,23,24],[6,7],[10,22]]:
  a=np.array(group)-1;print(group,sum(len(set(x[a]))==1 for x in s),sum(len(set(x[a]))==1 and sum(x==x[a[0]])==len(a) for x in s))
np.save('/mnt/data/consensus.npy',cs); np.savetxt('/mnt/data/cluster_assignments.csv',np.array(assignments).T,delimiter=',',fmt='%d',header=','.join(f'{name}_{k+1}' for name in ['Biomarker','HRGC','Integrated'] for k in range(22)),comments='')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
# Kazhdumi vs light Gadvan exact IDs not established here; use combined group only if needed
# derive reservoir IDs from manuscript table text if available
cs=np.array(cs);cs=np.concatenate([cs,cs.mean(axis=0)[None]])
groups=[[1,2,3,4,5,6,7,8,9,18,21],[11,12,13],[19,20,23],[10,22],[14,15,16,17,24]]
names=['Sarvak','Kazhdumi','Light Gadvan','Heavy Gadvan','Fahliyan']; order=np.concatenate(groups)-1
fig,ax=plt.subplots(2,4,figsize=(19,10),layout='constrained');titles=['Biomarkers','HRGC','Integrated','Overall consensus']
for j,C in enumerate(cs):
 a=ax[0,j];im=a.imshow(C[np.ix_(order,order)]*100,vmin=0,vmax=100,cmap='viridis');a.set_xticks(range(24),[f'S{i+1}' for i in order],rotation=90,fontsize=8,fontweight='bold');a.set_yticks(range(24),[f'S{i+1}' for i in order],fontsize=8,fontweight='bold');a.set_title(f'({chr(97+j)}) {titles[j]}',fontweight='bold');
 for b in np.cumsum([len(g) for g in groups])[:-1]-.5:a.axhline(b,color='white',lw=1);a.axvline(b,color='white',lw=1)
 R=np.zeros((5,5));
 for x,g in enumerate(groups):
  for y,h in enumerate(groups):
   v=C[np.ix_(np.array(g)-1,np.array(h)-1)];R[x,y]=v[~np.eye(len(g),dtype=bool)].mean() if x==y and len(g)>1 else np.nan if x==y else v.mean()
 a=ax[1,j];a.imshow(R*100,vmin=0,vmax=100,cmap='viridis');a.set_xticks(range(5),names,rotation=55,ha='right',fontsize=9,fontweight='bold');a.set_yticks(range(5),names,fontsize=9,fontweight='bold');a.set_title(f'({chr(101+j)}) Group associations',fontweight='bold');
 for x in range(5):
  for y in range(5):a.text(y,x,'—' if np.isnan(R[x,y]) else f'{100*R[x,y]:.1f}',ha='center',va='center',color='white' if R[x,y]<.55 else 'black',fontweight='bold',fontsize=10)
np.savetxt('/mnt/data/reservoir_consensus_percent.csv',R*100,delimiter=',',header=','.join(names),comments='',fmt='%.4f');fig.colorbar(im,ax=ax,shrink=.75,label='Co-clustering agreement (%)');fig.savefig('/mnt/data/reservoir_consensus_heatmap.png',dpi=600,bbox_inches='tight');print('overall',R)
