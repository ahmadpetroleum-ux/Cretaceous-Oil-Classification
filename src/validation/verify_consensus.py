from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from classical import OUT, IDS, co, ROOT
A=pd.read_csv(OUT/'assignments.csv',index_col=0)
assert list(A.index)==list(IDS)
C=[]
for i,k in enumerate(['Biomarker','HRGC','Integrated']):
 g=A.filter(regex=f'^{k}_GMM_').to_numpy().T;s=A.filter(regex=f'^{k}_spectral_').to_numpy().T
 assert g.shape==(2,24) and s.shape==(20,24)
 c=(co(g)+co(s))/2;assert np.allclose(c,np.load(OUT/'consensus.npy')[i]);C.append(c)
C.append(np.mean(C,axis=0)); names=['Sarvak','Kazhdumi','Light Gadvan','Heavy Gadvan','Fahliyan']; mapping=pd.read_csv(ROOT/'data/reservoir_mapping.csv').set_index('sample_id').loc[IDS]; groups=[np.flatnonzero(mapping.reservoir_group==n) for n in names];order=np.concatenate(groups);assert sorted(order)==list(range(24))
fig,ax=plt.subplots(2,4,figsize=(17,9),layout='constrained',gridspec_kw={'height_ratios':[1.4,1]});titles=['Biomarker','HRGC','Integrated','Overall']
for j,c in enumerate(C):
 assert np.allclose(c,c.T) and np.allclose(c.diagonal(),1) and c.min()>=0 and c.max()<=1
 a=ax[0,j];im=a.imshow(c[np.ix_(order,order)]*100,vmin=0,vmax=100,cmap='YlOrRd');a.set_xticks(range(24),IDS[order],rotation=90,fontsize=8,fontweight='bold');a.set_yticks(range(24),IDS[order],fontsize=8,fontweight='bold');a.set_title(f'({chr(97+j)}) {titles[j]}',fontweight='bold')
 for b in np.cumsum([len(g) for g in groups])[:-1]-.5:a.axhline(b,color='white',lw=1);a.axvline(b,color='white',lw=1)
 R=np.array([[c[np.ix_(g,h)][~np.eye(len(g),dtype=bool)].mean() if x==y else c[np.ix_(g,h)].mean() for y,h in enumerate(groups)] for x,g in enumerate(groups)])*100
 pd.DataFrame(R,index=names,columns=names).to_csv(OUT/f'figure12_reservoir_{j}.csv');pd.DataFrame(c*100,index=IDS,columns=IDS).to_csv(OUT/f'figure12_sample_{j}.csv')
 a=ax[1,j];a.imshow(R,vmin=0,vmax=100,cmap='YlOrRd');a.set_xticks(range(5),names,rotation=90,fontweight='bold');a.set_yticks(range(5),names,fontweight='bold');a.set_title(f'({chr(101+j)}) {titles[j]}',fontweight='bold')
 for x in range(5):
  for y in range(5):a.text(y,x,'100' if R[x,y]==100 else f'{R[x,y]:.2f}',ha='center',va='center',color='white' if R[x,y]>70 else 'black',fontweight='bold',fontsize=9)
fig.colorbar(im,ax=ax,shrink=.8,label='Co-clustering agreement (%)');fig.savefig(OUT/'figure12_provisional.png',dpi=600);print(pd.DataFrame(R,index=names,columns=names).round(2))
