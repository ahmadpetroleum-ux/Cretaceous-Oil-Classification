import numpy as np
import matplotlib.pyplot as plt
z=np.loadtxt('/mnt/data/cluster_assignments.csv',delimiter=',',skiprows=1).T
co=lambda a: (a[:,:,None]==a[:,None,:]).mean(axis=0)
cs=np.array([(co(z[i:i+2])+co(z[i+2:i+22]))/2 for i in (0,22,44)])
cs=np.concatenate([cs,cs.mean(axis=0)[None]])
groups=[[1,2,3,4,5,6,7,8,9,18,21],[11,12,13],[19,20,23],[10,22],[14,15,16,17,24]]
names=['Sarvak','Kazhdumi','Light Gadvan','Heavy Gadvan','Fahliyan']; order=np.concatenate(groups)-1
fig=plt.figure(figsize=(22,12.3)); titles=['Biomarkers','HRGC','Integrated','Overall consensus']
for j,C in enumerate(cs):
 x=.083+j*.232; w=.174; h=w*22/12.3
 a=fig.add_axes([x,.59,w,h]); im=a.imshow(C[np.ix_(order,order)]*100,vmin=0,vmax=100,cmap='viridis'); a.set_xticks(range(24),[f'S{i+1}' for i in order],rotation=90,fontsize=12,fontweight='bold');a.set_yticks(range(24),[f'S{i+1}' for i in order],fontsize=12,fontweight='bold');a.tick_params(length=2,pad=2);a.set_title(f'({chr(97+j)}) {titles[j]}',fontsize=18,fontweight='bold',pad=9)
 for b in np.cumsum([len(g) for g in groups])[:-1]-.5:a.axhline(b,color='white',lw=1);a.axvline(b,color='white',lw=1)
 R=np.array([[C[np.ix_(np.array(g)-1,np.array(k)-1)][~np.eye(len(g),dtype=bool)].mean() if i==l else C[np.ix_(np.array(g)-1,np.array(k)-1)].mean() for l,k in enumerate(groups)] for i,g in enumerate(groups)])
 a=fig.add_axes([x,.17,w,h]);a.imshow(R*100,vmin=0,vmax=100,cmap='viridis');a.set_xticks(range(5),names,rotation=55,ha='right',fontsize=15,fontweight='bold');a.set_yticks(range(5),names,fontsize=15,fontweight='bold');a.tick_params(length=2,pad=3);a.set_title(f'({chr(101+j)}) Group associations',fontsize=17,fontweight='bold',pad=8)
 for i in range(5):
  for k in range(5):a.text(k,i,f'{100*R[i,k]:.1f}',ha='center',va='center',color='white' if R[i,k]<.55 else 'black',fontweight='bold',fontsize=18)
assert np.allclose(R*100,np.loadtxt('/mnt/data/reservoir_consensus_percent.csv',delimiter=',',skiprows=1),atol=.000051)
cax=fig.add_axes([.25,.035,.5,.018]); cb=fig.colorbar(im,cax=cax,orientation='horizontal');cb.set_label('Co-clustering agreement (%)',fontsize=16,fontweight='bold');cb.ax.tick_params(labelsize=14);plt.setp(cb.ax.get_xticklabels(),fontweight='bold')
fig.savefig('/mnt/data/consensus_compact.png',dpi=600,bbox_inches='tight',pad_inches=.15);fig.savefig('/mnt/data/consensus_compact_preview.png',dpi=100,bbox_inches='tight',pad_inches=.15)
