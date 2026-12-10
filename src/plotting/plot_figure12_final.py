from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
root=Path(__file__).resolve().parents[2]
p=root/"results/figure12_final"
out=root/"figures"
names=['Sarvak','Kazhdumi','Light Gadvan','Heavy Gadvan','Fahliyan']
groups=[[1,2,3,4,5,6,7,8,9,18,21],[12,13,20],[11,19,23],[10,22],[14,15,16,17,24]]
order=[f'S{i}' for g in groups for i in g]
plt.rcParams.update({'font.family':'DejaVu Sans','font.weight':'bold','axes.titleweight':'bold','axes.labelweight':'bold','figure.facecolor':'white'})
fig,ax=plt.subplots(2,4,figsize=(18,9.8)); fig.subplots_adjust(left=.085,right=.99,top=.95,bottom=.26,wspace=.48,hspace=.40)
for j,title in enumerate(['Biomarkers','HRGC','Integrated','Overall consensus']):
 s=pd.read_csv(p/f'sample_{j}.csv',index_col=0).loc[order,order]; r=pd.read_csv(p/f'reservoir_{j}.csv',index_col=0).loc[names,names]
 # verify aggregation excluding self comparisons
 for a,g in enumerate(groups):
  for b,h in enumerate(groups):
   x=s.loc[[f'S{i}' for i in g],[f'S{i}' for i in h]].to_numpy(); v=x[~np.eye(len(g),dtype=bool)].mean() if a==b else x.mean(); assert np.isclose(v,r.iloc[a,b]),(j,a,b,v,r.iloc[a,b])
 for k,m in enumerate([s,r]):
  z=ax[k,j]; im=z.imshow(m,cmap='YlOrRd',vmin=0,vmax=100,interpolation='nearest',aspect='equal'); z.set_title(f'({chr(97+j+4*k)}) '+(title if k==0 else 'Group associations'),fontsize=13,pad=5); z.set_xticks(range(len(m)),m.columns,rotation=90,fontsize=8 if k==0 else 11); z.set_yticks(range(len(m)),m.index,fontsize=8 if k==0 else 11); z.tick_params(length=2,pad=1)
  if k==0:
   for boundary in np.cumsum([len(g) for g in groups])[:-1]-.5: z.axhline(boundary,color='white',lw=.5); z.axvline(boundary,color='white',lw=.5)
  else:
   for a in range(5):
    for b in range(5):
     v=m.iloc[a,b]; z.text(b,a,'100' if np.isclose(v,100) else f'{v:.1f}',ha='center',va='center',fontsize=12,color='white' if v>=70 else 'black',fontweight='bold')
  for spine in z.spines.values(): spine.set_linewidth(.6)
cax=fig.add_axes([.19,.085,.66,.03]); cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=np.arange(0,101,20)); cb.set_label('Co-clustering agreement (%)',fontsize=14); cb.ax.tick_params(labelsize=12)
fig.savefig(out/'Figure12_final_600dpi.png',dpi=600,bbox_inches='tight',pad_inches=.12); fig.savefig(out/'Figure12_final_preview.png',dpi=120,bbox_inches='tight',pad_inches=.12)
