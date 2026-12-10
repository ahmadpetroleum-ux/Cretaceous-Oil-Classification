import sys, io, zipfile
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[2]
out=root/"figures"
auditdir=root/"results/figure7_final"
auditdir.mkdir(exist_ok=True)
archive=Path(sys.argv[1]) if len(sys.argv)>1 else out.parent/'Oil_Classification_RC2.zip'
plt.rcParams.update({'font.weight':'bold','axes.labelweight':'bold','axes.titleweight':'bold','font.size':10})
fig,axs=plt.subplots(3,3,figsize=(11,10),gridspec_kw={'wspace':.12,'hspace':.15});fig.subplots_adjust(left=.12,right=.88,bottom=.10,top=.93)
rows=[];pairs=[];ids=[f'S{i}' for i in range(1,25)]
if True:
 def load(n):return np.load(root/'results'/n)
 for i,kind in enumerate(['Biomarker','HRGC','Integrated']):
  for j,c in enumerate(['0.5','1','2']):
   stem=f'{kind}_3_{c}'; a=np.concatenate([load(f'{stem}_chain{k}.npy') for k in range(4)]);assert a.shape==(20000,24)
   m=(a[:,:,None]==a[:,None,:]).mean(0);stored=load(stem+'_co.npy');diff=np.max(abs(m-stored));assert diff<1e-12;assert np.array_equal(m,m.T) and np.all(m.diagonal()==1)
   pd.DataFrame(m,index=ids,columns=ids).to_csv(auditdir/f'{stem}_matrix.csv',float_format='%.5f')
   for p,q in [(6,7),(10,22)]:pairs.append([kind,float(c),f'S{p}–S{q}',100*m[p-1,q-1]])
   rows.append([kind,c,len(a),diff]);ax=axs[i,j];im=ax.imshow(m,cmap='viridis',vmin=0,vmax=1,interpolation='nearest');ax.set_xticks(range(24),ids if i==2 else ['']*24,rotation=90,fontsize=7);ax.set_yticks(range(24),ids if j==0 else ['']*24,fontsize=7);ax.tick_params(length=0,pad=2);ax.text(0,1.015,f'({chr(97+i*3+j)})',transform=ax.transAxes,weight='bold',fontsize=12); 
   if i==0:ax.set_title(f'c = {c}',pad=12,fontsize=13)
   if j==0:ax.set_ylabel(kind,fontsize=14,labelpad=10)
 cb=fig.colorbar(im,cax=fig.add_axes([.90,.22,.018,.58]));cb.set_label('Posterior co-membership probability',fontsize=12);cb.ax.tick_params(labelsize=10)
 audit=pd.DataFrame(rows,columns=['input','c','draws','max_matrix_difference']);audit.to_csv(auditdir/'matrix_audit.csv',index=False)
 p=pd.DataFrame(pairs,columns=['input','c','pair','together_pct']);t=pd.read_csv(root/'results/table7_audit.csv');t=t[t.metric.str.lower()=='together'];p=p.merge(t[['input','c','pair','computed']],on=['input','c','pair'],validate='one_to_one');p['difference_pp']=p.together_pct-p.computed;assert len(p)==18 and np.allclose(p.difference_pp,0);p.to_csv(auditdir/'table7_pair_audit.csv',index=False)
 print(audit.to_string(index=False));print('pair max diff',p.difference_pp.abs().max())
fig.savefig(out/'Figure7_corrected.png',dpi=600,facecolor='white');fig.savefig(out/'Figure7_preview.png',dpi=110,facecolor='white');plt.close(fig)
