import numpy as np,pandas as pd,arviz as az
from pathlib import Path
from bayesian import recovery
P=Path('results'); reported=pd.read_csv('data/reported_table_5.csv'); rows=[]; diag=[]
groups={'A':[14,15,16,17],'B':[11,12,13,19,20,23,24],'C':[1,2,3,4,5,8,9,10,18,21,22],'D':[6,7],'I1':[14,15,16,17],'I2':[11,12,13,19,20,23,24],'I3':[1,2,3,4,5,6,7,8,9,18,21],'I4':[10,22]}
for k in ['Biomarker','HRGC','Integrated']:
 for d in ([3] if k=='Integrated' else [2,3]):
  for c in [.5,1,2]:
   a=np.stack([np.load(P/f'{k}_{d}_{c}_chain{j}.npy') for j in range(4)]); assert a.shape==(4,5000,24); z=a.reshape(-1,24)
   co=np.mean(z[:,:,None]==z[:,None,:],axis=0); assert np.allclose(co,np.load(P/f'{k}_{d}_{c}_co.npy'))
   for g in (list('ABCD') if k=='Biomarker' else ['I1','I2','I3','I4'])+['S6-S7','S10-S22']:
    ids=groups.get(g,[6,7] if g=='S6-S7' else [10,22]); t,e=recovery(z,np.array(ids)-1)
    for name,q in [('Together',t),('Exact',e)]:
     q=q.reshape(4,5000).astype(float); p=100*q.mean(); constant=np.ptp(q)==0; mc=np.nan if constant else 100*float(az.mcse(q)); rh=np.nan if constant else float(az.rhat(q)); ess=np.nan if constant else float(az.ess(q,method='bulk'))
     diag.append([k,d,c,g,name,p,mc,rh,ess])
     if d==3 and g in groups:
      old=float(reported.loc[(reported.iloc[:,0]==k)&(reported.Group==g),f'{name}, c = {c} (%)'].iloc[0]); rows.append([k,g,c,name,old,p,p-old,abs(p-old),mc,rh,ess])
cols=['input','group','c','metric','reported_pct','rerun_pct','difference_pp','absolute_pp','mcse_pp','rhat','bulk_ess']; r=pd.DataFrame(rows,columns=cols); r.to_csv(P/'table5_audit.csv',index=False); pd.DataFrame(diag,columns=['input','PC','c','group','metric','pct','mcse_pp','rhat','bulk_ess']).to_csv(P/'all_group_diagnostics.csv',index=False)
print(r.groupby('input').absolute_pp.agg(['mean','max'])); print(r.sort_values('absolute_pp').tail(5).to_string(index=False)); print('cells',len(r),'MAE',r.absolute_pp.mean()); print('over 2 MCSE',sum(r.absolute_pp>2*r.mcse_pp)); print('constant',r.mcse_pp.isna().sum()); print(pd.DataFrame(diag).iloc[:,7].max())
