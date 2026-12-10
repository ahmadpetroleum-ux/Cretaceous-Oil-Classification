from classical import *
from docx import Document
import sys,re
from threadpoolctl import threadpool_limits

def main():
 a=pd.read_csv(OUT/'assignments.csv',index_col=0); rows=[]; groups={}
 for r in pd.read_csv(ROOT/'data/reported_table_4.csv').itertuples(index=False,name=None):
  kind,name,ids,_,t,e=r; members=[]
  for s in ids.split(','):
   ns=list(map(int,re.findall(r'\d+',s))); members.extend(['S'+str(i) for i in range(ns[0],ns[-1]+1)])
  g=np.flatnonzero(np.isin(IDS,members)); groups[kind,name]=g
  ref=a[f'{kind}_GMM_3'].to_numpy(); assert set(np.flatnonzero(ref==ref[g[0]]))==set(g)
  z=a[[c for c in a if c.startswith(kind+'_spectral_')]].to_numpy().T; t1,e1=recovery(z,g)
  rows.append((kind,name,int(t.split('/')[0]),int(t1.sum()),int(e.split('/')[0]),int(e1.sum())))
 pd.DataFrame(rows,columns=['input','group','reported_together','computed_together','reported_exact','computed_exact']).to_csv(OUT/'table4_audit.csv',index=False)
 fits=[]
 with threadpool_limits(limits=1):
  for i in ALL:
   idx=ALL[ALL!=i]; x=scores('Biomarker',3,idx); m,_=gmm(x); z=m.predict(x)
   for name in 'ABCD':
    g=groups['Biomarker',name]; eligible=i not in g; exact=False
    if eligible:
     local=np.flatnonzero(np.isin(idx,g)); exact=bool(recovery(z[None,:],local)[1][0])
    fits.append((name,IDS[i],eligible,exact,m.n_components))
 f=pd.DataFrame(fits,columns=['group','omitted','eligible','exact','K']);f.to_csv(OUT/'table6_refits.csv',index=False)
 rows=[]
 for r in pd.read_csv(ROOT/'data/reported_table_6.csv').itertuples(index=False,name=None):
  name,n,_,frac,pct=r; q=f[f.group==name]; num,den=map(int,frac.split('/')); rows.append((name,num,den,int(q.exact.sum()),int(q.eligible.sum()),100*q.exact.sum()/q.eligible.sum()))
 pd.DataFrame(rows,columns=['group','reported_exact','reported_eligible','computed_exact','computed_eligible','computed_pct']).to_csv(OUT/'table6_audit.csv',index=False)
 rows=[]
 for r in pd.read_csv(ROOT/'data/reported_table_7.csv').itertuples(index=False,name=None):
  kind,pair,*v=r; g=np.flatnonzero(np.isin(IDS,pair.split('–')))
  for j,c in enumerate([.5,1,2]):
   z=np.concatenate([np.load(OUT/f'{kind}_3_{c}_chain{k}.npy') for k in range(4)]); t,e=recovery(z,g)
   for metric,old,new in [('together',float(v[2*j]),100*t.mean()),('exact',float(v[2*j+1]),100*e.mean())]: rows.append((kind,pair,c,metric,old,new,new-old))
 pd.DataFrame(rows,columns=['input','pair','c','metric','reported','computed','difference']).to_csv(OUT/'table7_audit.csv',index=False)
 for n in [4,6,7]: print(pd.read_csv(OUT/f'table{n}_audit.csv').to_string(index=False))
if __name__=='__main__':main()
