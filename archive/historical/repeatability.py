"""Requires actual replicate ratios, not present in the manuscript tables."""
import argparse
import pandas as pd
from classical import OUT,scores,gmm,ari
p=argparse.ArgumentParser();p.add_argument('replicates',help='CSV: injection ID as first column; HRGC peak ratios as remaining columns');a=p.parse_args()
x=pd.read_csv(a.replicates,index_col=0);rsd=100*x.std(ddof=1)/x.mean();rsd.to_csv(OUT/'repeatability_rsd.csv');drop=rsd[rsd>10].index.tolist();print('Excluded:',drop)
for d in [2,3]:
 u=scores('Integrated',d);v=scores('Integrated',d,drop=drop);m,_=gmm(u);q,_=gmm(v);print(d,ari(m.predict(u),q.predict(v)))
