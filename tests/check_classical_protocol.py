from pathlib import Path
import sys
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from sklearn.metrics import adjusted_rand_score
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'src/core'))
import classical as c
# The core module supports both staged and direct repository execution.
a=pd.read_csv(R/'results/assignments.csv',index_col=0)
b=pd.read_csv(R/'results/bic.csv')
with threadpool_limits(limits=1):
 for kind in ['Biomarker','HRGC','Integrated']:
  for d in [2,3]:
   x=c.scores(kind,d);m,bic=c.gmm(x)
   assert adjusted_rand_score(a[f'{kind}_GMM_{d}'],m.predict(x))==1
   assert np.allclose(bic,b[(b.input==kind)&(b.PC==d)].sort_values('K').BIC,atol=1e-6,rtol=0)
   for k in [3,4]:
    for f in [.25,.5,1,2,4]:
     assert adjusted_rand_score(a[f'{kind}_spectral_{d}_{k}_{f}'],c.spectral(x,k,f))==1
   print(kind,d,'PC: BIC, GMM and 10 spectral partitions PASS')
print('PASS: 24 BIC values and 66 independently refitted partitions')
