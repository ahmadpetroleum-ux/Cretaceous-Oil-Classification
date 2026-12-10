"""Export derived parameters from measured ratios and computed partitions."""
from pathlib import Path
import pandas as pd,numpy as np
from sklearn.metrics import adjusted_rand_score
from sklearn.preprocessing import StandardScaler
ROOT=Path(__file__).resolve().parent;R=ROOT/'results';D=ROOT/'data'
b=pd.read_csv(D/'biomarkers.csv',index_col=0);h=pd.read_csv(D/'hrgc_raw.csv',index_col=0);a=pd.read_csv(R/'assignments.csv',index_col=0)
np.log(h).to_csv(R/'hrgc_log_ratios.csv')
for name,x in [('biomarker',b),('hrgc_log',np.log(h))]:
 x.describe().T.to_csv(R/f'{name}_descriptive_statistics.csv');pd.DataFrame(StandardScaler().fit_transform(x),index=x.index,columns=x.columns).to_csv(R/f'{name}_standardized.csv')
c=[k for k in a if '_GMM_' in k];pd.DataFrame([[adjusted_rand_score(a[i],a[j]) for j in c] for i in c],index=c,columns=c).to_csv(R/'gmm_pairwise_ari.csv')
