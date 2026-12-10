from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent/'results'
f=pd.read_csv(R/'integrated_loo_verified.csv');plt.rcParams.update({'font.weight':'bold','axes.labelweight':'bold','axes.titleweight':'bold','font.size':12})
fig,ax=plt.subplots(figsize=(11,4.8),layout='constrained');
for d,g in f.groupby('PC'):
 ax.plot(g.omitted,g.ARI,marker='o' if d==2 else 's',label=f'{d} PCs (mean {g.ARI.mean():.3f})',linewidth=2)
ax.set(xlabel='Omitted oil sample',ylabel='Adjusted Rand index',ylim=(0,1.05),title='Integrated input: BIC-reselected GMM leave-one-out stability');ax.tick_params(axis='x',rotation=90);ax.legend();fig.savefig(R/'integrated_loo_verified.png',dpi=600,facecolor='white')
