"""Plot completed weight configurations only; missing weights remain gaps."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent/'results'
f=pd.read_csv(root/'weight_grid_summary.csv'); f=f[f.n==24]
plt.rcParams.update({'font.size':12,'font.weight':'bold','axes.labelweight':'bold'})
fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained')
for d,ax in zip((2,3),axs):
 g=f[f.PC==d].set_index('weight').reindex([i/20 for i in range(21)])
 ax.plot(g.index*100,g.mean_ARI,'o-',label='Mean ARI'); ax.plot(g.index*100,g.min_ARI,'s--',label='Minimum ARI'); ax.set(xlabel='Biomarker weight (%)',ylabel='LOO ARI',ylim=(0,1.05),title=f'{d} PCs — completed configurations'); ax.legend(loc='lower left'); a=ax.twinx(); a.plot(g.index*100,g.K,'k^:',label='GMM components'); a.set(ylabel='GMM components',ylim=(0.8,4.2),yticks=[1,2,3,4]); ax.grid(alpha=.2)
fig.savefig(root/'weight_grid_partial.png',dpi=600)
