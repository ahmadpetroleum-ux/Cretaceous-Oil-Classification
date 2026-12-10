from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[2]
s=pd.read_csv(root/'results/spectral_loo_summary.csv')
plt.rcParams.update({'font.size':12,'font.weight':'bold','axes.labelweight':'bold','axes.titleweight':'bold','axes.linewidth':1.4})
fig,axes=plt.subplots(3,2,figsize=(11,12),layout='constrained')
for i,kind in enumerate(['Biomarker','HRGC','Integrated']):
 for j,col in enumerate(['ARI','LOO_mean']):
  ax=axes[i,j]
  for (d,k),g in s[s.input==kind].groupby(['PC','K']):
   ax.plot(g.f,g[col],marker={(2,3):'o',(2,4):'s',(3,3):'^',(3,4):'D'}[d,k],lw=1.8,ms=7,label=f'{d} PCs, K={k}')
  ax.set_xscale('log',base=2); ax.set_xticks([.25,.5,1,2,4],['0.25','0.5','1','2','4']);ax.set_ylim(.25,1.04);ax.set_xlabel('RBF bandwidth multiplier');ax.set_ylabel('ARI' if j==0 else 'Mean LOO ARI');ax.set_title(f'({chr(97+2*i+j)}) {kind}',loc='left');ax.legend(fontsize=9,loc='lower right',ncol=2);ax.grid(alpha=.15)
fig.savefig(root/'figures/figure06_verified.png',dpi=600,facecolor='white');plt.close(fig)
