from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
root=Path(__file__).resolve().parents[2]
p=root/"results/figure11_final"
out=root/"figures"
s=pd.read_csv(p/'figure11_primary_summary.csv'); w=pd.read_csv(p/'figure11_weight_summary.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'font.weight':'bold','axes.labelweight':'bold','axes.titleweight':'bold','axes.linewidth':1.3,'hatch.linewidth':0.65,'savefig.facecolor':'white'})
fig=plt.figure(figsize=(14,7.5),facecolor='white'); gs=fig.add_gridspec(2,2,left=.09,right=.91,top=.93,bottom=.14,hspace=.69,wspace=.40,height_ratios=[.9,1.08]); a=fig.add_subplot(gs[0,:]); x=np.arange(6); blue='#1765a4'; red='#c52828'; gray='#454545'
b1=a.bar(x-.18,s['mean'],.34,color=blue,edgecolor=red,linewidth=1); b2=a.bar(x+.18,s['min'],.34,color='white',edgecolor=red,hatch='////',linewidth=1)
for bars in [b1,b2]:
 for b in bars: a.text(b.get_x()+b.get_width()/2,b.get_height()+.025,f'{b.get_height():.3f}',ha='center',va='bottom',fontsize=11)
for i,k in enumerate([3,4,4,4,4,4]): a.text(i,1.20,f'K = {k}',ha='center',va='center',fontsize=12)
a.set(ylim=(0,1.31),yticks=np.arange(0,1.01,.2),xticks=x,xticklabels=[f'{r.input if r.input!="Biomarker" else "Biomarkers"}\n{r.PC} PCs' for r in s.itertuples()],ylabel='LOO adjusted Rand index',title='(a) Molecular datasets (BIC reselected in LOO)'); a.legend([b1,b2],['Mean LOO ARI','Minimum LOO ARI'],loc='upper center',bbox_to_anchor=(.5,-.24),ncol=2,frameon=False)
for j,d in enumerate([2,3]):
 ax=fig.add_subplot(gs[1,j]); q=w[w.PC==d].sort_values('weight'); xx=q.weight*100
 ax.plot(xx,q.mean_ARI,color=blue,marker='o',ms=4.8,lw=1.8,markeredgecolor=red,markeredgewidth=.7); ax.plot(xx,q.min_ARI,color=red,ls='--',marker='s',ms=4.5,lw=1.7,markerfacecolor=blue,markeredgecolor=red)
 ax.set(xlim=(-2,102),ylim=(.35,1.08),xticks=np.arange(0,101,20),yticks=[.4,.6,.8,1],xlabel='Biomarker contribution (%)',ylabel='LOO ARI',title=f'({chr(98+j)}) Integrated data ({d} PCs; fixed K in LOO)'); ax2=ax.twinx(); ax2.plot(xx,q.K,color=gray,ls='-.',marker='D',ms=4.5,markerfacecolor='white',markeredgewidth=.9,lw=1.2); ax2.set(ylim=(1,5.3),yticks=[1,2,3,4,5],ylabel='GMM components'); ax2.tick_params(pad=3)
fig.legend(handles=[Line2D([0],[0],color=blue,marker='o',markeredgecolor=red,label='Mean LOO ARI'),Line2D([0],[0],color=red,ls='--',marker='s',markerfacecolor=blue,label='Minimum LOO ARI'),Line2D([0],[0],color=gray,ls='-.',marker='D',markerfacecolor='white',label='Number of GMM components (K)')],loc='lower center',bbox_to_anchor=(.5,.025),ncol=3,frameon=False)
fig.savefig(out/'Figure11_final_600dpi.png',dpi=600); fig.savefig(out/'Figure11_final_preview.png',dpi=125); fig.savefig(out/'Figure11_final.pdf'); plt.close(fig)
