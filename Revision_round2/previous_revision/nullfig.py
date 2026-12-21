from pathlib import Path
import argparse, pandas as pd, numpy as np, matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args()
df=pd.read_csv(a.out/'independent_label_permutations.csv.gz')
nb=pd.read_csv(a.out/'approximate_coupled_NB_simulations.csv')
fig,axs=plt.subplots(3,1,figsize=(8,6.4),sharex=True,layout='constrained')
for ax,z,obs,title in [
 (axs[0],df.unstratified,329,'A. Permuted treatment labels, unstratified (10,000)'),
 (axs[1],df.stratified,329,'B. Permuted treatment labels by WT abundance and dispersion (10,000)'),
 (axs[2],nb.opposite,340,'C. Coupled negative-binomial approximation (1,000)')]:
 bins=np.arange(0,361,4)
 ax.hist(z,bins=bins,color='#487b9e',edgecolor='white',linewidth=.35,density=True)
 ax.axvline(obs,color='#a8392e',lw=2);ax.text(obs-4,ax.get_ylim()[1]*.78,f'Observed {obs}',va='center',ha='right',color='#a8392e',fontweight='bold',fontsize=10)
 ax.text(.02,.80,f'Mean {z.mean():.2f}',transform=ax.transAxes,fontsize=10,fontweight='bold')
 ax.set_title(title,loc='left',fontsize=10,fontweight='bold');ax.set_ylabel('Density',fontsize=9);ax.spines[['right','top']].set_visible(False)
axs[-1].set_xlabel('Number of opposite-direction DEG calls');axs[-1].set_xlim(0,360)
fig.suptitle('Independent-effects sensitivity benchmarks',fontsize=13,fontweight='bold')
fig.savefig(a.out/'Figure_S7_independence_benchmarks.png',dpi=300,bbox_inches='tight');fig.savefig(a.out/'Figure_S7_independence_benchmarks.pdf',bbox_inches='tight')
