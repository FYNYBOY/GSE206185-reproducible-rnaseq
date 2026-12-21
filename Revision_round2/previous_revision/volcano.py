from pathlib import Path
import argparse, pandas as pd, numpy as np, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True);args=p.parse_args()
d=pd.read_csv(args.archive/'validation_2026/independent_reproduction/results/reversal/all_genes_reversal_analysis_annotated.csv')
fig,axes=plt.subplots(3,1,figsize=(8,7.2),layout='constrained')
panels=[('mutation','A. Y537S DMSO vs WT DMSO'),('residual','B. Y537S OTX015 vs WT DMSO'),('treatment','C. Y537S OTX015 vs Y537S DMSO')]
colors={'ns':'#b2b7bf','up':'#b13b37','down':'#265c9b'}
for ax,(c,label) in zip(axes,panels):
    x=d[c+'_log2FoldChange'];pval=d[c+'_wald_padj'];sig=d[c+'_significant'];y=-np.log10(pval.clip(lower=np.finfo(float).tiny))
    ok=np.isfinite(x)&np.isfinite(y)
    cat={'ns':ok&~sig,'up':ok&sig&(x>0),'down':ok&sig&(x<0)}
    for k in ['ns','down','up']:
        g=cat[k];ax.scatter(x[g],y[g],s=3.8 if k=='ns' else 6,alpha=.6 if k=='ns' else .8,c=colors[k],linewidths=0,rasterized=True)
    lim=max(3.,np.nanmax(np.abs(x[ok]))*1.13);ymax=np.nanmax(y[ok])*1.25
    ax.set(xlim=(-lim,lim),ylim=(0,ymax),ylabel='−log₁₀(FDR)')
    ax.axvline(-1,lw=.6,ls='--',color='#666');ax.axvline(1,lw=.6,ls='--',color='#666');ax.axhline(-np.log10(.05),lw=.6,ls='--',color='#666')
    ax.set_title(f'{label}  |  {int((sig&(x<0)).sum()):,} down; {int((sig&(x>0)).sum()):,} up',loc='left',fontsize=10,fontweight='bold')
    for k,sign in [('down',-1),('up',1)]:
        eligible=d[cat[k]&d.gene_name.notna()].assign(yy=y[cat[k]&d.gene_name.notna()]).nlargest(3,'yy')
        for j,(i,r) in enumerate(eligible.iterrows()):
            ax.annotate(r.gene_name,xy=(x[i],y[i]),xytext=(sign*lim*.96,ymax*(.92-j*.13)),textcoords='data',ha='right' if sign>0 else 'left',va='center',fontsize=8,color=colors[k],bbox=dict(fc='white',ec='none',alpha=.86,pad=.6),arrowprops=dict(arrowstyle='-',lw=.55,color=colors[k],alpha=.65),clip_on=False)
    ax.spines[['top','right']].set_visible(False)
axes[-1].set_xlabel('apeglm-shrunken log₂ fold change')
fig.legend(handles=[Line2D([0],[0],marker='o',markersize=5,color='none',markerfacecolor=colors[k],label=l) for k,l in [('down','Downregulated'),('ns','Not significant'),('up','Upregulated')]],loc='outside lower center',ncols=3,frameon=False,fontsize=9)
fig.suptitle('Differential expression — independent reproduction (16,507 genes)',fontsize=12,fontweight='bold')
fig.savefig(args.out/'Figure_6_reproduced_volcano.png',dpi=300,bbox_inches='tight');fig.savefig(args.out/'Figure_6_reproduced_volcano.pdf',bbox_inches='tight');plt.close(fig)
