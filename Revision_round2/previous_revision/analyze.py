#!/usr/bin/env python3
"""Additional reviewer checks from the archived v1.1.0 independent reproduction.
No primary-run output is overwritten. R S4 data read using rdata's parser.
"""
from pathlib import Path
import numpy as np, pandas as pd, rdata, json, warnings
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage, dendrogram, to_tree
from scipy.stats import f, norm, rankdata
import matplotlib.pyplot as plt
from collections import Counter
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--archive',type=Path,required=True)
parser.add_argument('--out',type=Path,required=True)
a=parser.parse_args();a.out.mkdir(exist_ok=True,parents=True)
root=a.archive/'validation_2026'
p=root/'independent_reproduction/results/analysis/dds.rds'
o=rdata.parser.parse_file(p).object
def unwrap(z):
    return unwrap(z.referenced_object) if z and z.info.type.name=='REF' else z
def tag(z):
    z=unwrap(z)
    if not z:return None
    t=z.info.type.name
    if t=='SYM':return tag(z.value)
    if t=='CHAR':return z.value.decode() if z.value else None
    return None
def attrs(z):
    z=unwrap(z);a=z.attributes;out={}
    while a and a.info.type.name=='LIST':
        x,nxt=a.value;out[tag(a.tag)]=unwrap(x);a=nxt
    return out
def strs(z):return [tag(x) for x in unwrap(z).value]
def rvec(z):return dict(zip(strs(attrs(z)['names']),[unwrap(v) for v in z.value]))
def mat(z):return np.asarray(z.value).reshape(tuple(attrs(z)['dim'].value),order='F')
at=attrs(o)
assay=rvec(attrs(attrs(at['assays'])['data'])['listData'])
cd=rvec(attrs(at['colData'])['listData'])
md=rvec(attrs(attrs(at['rowRanges'])['elementMetadata'])['listData'])
names=strs(attrs(at['colData'])['rownames'])
genes=strs(attrs(attrs(at['rowRanges'])['partitioning'])['NAMES'])
counts=mat(assay['counts']);cooks=mat(assay['cooks'])
sf=np.asarray(cd['sizeFactor'].value)
condition=np.array(strs(attrs(cd['condition'])['levels']))[cd['condition'].value-1]
coef=attrs(at['dispersionFunction'])['coefficients']
cf=dict(zip(strs(attrs(coef)['names']),coef.value))
assert strs(attrs(at['dispersionFunction'])['fitType'])==['parametric']
q=counts/sf
assert np.allclose(q.mean(axis=1),md['baseMean'].value,rtol=1e-12)
A,B=cf['asymptDisp'],cf['extraPois']
vst=np.log2((1+B+2*A*q+2*np.sqrt(A*q*(1+B+A*q)))/(4*A))
assert np.isfinite(vst).all()
df=pd.DataFrame(vst,index=genes,columns=names);df.index.name='gene_id'
df.to_csv(a.out/'GSE206185_reproduced_VST.csv.gz',compression='gzip')
pd.DataFrame(counts,index=genes,columns=names).to_csv(a.out/'GSE206185_reproduced_counts.csv.gz',compression='gzip')
pd.DataFrame({'sample_id':names,'condition':condition,'size_factor':sf,'sra':strs(cd['sra_run'])}).to_csv(a.out/'sample_metadata.csv',index=False)
# use unscaled VST and complete linkage for all three metrics
fix_order=['WT_1','WT_2','Y537S_1','Y537S_2','OTX015_1','OTX015_2']
v=df[fix_order].T.values
fig,axs=plt.subplots(1,3,figsize=(11.3,4.25),layout='constrained')
metric_labels={'euclidean':'Euclidean','cityblock':'Manhattan','correlation':'1 − Pearson r'}
clust={}
for ax,(metric,label) in zip(axs,metric_labels.items()):
    ds=pdist(v,metric=metric)
    matrix=squareform(ds); z=linkage(ds,method='complete')
    pd.DataFrame(matrix,index=fix_order,columns=fix_order).to_csv(a.out/f'distance_{metric}.csv')
    dendrogram(z,labels=fix_order,leaf_rotation=45,leaf_font_size=9,ax=ax,color_threshold=0,above_threshold_color='#334155')
    ax.set_title(label,fontsize=11,fontweight='bold');ax.set_ylabel('Distance',fontsize=9)
    for t in ax.get_xticklabels():
        t.set_color('#374151' if t.get_text().startswith('WT') else '#2563a0' if t.get_text().startswith('Y537') else '#b34e40')
    def newick(node):
        return fix_order[node.id] if node.is_leaf() else '('+newick(node.left)+','+newick(node.right)+')'
    clust[metric]={'tree':newick(to_tree(z)),'WT_distance':float(matrix[0,1]),'WT1_nearest':fix_order[np.argsort(matrix[0])[1]],'WT2_nearest':fix_order[np.argsort(matrix[1])[1]]}
fig.suptitle('Sample clustering on 16,507 genes (independent reproduction)',fontsize=13,fontweight='bold')
fig.savefig(a.out/'Figure_S6_alternative_clustering.png',dpi=300,bbox_inches='tight');fig.savefig(a.out/'Figure_S6_alternative_clustering.pdf',bbox_inches='tight');plt.close(fig)
# PCA all genes; same normalization and centered genes
x=v-v.mean(axis=0);u,s,vh=np.linalg.svd(x,full_matrices=False);pc=u*s;frac=s*s/(s*s).sum()
pd.DataFrame(dict(sample=fix_order,PC1=pc[:,0],PC2=pc[:,1],PC3=pc[:,2])).to_csv(a.out/'PCA_coordinates.csv',index=False)
# Stored Cook's distances; group n=2, not a filter/exclusion criterion.
cutoff=f.ppf(.99,3,6-3)
cook=pd.DataFrame({'sample':names,'median_Cook':np.nanmedian(cooks,axis=0),'p95_Cook':np.nanquantile(cooks,.95,axis=0),'p99_Cook':np.nanquantile(cooks,.99,axis=0),'count_above_reference_cutoff':np.nansum(cooks>cutoff,axis=0),'max_Cook':np.nanmax(cooks,axis=0)})
cook.to_csv(a.out/'Cooks_summary.csv',index=False)
# matched reproduction counts, check all gene IDs and exact reported base means.
rev=pd.read_csv(root/'independent_reproduction/results/reversal/all_genes_reversal_analysis_annotated.csv').set_index('gene_id').loc[genes]
assert list(rev.index)==genes
mutation=rev.mutation_log2FoldChange.to_numpy();treatment=rev.treatment_log2FoldChange.to_numpy()
ml=np.where(rev.mutation_significant,np.sign(mutation),0).astype(np.int8)
tl=np.where(rev.treatment_significant,np.sign(treatment),0).astype(np.int8)
N=len(genes);obs=int((ml*tl==-1).sum())
Mup,Mdown=int((ml==1).sum()),int((ml==-1).sum());Tup,Tdown=int((tl==1).sum()),int((tl==-1).sum())
expect=(Mup*Tdown+Mdown*Tup)/N
assert (obs,Mup,Mdown,Tup,Tdown)==(329,405,443,968,1418)
# stratification based on mean fitted WT expression and dispersion (10 x 5 quantile bins).
wt=condition=='WT_DMSO';mt=condition=='Y537S_DMSO';tx=condition=='Y537S_OTX015'
alpha=np.asarray(md['dispersion'].value);wtmu=2**np.asarray(md['Intercept'].value)
strata=pd.qcut(wtmu,10,labels=False,duplicates='drop')*5+pd.qcut(alpha,5,labels=False,duplicates='drop')
groups=[np.flatnonzero(strata==i) for i in np.unique(strata)]
exp_strat=sum(((ml[g]==1).sum()*(tl[g]==-1).sum()+(ml[g]==-1).sum()*(tl[g]==1).sum())/len(g) for g in groups)
rng=np.random.default_rng(20261214);Bperm=10000
flat=np.empty(Bperm,dtype=int);strat=np.empty(Bperm,dtype=int)
for i in range(Bperm):
    flat[i]=(ml*rng.permutation(tl)==-1).sum()
    strat[i]=sum((ml[g]*rng.permutation(tl[g])==-1).sum() for g in groups)
perm=pd.DataFrame(dict(simulation=np.arange(1,Bperm+1),unstratified=flat,stratified=strat));perm.to_csv(a.out/'independent_label_permutations.csv.gz',index=False,compression='gzip')
def summ(vals,ob):
    return dict(mean=float(np.mean(vals)),sd=float(np.std(vals,ddof=1)),q025=float(np.quantile(vals,.025)),q975=float(np.quantile(vals,.975)),max=int(max(vals)),tail=int((vals>=ob).sum()),empirical_p=float((1+(vals>=ob).sum())/(len(vals)+1)))
# Approximate coupled NB independent nonzero effects simulation.  This is NOT a DESeq2/apeglm rerun.
# plug-in shrunken coefficients for true mutation effects / permuted treatment effects.
# Fixed fitted dispersions & library size factors. Estimate simple count-ratio LFC, delta method variance, BH FDR.
# Compare the SIMULATED calls to OBSERVED calls from the SAME approximation, not to archived 329.
def bh(p):
    idx=np.argsort(p); res=np.empty_like(p);res[idx]=np.minimum.accumulate((p[idx]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    return np.minimum(res,1)
def calls(y):
    logmu=[];var=[]
    for idx in (wt,mt,tx):
        yj=y[:,idx];s=sf[idx]
        # sum/size factors, 0.5 pseudo-count to avoid log(0)
        mu=(yj.sum(axis=1)+.5)/s.sum()
        # variance of sum estimated under NB with fitted alpha, using estimated normalized mu;
        vmu=(mu*s.sum()+alpha*mu*mu*np.sum(s*s))/(s.sum()**2)
        logmu.append(np.log2(mu));var.append(vmu/(mu*np.log(2))**2)
    m=logmu[1]-logmu[0];t=logmu[2]-logmu[1]
    mp=2*norm.sf(np.abs(m)/np.sqrt(var[0]+var[1]))
    tp=2*norm.sf(np.abs(t)/np.sqrt(var[1]+var[2]))
    mcall=(bh(mp)<.05)&(np.abs(m)>=1);tcall=(bh(tp)<.05)&(np.abs(t)>=1)
    return [mcall.sum(),tcall.sum(),(mcall&tcall&(m*t<0)).sum()]
# restrict to finite effects; missing shrunken estimates mapped to zero only for simulation model, disclose count.
missing_m=int((~np.isfinite(mutation)).sum());missing_t=int((~np.isfinite(treatment)).sum())
mtrue=np.nan_to_num(mutation,nan=0,posinf=0,neginf=0);ttrue=np.nan_to_num(treatment,nan=0,posinf=0,neginf=0)
Bnb=1000;nb=np.zeros((Bnb,3),int);rng2=np.random.default_rng(20261215)
for i in range(Bnb):
    shuffled=np.empty(N)
    for g in groups:shuffled[g]=rng2.permutation(ttrue[g])
    mu=np.zeros_like(q);mu[:,wt]=wtmu[:,None]*sf[wt];mu[:,mt]=(wtmu*2**mtrue)[:,None]*sf[mt];mu[:,tx]=(wtmu*2**(mtrue+shuffled))[:,None]*sf[tx]
    size=1/alpha[:,None]
    y=rng2.negative_binomial(size,size/(size+mu))
    nb[i]=calls(y)
ob_approx=calls(counts)
pd.DataFrame(nb,columns=['mutation_significant','treatment_significant','opposite']).to_csv(a.out/'approximate_coupled_NB_simulations.csv',index=False)
summary=dict(N=N,sample_order=names,coefficients=cf,PC_variance=frac[:3].tolist(),clustering=clust,Cooks_reference=float(cutoff),Cooks=cook.to_dict(orient='records'),matched_counts=dict(Mup=Mup,Mdown=Mdown,Tup=Tup,Tdown=Tdown,opposite=obs,closer=int(rev.reversal_candidate.sum()),expected_independent=expect),stratified_expected=exp_strat,permutation_unstratified=summ(flat,obs),permutation_stratified=summ(strat,obs),approximate_NB=dict(n=Bnb,observed_calls=[int(i) for i in ob_approx],missing_mutation=missing_m,missing_treatment=missing_t,median_mutation=float(np.median(nb[:,0])),median_treatment=float(np.median(nb[:,1])),opposite=summ(nb[:,2],ob_approx[2])))
(a.out/'analysis_summary.json').write_text(json.dumps(summary,indent=2,default=float))
print(json.dumps(summary,indent=2,default=float))
