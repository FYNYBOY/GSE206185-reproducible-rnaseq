#!/usr/bin/env python3
"""Recreate only the new round-2 comparisons from preserved inputs.
No R fit, new sequencing, or inferred enrichment tables are performed."""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
p=argparse.ArgumentParser()
p.add_argument("--archive", type=Path, required=True)
p.add_argument("--original-2022", type=Path, required=True)
p.add_argument("--package", type=Path, default=Path(__file__).resolve().parents[1])
a=p.parse_args(); root=a.archive; pack=a.package; out=pack/"results"; out.mkdir(parents=True,exist_ok=True)
rev=pd.read_csv(root/"validation_2026/independent_reproduction/results/reversal/all_genes_reversal_analysis_annotated.csv")
assert len(rev)==16507 and rev.gene_id.is_unique
contrasts=[("mutation","Y537S_DMSO_vs_WT_DMSO","Y537S vs WT"),("residual","Y537S_OTX015_vs_WT_DMSO","OTX015-treated Y537S vs WT"),("treatment","Y537S_OTX015_vs_Y537S_DMSO","OTX015 vs Y537S")]
primary=[]; summary=[]; fig,axs=plt.subplots(1,3,figsize=(10.5,3.6),layout="constrained")
for j,(kind,contrast,title) in enumerate(contrasts):
    t=pd.read_csv(root/f"tables/supplementary/Table_S{j+2}_{contrast}_top25_genes.tsv",sep="\t")
    fields=["gene_id","gene_name",kind+"_log2FoldChange",kind+"_wald_padj",kind+"_significant"]
    y=t.merge(rev[fields],left_on="gene_id_versioned",right_on="gene_id",how="left",validate="one_to_one",suffixes=("_primary","_reproduced"))
    z=pd.DataFrame({"contrast":contrast,"gene_id":y.gene_id_versioned,"primary_symbol":y.SYMBOL,"reproduced_symbol":y.gene_name,"primary_lfc":y.log2FoldChange,"primary_fdr":y.padj,"reproduced_lfc":y[kind+"_log2FoldChange"],"reproduced_fdr":y[kind+"_wald_padj"],"reproduced_deg":y[kind+"_significant"]})
    z["same_sign"]=z.primary_lfc*z.reproduced_lfc>0
    z["absolute_lfc_difference"]=(z.primary_lfc-z.reproduced_lfc).abs()
    primary.append(z)
    summary.append(dict(contrast=contrast,primary_top_genes=len(z),matched=z.reproduced_lfc.notna().sum(),same_direction=z.same_sign.sum(),still_deg=z.reproduced_deg.sum(),pearson=z.primary_lfc.corr(z.reproduced_lfc),median_absolute_lfc_difference=z.absolute_lfc_difference.median(),reproduced_deg_total=int(rev[kind+"_significant"].sum())))
    ax=axs[j];ax.scatter(z.primary_lfc,z.reproduced_lfc,s=25,c="#166a9c",edgecolors="white",linewidths=.3)
    lo=min(z.primary_lfc.min(),z.reproduced_lfc.min())-.5; hi=max(z.primary_lfc.max(),z.reproduced_lfc.max())+.5
    ax.plot([lo,hi],[lo,hi],color="#777",ls="--",lw=1);ax.set(xlim=(lo,hi),ylim=(lo,hi),title=title,xlabel="Primary shrunken log₂FC",ylabel="Reproduced shrunken log₂FC");ax.text(.04,.96,f"n = {len(z)}\nr = {summary[-1]['pearson']:.5f}",transform=ax.transAxes,va="top",fontsize=9)
pd.concat(primary).to_csv(out/"primary_top25_reproduced_gene_comparison.csv",index=False)
pd.DataFrame(summary).to_csv(out/"primary_top25_comparison_summary.csv",index=False)
fig.savefig(out/"Figure_S8_top25_cross_run_concordance.png",dpi=300);fig.savefig(out/"Figure_S8_top25_cross_run_concordance.pdf");plt.close(fig)
# WT sensitivity: archived fitted object's count matrix and size factors (previous package).
c=pd.read_csv(pack/"previous_revision/results/GSE206185_reproduced_counts.csv.gz",index_col=0)
sf=pd.read_csv(pack/"previous_revision/results/sample_metadata.csv").set_index("sample_id").size_factor
assert set(c.index)==set(rev.gene_id) and set(c.columns)==set(sf.index)
q=c/sf
r=rev.set_index("gene_id").loc[q.index]
wt=pd.DataFrame(index=q.index)
wt["gene_name"]=r.gene_name
for k,samples in [("mutation",["Y537S_1","Y537S_2"]),("residual",["OTX015_1","OTX015_2"])]:
    mean=q[samples].mean(axis=1)
    for w in ["WT_1","WT_2"]:wt[k+"_vs_"+w]=np.log2((mean+1)/(q[w]+1))
    wt[k+"_significant_full_model"]=r[k+"_significant"]
wt["opposite_direction_full_model"]=r.opposite_direction;wt["closer_to_WT_full_model"]=r.reversal_candidate
wt.index.name="gene_id";wt.to_csv(out/"WT_replicate_sensitivity_all_genes.csv.gz",compression="gzip")
ws=[]
for k,contrast,mask in [("mutation","Mutation DEGs",r.mutation_significant),("residual","Residual DEGs",r.residual_significant),("mutation","Opposite-direction candidates",r.opposite_direction),("mutation","Closer-to-WT candidates",r.reversal_candidate)]:
    v=wt[k+"_vs_WT_1"];w=wt[k+"_vs_WT_2"]; same=(np.sign(v)==np.sign(w))&(np.sign(v)!=0);both=same&(v.abs()>=1)&(w.abs()>=1)
    ws.append(dict(subset=contrast,n=int(mask.sum()),same_nonzero_sign=int(same[mask].sum()),same_sign_both_abs_log2_ratio_ge_1=int(both[mask].sum()),median_absolute_difference=float((v-w).abs()[mask].median())))
pd.DataFrame(ws).to_csv(out/"WT_replicate_sensitivity_summary.csv",index=False)
# Original 2022 GEO processed expression table, no raw count scale or published edgeR FDR presumed.
d=pd.read_excel(a.original_2022).set_index("ENSEMBL");assert d.index.is_unique
r2=rev.copy();r2["ENSEMBL"]=r2.gene_id.str.split(".").str[0];assert r2.ENSEMBL.is_unique
cols=["WT_Contl_1","WT_Contl_2","Y537S_Contl_1","Y537S_Contl_2","Y537S_OTX_1","Y537S_OTX_2"]
x=r2.set_index("ENSEMBL").join(d[cols],how="inner",validate="one_to_one")
x=x.loc[x[cols].notna().all(axis=1)].copy()
means={n:x[[n+"_1",n+"_2"]].mean(axis=1) for n in ["WT_Contl","Y537S_Contl","Y537S_OTX"]}
ss=[];comp=[]
for kind,num,den in [("mutation","Y537S_Contl","WT_Contl"),("residual","Y537S_OTX","WT_Contl"),("treatment","Y537S_OTX","Y537S_Contl")]:
    diff=means[num]-means[den]; lf=x[kind+"_log2FoldChange"]; sel=x[kind+"_significant"]
    z=pd.DataFrame(dict(gene_id=x.gene_id,contrast=kind,original_deposited_mean_difference=diff,reproduced_shrunken_lfc=lf,reproduced_deg=sel))
    comp.append(z)
    ss.append(dict(contrast=kind,matched_genes=len(x),spearman=spearmanr(diff,lf).statistic,reproduced_degs=int(rev[kind+"_significant"].sum()),matched_reproduced_degs=int(sel.sum()),same_direction=int(((diff*lf)>0)[sel].sum()),opposite_direction=int(((diff*lf)<0)[sel].sum()),zero_original_difference=int((diff[sel]==0).sum())))
pd.concat(comp).to_csv(out/"original_2022_processed_expression_comparison.csv.gz",compression="gzip")
pd.DataFrame(ss).to_csv(out/"original_2022_processed_expression_summary.csv",index=False)
# Original Figure 7 is already a historical export; keep original A/B pixels, remove erroneous panel C.
im=Image.open(pack/"original_figures/Figure_7_original_three_panels.jpg")
assert im.size==(2218,856)
im.crop((0,0,1470,856)).save(out/"Figure_7_primary_GO_KEGG.png")
print(pd.DataFrame(summary).to_string(index=False));print(pd.DataFrame(ws).to_string(index=False));print(pd.DataFrame(ss).to_string(index=False))
