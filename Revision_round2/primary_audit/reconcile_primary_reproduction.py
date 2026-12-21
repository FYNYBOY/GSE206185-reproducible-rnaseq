#!/usr/bin/env python3
"""Run after recovering the full primary all_genes.tsv outputs; no input is inferred."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
p=argparse.ArgumentParser()
p.add_argument("--primary-contrast-dir",type=Path,required=True)
p.add_argument("--archive",type=Path,required=True)
p.add_argument("--out",type=Path,required=True)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
r=pd.read_csv(a.archive/"validation_2026/independent_reproduction/results/reversal/all_genes_reversal_analysis_annotated.csv")
assert r.gene_id.is_unique
rows=[]
for k,name,expected in [("mutation","Y537S_DMSO_vs_WT_DMSO",846),("residual","Y537S_OTX015_vs_WT_DMSO",2539),("treatment","Y537S_OTX015_vs_Y537S_DMSO",2359)]:
    d=pd.read_csv(a.primary_contrast_dir/f"{name}_all_genes.tsv",sep="\t")
    required=["gene_id_versioned","log2FoldChange","padj"]
    assert set(required)<=set(d.columns),f"Missing columns: {required}"
    assert d.gene_id_versioned.notna().all() and d.gene_id_versioned.is_unique
    d=d.rename(columns={"gene_id_versioned":"gene_id","log2FoldChange":"primary_lfc","padj":"primary_fdr"})
    d["primary_deg"]=(d.primary_fdr<.05)&(d.primary_lfc.abs()>=1)
    z=r[["gene_id",k+"_log2FoldChange",k+"_wald_padj",k+"_significant"]].rename(columns={k+"_log2FoldChange":"repro_lfc",k+"_wald_padj":"repro_fdr",k+"_significant":"repro_deg"})
    x=d[["gene_id","primary_lfc","primary_fdr","primary_deg"]].merge(z,on="gene_id",how="outer",validate="one_to_one",indicator=True)
    both=x._merge.eq("both"); pa=x.primary_deg.eq(True); re=x.repro_deg.eq(True)
    x["same_direction"]=np.sign(x.primary_lfc)==np.sign(x.repro_lfc)
    x["repro_only_cause"]="";x.loc[(~pa)&re&x._merge.eq("right_only"),"repro_only_cause"]="gene absent in primary"
    x.loc[(~pa)&re&both,"repro_only_cause"]="primary FDR and/or effect-size threshold"
    x["primary_only_cause"]="";x.loc[pa&(~re)&x._merge.eq("left_only"),"primary_only_cause"]="gene absent in reproduction"
    x.loc[pa&(~re)&both,"primary_only_cause"]="reproduction FDR and/or effect-size threshold"
    x.to_csv(a.out/f"{name}_full_reconciliation.csv",index=False)
    rows.append(dict(contrast=name,primary_tested=len(d),primary_expected_n=16503,primary_count_matches=len(d)==16503,primary_degs=int(pa.sum()),primary_expected_degs=expected,deg_count_matches=int(pa.sum())==expected,reproduced_tested=len(z),reproduced_degs=int(re.sum()),common_tested=int(both.sum()),primary_only_tested=int(x._merge.eq("left_only").sum()),repro_only_tested=int(x._merge.eq("right_only").sum()),deg_intersection=int((pa&re).sum()),deg_union=int((pa|re).sum()),deg_jaccard=(pa&re).sum()/(pa|re).sum(),shared_deg_same_direction=int((pa&re&x.same_direction).sum()),all_matched_pearson=x.loc[both,"primary_lfc"].corr(x.loc[both,"repro_lfc"])))
pd.DataFrame(rows).to_csv(a.out/"full_reconciliation_summary.csv",index=False)
print(pd.DataFrame(rows).to_string(index=False))
