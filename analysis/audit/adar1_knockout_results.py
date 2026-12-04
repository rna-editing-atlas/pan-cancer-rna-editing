#!/usr/bin/env python3
"""Recovered verbatim from the analysis session log (inline code run at 2026-11-16T05:01Z); this file preserves the code that
produced the committed table(s). Only the job-submission wrapper was removed. Run from the repository root, after adar1ko_quantify.sh.
Verified on 2026-11-17 to reproduce the committed output exactly (see src/recovered/README.md).
"""
import pandas as pd, numpy as np, glob, re
import os
W=os.environ.get("EDITING_SCRATCH", "scratch") + "/adar_ko/"
C=pd.read_csv("results/tables/audit/adar1ko_candidate_sites.tsv",sep="\t")
key=C.chrom+":"+C.pos.astype(str)
rows={}
for f in sorted(glob.glob(W+"q_*/*.quant.txt.gz")):
    s=f.split("/")[-1].replace(".quant.txt.gz","")
    q=pd.read_csv(f,sep="\t"); bc=q["BaseCount[A,C,G,T]"].str.strip("[]").str.split(",",expand=True).astype(int); bc.columns=list("ACGT")
    q=pd.concat([q[["Region","Position","Reference"]],bc],axis=1); q.index=q.Region+":"+q.Position.astype(str)
    rows[s]=q
out=C.copy()
for s,q in rows.items():
    q=q.reindex(key.values)
    plus=(C.strand=="+").to_numpy()
    ref=np.where(plus,q["A"],q["T"]).astype(float); alt=np.where(plus,q["G"],q["C"]).astype(float)
    cov=ref+alt; out[s+"_cov"]=np.nan_to_num(cov); out[s+"_level"]=np.where(cov>=20,alt/np.maximum(cov,1),np.nan)
hek_wt=[c for c in out.columns if "HEK_WT" in c and c.endswith("_level")]; hek_ko=[c for c in out.columns if "HEK_ADAR1KO" in c and c.endswith("_level")]
out["n_wt"]=out[hek_wt].notna().sum(1); out["n_ko"]=out[hek_ko].notna().sum(1)
out["wt_mean"]=out[hek_wt].mean(1); out["ko_mean"]=out[hek_ko].mean(1)
out["testable"]=(out.n_wt>=2)&(out.n_ko>=2)&(out.wt_mean>=0.02)
out["ko_over_wt"]=np.where(out.testable,out.ko_mean/out.wt_mean,np.nan)
out["class"]=np.where(~out.testable,"not_testable",np.where(out.ko_over_wt<=0.2,"ADAR1_dependent",np.where(out.ko_over_wt>=0.7,"retained_in_ADAR1_KO","partial")))
out.to_csv("results/tables/audit/adar1ko_candidate_results.tsv",sep="\t",index=False)
pd.set_option("display.width",230)
for st in ["unadjusted_shared_random1000","S_TN_39","cis_replicated","cis_shortlist","control_AZIN1"]:
    d=out[out.set.str.contains(st)]; t=d[d.testable]
    print(st,"n",len(d),"measured(cov>=20 in >=2+2)",int(((d.n_wt>=2)&(d.n_ko>=2)).sum()),"testable",len(t),"median KO/WT %.3f"%t.ko_over_wt.median() if len(t) else "", t["class"].value_counts().to_dict())
print(out[out.set.str.contains("S_TN_39|AZIN1")&((out.n_wt>=2)&(out.n_ko>=2))][["gene_name","region","repeat_class","site_id","wt_mean","ko_mean","ko_over_wt","class"]].round(3).sort_values("ko_over_wt").to_string(index=False))
f=out[out.site_id=="chrX:154351582:-:T>C"]; print(f[[c for c in out.columns if "HEK" in c]].round(3).T.to_string())
