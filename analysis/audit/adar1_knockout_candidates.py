#!/usr/bin/env python3
"""Recovered verbatim from the analysis session log (inline code run at 2026-11-16T04:57Z); this file preserves the code that
produced the committed table(s). Only the job-submission wrapper was removed. Run from the repository root.
Verified on 2026-11-17 to reproduce the committed output exactly (see src/recovered/README.md).
"""
import pandas as pd, numpy as np
import os
D=os.environ.get("EDITING_DATA_ROOT", "data").rstrip("/") + "/"; T="results/tables/"
sites=pd.read_csv(D+"intermediate/discovery_cohort/matrix/sites.tsv",sep="\t")
ann=pd.read_csv(D+"processed/annotation/discovery_sites.annot.tsv.gz",sep="\t",usecols=["site_id","repeat_class","gene_name","region"])
s39=pd.read_csv(T+"discovery/pancancer_editing_tn_adjusted_shared.tsv",sep="\t").site_id
cis=pd.read_csv(T+"validation/cis_replicated_sites.tsv",sep="\t").site_id
sh=pd.read_csv(T+"discovery/cis_host_coupling_shortlist.tsv",sep="\t").site_id
un=pd.read_csv(T+"discovery/pancancer_editing_tn_unadjusted_shared.tsv",sep="\t").site_id
rng=np.random.default_rng(20260929)
bg=rng.choice(un.to_numpy(),size=1000,replace=False)     # activity-coupled reference set: random 1,000 of the 2,150 unadjusted-shared sites
sets={"S_TN_39":set(s39),"cis_replicated":set(cis),"cis_shortlist":set(sh),"control_AZIN1":{"chr8:102829408:-:T>C"},"unadjusted_shared_random1000":set(bg)}
rows=[(s,k) for k,v in sets.items() for s in v]
C=pd.DataFrame(rows,columns=["site_id","set"]).groupby("site_id").set.agg(";".join).reset_index().merge(sites,on="site_id").merge(ann,on="site_id",how="left")
C.to_csv("results/tables/audit/adar1ko_candidate_sites.tsv",sep="\t",index=False)
C.assign(start=C.pos-1)[["chrom","start","pos","site_id"]].sort_values(["chrom","start"]).to_csv(os.environ.get("EDITING_SCRATCH", "scratch") + "/adar_ko/sites.bed",sep="\t",index=False,header=False)
print(len(C), C.set.str.split(";").explode().value_counts().to_dict())
