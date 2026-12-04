#!/usr/bin/env python3
"""Recovered verbatim from the analysis session log (inline code run at 2026-10-22T02:42Z); this file preserves the code that
produced the committed table(s). Only the job-submission wrapper was removed. Run from the repository root (needs ~48 GB RAM; was run under srun).
Verified on 2026-11-17 to reproduce the committed output exactly (see src/recovered/README.md).
"""
import pandas as pd, numpy as np, pyarrow.parquet as pq
from scipy import stats
import os
from pathlib import Path
P=str(Path(__file__).resolve().parents[2]); D=os.environ.get("EDITING_DATA_ROOT", P + "/data")
cov=pd.read_csv(f"{D}/processed/discovery/expression/covariates.tsv",sep="\t").set_index("sample"); excl=set(pd.read_csv(f"{P}/results/qc/discovery/exclusions.tsv",sep="\t")["sample"])
S=pd.read_csv(f"{P}/results/tables/discovery/pancancer_editing_tn_adjusted_shared.tsv",sep="\t")
M=f"{D}/intermediate/discovery_cohort/matrix"; sites=pd.read_csv(M+"/sites.tsv",sep="\t",usecols=["site_id"]).site_id.to_numpy(); idx=pd.Index(sites).get_indexer(S.site_id)
rows=[]
for c in ["BRCA","HNSC","KIRC","LIHC","LUAD","STAD","THCA"]:
    cv=cov[(cov.cancer_type==c)&~cov.index.isin(excl)]; pt=cv[cv.tumor_normal=="tumor"].patient_id; pn=cv[cv.tumor_normal=="normal"].patient_id
    pairs=[(t,n) for p in sorted(set(pt)&set(pn)) for t in pt.index[pt==p] for n in pn.index[pn==p]]; T=[t for t,n in pairs]; N=[n for t,n in pairs]
    dA1=(cv.loc[T,"ADAR_log2cpm"].to_numpy()-cv.loc[N,"ADAR_log2cpm"].to_numpy()); dA2=(cv.loc[T,"ADARB1_log2cpm"].to_numpy()-cv.loc[N,"ADARB1_log2cpm"].to_numpy()); dAEI=(cv.loc[T,"AEI_pct"].to_numpy()-cv.loc[N,"AEI_pct"].to_numpy())
    lev=pq.read_table(M+"/level_wide.parquet",columns=T+N).to_pandas().to_numpy()[idx]; er=pq.read_table(M+"/er_wide.parquet",columns=T+N).to_pandas().to_numpy()[idx]
    L=np.where(er>=20,lev,np.nan); y=np.log((L+0.01)/1.02/(1-(L+0.01)/1.02)); d=y[:,:len(T)]-y[:,len(T):]
    for k,s in enumerate(S.site_id):
        m=~np.isnan(d[k])
        if m.sum()<10: continue
        rows.append({"cancer":c,"site_id":s,"gene":S.gene_name[k],"n":int(m.sum()),"rho_dADAR1":stats.spearmanr(d[k][m],dA1[m])[0],"rho_dADARB1":stats.spearmanr(d[k][m],dA2[m])[0],"rho_dAEI":stats.spearmanr(d[k][m],dAEI[m])[0]})
    rows.append({"cancer":c,"site_id":"__cohort__","gene":"ADARB1 T-N mean log2CPM diff","n":len(pairs),"rho_dADAR1":float(np.mean(dA1)),"rho_dADARB1":float(np.mean(dA2)),"rho_dAEI":float(np.mean(dAEI))})
R=pd.DataFrame(rows); R.to_csv(f"{P}/results/tables/discovery/s_tn_adar_dependence.tsv",sep="\t",index=False)
pd.set_option("display.width",200)
print(R[R.site_id=="__cohort__"].round(3).to_string(index=False))
fl=R[R.site_id=="chrX:154351582:-:T>C"]; print("FLNA:"); print(fl.round(3).to_string(index=False))
g=R[R.site_id!="__cohort__"].groupby("site_id").agg(gene=("gene","first"),k=("n","size"),rho_A1=("rho_dADAR1","median"),rho_B1=("rho_dADARB1","median"),rho_AEI=("rho_dAEI","median")).sort_values("rho_B1")
print(g.round(2).to_string())
