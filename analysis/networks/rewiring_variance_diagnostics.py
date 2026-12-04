#!/usr/bin/env python3
"""Recovered verbatim from the analysis session log (inline code run at 2026-10-27T14:03Z); this file preserves the code that
produced the committed table(s). Only the job-submission wrapper was removed. Run from any directory (absolute paths; ~48 GB RAM; was run under srun).
Verified on 2026-11-17 to reproduce the committed output exactly (see src/recovered/README.md).
"""
import pandas as pd, numpy as np, glob, os
from scipy import stats
import os
from pathlib import Path
REPO=Path(__file__).resolve().parents[2]
R=os.environ.get("EDITING_DATA_ROOT", str(REPO / "data")) + "/processed"
rows=[]
for tag,pref in [("discovery","discovery"),("validation","validation")]:
    for d in sorted(glob.glob(f"{R}/{pref}/rewiring/*/hub_dimensions.tsv")):
        c=os.path.basename(os.path.dirname(d)); h=pd.read_csv(d,sep="\t").set_index("site_id")
        st=pd.read_csv(f"{R}/{pref}/networks/{c}/tumor/sites_used.tsv",sep="\t").set_index("site_id")
        sn=pd.read_csv(f"{R}/{pref}/networks/{c}/normal/sites_used.tsv",sep="\t").set_index("site_id")
        h=h[[c2 for c2 in ["rewiring_z","n_edges_tested","D_s"] if c2 in h.columns]]
        j=h.join(st[["n_measurable","variability","prevalence","mean_level"]].rename(columns=lambda x:x+"_t")).join(sn[["n_measurable","variability","prevalence"]].rename(columns=lambda x:x+"_n")).dropna(subset=["rewiring_z"])
        if len(j)<50: continue
        lv=np.log2((j.variability_t+1e-6)/(j.variability_n+1e-6)); dn=j.n_measurable_t-j.n_measurable_n
        rows.append({"set":tag,"cancer":c,"n_sites":len(j),"rho_z_vs_logVarRatio":stats.spearmanr(j.rewiring_z,lv,nan_policy="omit")[0],
                     "rho_z_vs_absLogVarRatio":stats.spearmanr(j.rewiring_z,lv.abs(),nan_policy="omit")[0],
                     "rho_z_vs_dNmeas":stats.spearmanr(j.rewiring_z,dn,nan_policy="omit")[0],
                     "rho_z_vs_nEdges":stats.spearmanr(j.rewiring_z,j.n_edges_tested,nan_policy="omit")[0],
                     "rho_z_vs_meanLevel":stats.spearmanr(j.rewiring_z,j.mean_level_t,nan_policy="omit")[0],
                     "rho_z_vs_prevalence":stats.spearmanr(j.rewiring_z,j.prevalence_t,nan_policy="omit")[0]})
D=pd.DataFrame(rows); pd.set_option("display.width",250); print(D.round(3).to_string(index=False))
D.to_csv(REPO / "results/tables/discovery/rewiring_variance_diagnostics.tsv",sep="\t",index=False)
print()
for c in ["HNSC","KIRC","LIHC","LUAD"]:
    a=pd.read_csv(f"{R}/discovery/rewiring/{c}/hub_dimensions.tsv",sep="\t").set_index("site_id").rewiring_z
    b=pd.read_csv(f"{R}/validation/rewiring/{c}/hub_dimensions.tsv",sep="\t").set_index("site_id").rewiring_z
    i=a.index.intersection(b.index); m=a[i].notna()&b[i].notna()
    print(c,"common",int(m.sum()),"rho(z_disc,z_val)=%.3f"%stats.spearmanr(a[i][m],b[i][m])[0],"median z disc %.2f val %.2f"%(a[i][m].median(),b[i][m].median()))
