#!/usr/bin/env python3
"""Recovered verbatim from the analysis session log (inline code run at 2026-10-27T14:05Z); this file preserves the code that
produced the committed table(s). Only the job-submission wrapper was removed. Run from the repository root.
Verified on 2026-11-17 to reproduce the committed output exactly (see src/recovered/README.md).
"""
import pandas as pd, numpy as np; pd.set_option("display.width",260)
V=pd.read_csv("results/tables/validation/validation_candidates_scored.tsv",sep="\t")
rep=V[V.verdict=="replicated"]
# candidate profiles: S_TN replicated, with functional annotation and cohorts
s=rep[(rep.set=="S_TN")&(rep.test=="V2_adjusted")].groupby(["site_id","gene_name","region","repeat_class","recoding"]).agg(cohorts=("cancer",lambda x:",".join(sorted(x))),k=("cancer","nunique"),disc=("disc_effect","first"),val_mean=("val_effect","mean")).reset_index().sort_values("k",ascending=False)
print("S_TN replicated (adjusted):"); print(s.round(3).to_string(index=False))
c=rep[rep.test.str.startswith("V3")].groupby(["site_id","gene_name","region","repeat_class"]).agg(cohorts=("cancer",lambda x:",".join(sorted(x))),k=("cancer","nunique"),val_mean=("val_effect","mean")).reset_index().sort_values("k",ascending=False)
print("\ncis replicated, top 20 by cohorts:"); print(c.head(20).round(3).to_string(index=False))
c.to_csv("results/tables/validation/cis_replicated_sites.tsv",sep="\t",index=False); s.to_csv("results/tables/validation/s_tn_replicated_sites.tsv",sep="\t",index=False)
