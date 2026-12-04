#!/usr/bin/env python3
"""x08: post hoc descriptive positive control (spec amendment A6). Does each knockdown move editing anywhere?
Usage: x08_positive_control.py <cohort>. Outputs x08_<cohort>_positive_control.tsv (per contrast, universe-wide) and
x08_<cohort>_canonical_substrates.tsv (levels per arm at canonical ADAR2 targets present in the universe)."""
import sys
import numpy as np, pandas as pd
from xlib import OUT

cohort = sys.argv[1]
U = pd.read_csv(OUT / "x00_universe_sites.tsv.gz", sep="\t", index_col=0)
s = pd.read_csv(OUT / f"x03_{cohort}_primary_site_stats.tsv.gz", sep="\t", index_col=0).reindex(U.index)
rows = []
for c in ("A2", "A1", "A12", "A2vA1"):
    t = s[f"{c}_testable"].fillna(False).astype(bool); q = s[f"{c}_fdr_univ"]; d = s[f"{c}_dlogit"]; b = t & (s.level_base >= 0.05)
    rows.append({"contrast": c, "testable": int(t.sum()), "fdr_lt_0.10_down": int(((q < .1) & (d < 0)).sum()), "fdr_lt_0.10_up": int(((q < .1) & (d > 0)).sum()),
                 "median_dlogit_baseline_ge_0.05": float(d[b].median()), "n_baseline_ge_0.05": int(b.sum()),
                 "median_dlevel_baseline_ge_0.05": float(s.loc[b, f"{c}_dlevel"].median())})
pd.DataFrame(rows).to_csv(OUT / f"x08_{cohort}_positive_control.tsv", sep="\t", index=False)
G = ["FLNA", "AZIN1", "COG3", "BLCAP", "COPA", "CYFIP2", "FLNB", "GRIA2", "NEIL1", "IGFBP7"]
g = U[U.gene_name.isin(G)].index
cols = ["level_control", "level_siADAR1", "level_siADAR2", "level_siADAR1_ADAR2", "meancov_control", "A2_testable", "A2_dlogit", "A2_lo95", "A2_hi95", "A2_p", "A1_dlogit"]
out = U.loc[g, ["gene_name", "region", "S_dec", "S_rep"]].join(s.loc[g, cols])
out[out.meancov_control.notna()].to_csv(OUT / f"x08_{cohort}_canonical_substrates.tsv", sep="\t")
print(pd.DataFrame(rows).to_string()); print(out[out.A2_testable.fillna(False).astype(bool)].to_string())
