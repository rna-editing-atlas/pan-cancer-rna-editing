#!/usr/bin/env python3
"""D-058 X2d (amendment B7, post hoc exploratory): is the within-type ADARB1 decline in GSE308103 unusual among all genes?"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/luad_single_cell"
INT = Path("data/intermediate/luad_singlecell_2026-11-20")
PB = pd.read_parquet(INT / "gse308103_pseudobulk.parquet"); ag = pd.read_csv(OUT / "x02_expression_by_sample_type.tsv", sep="\t")
cols = pd.DataFrame([c.split("|") for c in PB.columns], columns=["patient", "tissue", "type"], index=PB.columns)
cpm = PB.div(PB.sum(0), axis=1) * 1e6
rows = []
for ty in sorted(cols.type.unique()):
    ok = ag[(ag.type == ty) & (ag.cells >= 20)].groupby("patient").tissue.nunique(); pts = ok.index[ok == 2]
    if len(pts) < 10: continue
    N = cpm[[f"{p}|Normal|{ty}" for p in pts]].to_numpy(); L = cpm[[f"{p}|LUAD|{ty}" for p in pts]].to_numpy()
    keep = np.median(N, 1) >= 10; d = np.median(np.log2(L + 1) - np.log2(N + 1), 1)
    s = pd.Series(d[keep], index=PB.index[keep]); pct = s.rank(pct=True)
    rows.append({"type": ty, "n_pairs": len(pts), "genes_tested": int(keep.sum()), "median_shift_all_genes": float(s.median()),
                 **{f"{g}_diff": float(s.get(g, np.nan)) for g in ("ADARB1", "ADAR", "ACTB", "GAPDH")},
                 **{f"{g}_pct": float(pct.get(g, np.nan)) for g in ("ADARB1", "ADAR", "ACTB", "GAPDH")}})
R = pd.DataFrame(rows); R.to_csv(OUT / "x02d_adarb1_specificity.tsv", sep="\t", index=False); print(R.round(3).to_string())
