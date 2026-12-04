#!/usr/bin/env python3
"""D-058 X3 reference (amendment B4 item 2) from GSE131907: per harmonised group, mean over samples (nLung+tLung, >=20 cells of the
group) of per-sample pseudobulk CPM; groups with >=50 cells in total. Output ref_profile_gse131907.parquet (genes x groups)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
INT = Path("data/intermediate/luad_singlecell_2026-11-20")
from x01b_gse131907_analysis_harm import harm   # noqa: E402
pb = pd.read_parquet(INT / "gse131907/gse131907_lung_pseudobulk_umi.parquet")
meta = pd.DataFrame([c.split("|") for c in pb.columns], columns=["Sample", "Origin", "Cell_type", "Cell_subtype"], index=pb.columns)
meta = meta[meta.Origin.isin(["nLung", "tLung"])]
meta["group"] = [harm(a, b) for a, b in zip(meta.Cell_type, meta.Cell_subtype)]
pc = pd.read_csv(INT / "gse131907/gse131907_percell_adar.tsv.gz", sep="\t", index_col=0, usecols=["cell", "Sample", "Cell_type", "Cell_subtype"])
pc = pc[pc.Sample.isin(meta.Sample.unique())]; pc["group"] = [harm(a, b) for a, b in zip(pc.Cell_type, pc.Cell_subtype)]
ncell = pc.groupby(["Sample", "group"]).size()
agg = pb[meta.index].T.groupby([meta.Sample, meta.group]).sum().T           # genes x (Sample, group)
prof = {}
for g in sorted(meta.group.unique()):
    if g in ("other", "mesothelial") or pc.group.eq(g).sum() < 50: continue
    cols = [c for c in agg.columns if c[1] == g and ncell.get(c, 0) >= 20]
    if not cols: continue
    X = agg[cols]; prof[g] = (X.div(X.sum(0), axis=1) * 1e6).mean(1)
P = pd.DataFrame(prof); P.to_parquet(INT / "ref_profile_gse131907.parquet"); print(P.shape, list(P.columns))
