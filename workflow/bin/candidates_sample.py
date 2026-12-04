#!/usr/bin/env python3
"""Stage 1 of candidate construction (scalable form of candidates.parse_discovery): one sample →
compact Parquet of positions passing the per-sample evidence rule (cov >= min_cov, alt reads >= min_alt).
Identical logic to candidates.py:parse_discovery; dtypes compacted (chrom category, pos int32, counts int32).
Usage: candidates_sample.py --params p.json --sample S --discovery S.reditools.txt.gz --out DIR
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd

PRIMARY = [f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]]
BASES = np.array(list("ACGT"))
ap = argparse.ArgumentParser()
ap.add_argument("--params", required=True); ap.add_argument("--sample", required=True)
ap.add_argument("--discovery", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); prm = json.load(open(a.params)); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
cols = ["chrom", "pos", "ref", "strand_col", "cov", "meanq", "bc"]
rows = []
for ch in pd.read_csv(a.discovery, sep="\t", usecols=[0, 1, 2, 3, 4, 5, 6], names=cols, header=0,
                      chunksize=1_000_000, dtype={"chrom": str}, compression="gzip"):
    ch = ch[ch.chrom.isin(PRIMARY)]
    ch["ref"] = ch["ref"].str.upper(); ch = ch[ch.ref.isin(list("ACGT"))]
    if not len(ch):
        continue
    bc = np.array(ch["bc"].str.strip("[]").str.split(",").tolist(), dtype=np.int64)
    refi = ch["ref"].map({"A": 0, "C": 1, "G": 2, "T": 3}).to_numpy()
    ar = np.arange(len(bc)); refn = bc[ar, refi]
    alt = bc.copy(); alt[ar, refi] = -1
    order = np.argsort(-alt, axis=1); alti = order[:, 0]
    altn = alt[ar, alti]; alt2n = np.maximum(alt[ar, order[:, 1]], 0); cov = bc.sum(1)
    keep = (cov >= prm["min_cov"]) & (altn >= prm["min_alt_reads"])
    rows.append(pd.DataFrame({"chrom": pd.Categorical(ch["chrom"].to_numpy()[keep], categories=PRIMARY),
                              "pos": ch["pos"].to_numpy()[keep].astype(np.int32),
                              "gref": pd.Categorical(ch["ref"].to_numpy()[keep], categories=list("ACGT")),
                              "galt": pd.Categorical(BASES[alti[keep]], categories=list("ACGT")),
                              "cov": cov[keep].astype(np.int32), "ref_n": refn[keep].astype(np.int32),
                              "alt_n": altn[keep].astype(np.int32), "alt2_n": alt2n[keep].astype(np.int32)}))
d = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
d.to_parquet(out / f"{a.sample}.evidence.parquet")
print(a.sample, len(d))
