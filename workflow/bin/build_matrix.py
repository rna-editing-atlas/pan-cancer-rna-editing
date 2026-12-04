#!/usr/bin/env python3
"""Build the coverage-aware editing matrix (data model, §10) — wide Parquet form (v2, scales to
>700 samples × >1 M sites; the long form is written only with --long for small cohorts).

For each sample × union HC A>G site: edited reads (G on transcribed strand), reference reads (A),
er = edited+ref, level = edited/er. Semantics (unchanged from v1):
   measurable        er >= quant_min_cov            → level stored
   low_coverage      1 <= er < quant_min_cov        → level NaN (level_raw available from counts)
   not_covered       no reads at the site           → counts NaN
   failed_sample     sample in --exclude            → whole column NaN
Insufficient coverage is never encoded as 0 (mandatory).
Outputs in --out: sites.tsv (row order), samples.txt (column order), level_wide.parquet (float32, NaN =
not measurable), edited_wide.parquet (int32, -1 = not covered), er_wide.parquet (int32, -1 = not covered),
matrix_summary.tsv; with --long also editing_long.tsv.gz.
Usage: build_matrix.py --params p.json --sites hc_ag_sites.bed --quant samples_quant.tsv --out DIR [--exclude excl.tsv] [--long]
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--params", required=True); ap.add_argument("--sites", required=True)
ap.add_argument("--quant", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--exclude"); ap.add_argument("--long", action="store_true")
a = ap.parse_args()
prm = json.load(open(a.params)); mc = prm["quant_min_cov"]
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
sites = pd.read_csv(a.sites, sep="\t", header=None, names=["chrom", "start", "pos", "site_id", "score", "strand"], dtype={"chrom": str})
sites = sites.drop_duplicates("site_id").reset_index(drop=True)
key = pd.MultiIndex.from_arrays([sites.chrom, sites.pos])
idx = pd.Series(np.arange(len(sites)), index=key)
plus = (sites.strand == "+").to_numpy()
excl = set(pd.read_csv(a.exclude, sep="\t")["sample"]) if a.exclude else set()
qs = pd.read_csv(a.quant, sep="\t").drop_duplicates("sample")
n, m = len(sites), len(qs)
level = np.full((n, m), np.nan, dtype=np.float32)
edited = np.full((n, m), -1, dtype=np.int32)
er = np.full((n, m), -1, dtype=np.int32)
summ = []
for j, r in enumerate(qs.itertuples()):
    if r.sample in excl:
        summ.append({"sample": r.sample, "sites": n, "measurable": 0, "low_coverage": 0, "not_covered": 0, "failed_sample": n, "measurable_zero": 0, "median_level_measurable": np.nan}); continue
    q = pd.read_csv(r.quant, sep="\t", usecols=[0, 1, 6], names=["chrom", "pos", "bc"], header=0, dtype={"chrom": str}, compression="gzip")
    bc = np.array(q["bc"].str.strip("[]").str.split(",").tolist(), dtype=np.int64)
    pos_idx = idx.reindex(pd.MultiIndex.from_arrays([q.chrom, q.pos])).to_numpy()
    ok = ~np.isnan(pos_idx); pi = pos_idx[ok].astype(int); b = bc[ok]
    ed = np.where(plus[pi], b[:, 2], b[:, 1]); rf = np.where(plus[pi], b[:, 0], b[:, 3])
    e_r = ed + rf
    edited[pi, j] = ed; er[pi, j] = e_r
    meas = e_r >= mc
    lv = np.full(len(pi), np.nan, dtype=np.float32); lv[meas] = ed[meas] / e_r[meas]
    level[pi, j] = lv
    summ.append({"sample": r.sample, "sites": n, "measurable": int(meas.sum()), "low_coverage": int(((e_r >= 1) & ~meas).sum()),
                 "not_covered": int(n - len(pi) + (e_r == 0).sum()), "failed_sample": 0,
                 "measurable_zero": int((lv == 0).sum()), "median_level_measurable": float(np.nanmedian(lv)) if meas.any() else np.nan})
    print(j + 1, r.sample, flush=True)
cols = qs["sample"].tolist()
sites[["site_id", "chrom", "pos", "strand"]].to_csv(out / "sites.tsv", sep="\t", index=False)
Path(out / "samples.txt").write_text("\n".join(cols) + "\n")
pd.DataFrame(level, columns=cols).to_parquet(out / "level_wide.parquet")
pd.DataFrame(edited, columns=cols).to_parquet(out / "edited_wide.parquet")
pd.DataFrame(er, columns=cols).to_parquet(out / "er_wide.parquet")
pd.DataFrame(summ).to_csv(out / "matrix_summary.tsv", sep="\t", index=False)
if a.long:
    rows = []
    for j, s in enumerate(cols):
        d = pd.DataFrame({"site_id": sites.site_id, "chrom": sites.chrom, "pos": sites.pos, "strand": sites.strand, "sample": s,
                          "edited": edited[:, j].astype(float), "ref": (er[:, j] - edited[:, j]).astype(float), "coverage": er[:, j].astype(float), "level": level[:, j]})
        d.loc[d.edited < 0, ["edited", "ref", "coverage"]] = np.nan
        d["missing_reason"] = np.where(d.coverage.isna(), "not_covered", np.where(d.coverage < mc, "low_coverage", ""))
        if s in excl:
            d["missing_reason"] = "failed_sample"
        rows.append(d)
    pd.concat(rows, ignore_index=True).to_csv(out / "editing_long.tsv.gz", sep="\t", index=False, compression="gzip")
print(pd.DataFrame(summ).describe().loc[["min", "50%", "max"]].round(0).to_string())
