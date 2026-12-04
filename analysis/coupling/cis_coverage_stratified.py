#!/usr/bin/env python3
"""Coverage-stratified re-test of the cis host-coupling candidates (SA3 QC follow-up; D-037).
Question: does a host-gene editing–expression association survive when the coverage floor cannot produce it?
For each candidate (cis shortlist + cross-cancer meta FDR<0.05 set) and each (cancer, group) where it was tested:
  r_20  : masked Pearson of residualised logit level vs residualised host log2CPM over samples with er >= 20 (as published)
  r_50  : same, restricted to samples with er >= 50 (editing level reliable; low-coverage samples removed)
  r_hi  : same, restricted to the upper half of that site's coverage distribution (adaptive, >= n_min samples)
  r_cov : partial correlation of level vs expression given the site's own coverage (rank-residualised), er >= 20
Residualisation uses the same covariates as sa3_networks (AEI, ADAR1, log10 depth [+cohort]).
A candidate is 'coverage-robust' if sign is preserved and |r| >= 0.8 x |r_20| in both r_50 (when n >= n_min) and r_cov.
Usage: cis_coverage_stratified.py --net DIR --matrix DIR --expr DIR --exclusions TSV --tables DIR --out DIR
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--net", required=True); ap.add_argument("--matrix", required=True); ap.add_argument("--expr", required=True)
ap.add_argument("--exclusions", required=True); ap.add_argument("--tables", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--n_min", type=int, default=10)
a = ap.parse_args(); M = Path(a.matrix); E = Path(a.expr); T = Path(a.tables); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
cov = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample"); excl = set(pd.read_csv(a.exclusions, sep="\t")["sample"])
cpm = pd.read_parquet(E / "log2cpm.parquet")
sites_all = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id"]).site_id.to_numpy(); sidx = pd.Index(sites_all)
short = pd.read_csv(T / "cis_host_coupling_shortlist.tsv", sep="\t").assign(cset="shortlist")
meta = pd.read_csv(T / "cis_host_coupling_meta_fdr05.tsv", sep="\t").assign(cset="meta_fdr05")
cands = pd.concat([short, meta])[["group", "site_id", "gene_id", "gene_name", "z_re", "cset"]].drop_duplicates(["group", "site_id", "gene_id"])
allc = pd.read_csv(T / "cis_host_coupling_all.tsv.gz", sep="\t", usecols=["cancer", "group", "site_id", "gene_id", "r_adj", "n", "fdr", "rho_cov"])


def resid(y, X):
    m = ~np.isnan(y)
    if m.sum() < X.shape[1] + 3:
        return np.full_like(y, np.nan)
    b, *_ = np.linalg.lstsq(X[m], y[m], rcond=None); r = np.full_like(y, np.nan); r[m] = y[m] - X[m] @ b
    return r


def pearson(x, y):
    m = ~np.isnan(x) & ~np.isnan(y)
    return (stats.pearsonr(x[m], y[m])[0] if m.sum() >= a.n_min else np.nan), int(m.sum())


rows = []
for (c, g), sub in allc.merge(cands, on=["group", "site_id", "gene_id"]).groupby(["cancer", "group"]):
    smp = cov.index[(cov.cancer_type == c) & (cov.tumor_normal == g) & ~cov.index.isin(excl) & cov.index.isin(cpm.columns)].tolist()
    if len(smp) < a.n_min:
        continue
    cvs = cov.loc[smp]; X = np.column_stack([np.ones(len(smp)), cvs.AEI_pct, cvs.ADAR_log2cpm, cvs.log10_pairs]).astype(float)
    if cvs.cohort.nunique() > 1:
        X = np.column_stack([X, pd.get_dummies(cvs.cohort, drop_first=True).to_numpy(float)])
    idx = sidx.get_indexer(sub.site_id)
    lev = pq.read_table(M / "level_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]
    er = pq.read_table(M / "er_wide.parquet", columns=smp).to_pandas().to_numpy()[idx].astype(float)
    G = cpm.reindex(sub.gene_id.unique())[smp]
    for k, r in enumerate(sub.itertuples()):
        e = er[k]; L = np.where(e >= 20, lev[k], np.nan)
        y = np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02))
        x = G.loc[r.gene_id].to_numpy(float) if r.gene_id in G.index else np.full(len(smp), np.nan)
        ry = resid(y, X); rx = resid(x, X)
        r20, n20 = pearson(ry, rx)
        y50 = np.where(e >= 50, ry, np.nan); r50, n50 = pearson(y50, rx)
        thr = np.nanmedian(e[e >= 20]) if (e >= 20).any() else np.nan
        yhi = np.where(e >= thr, ry, np.nan); rhi, nhi = pearson(yhi, rx)
        # partial given own coverage (rank-based residuals among measurable samples)
        m = ~np.isnan(ry) & ~np.isnan(rx) & ~np.isnan(e); rcov = np.nan
        if m.sum() >= a.n_min:
            cr = stats.rankdata(e[m]); yy = ry[m] - np.polyval(np.polyfit(cr, ry[m], 1), cr); xx = rx[m] - np.polyval(np.polyfit(cr, rx[m], 1), cr)
            rcov = stats.pearsonr(yy, xx)[0]
        rows.append({"cancer": c, "group": g, "cset": r.cset, "site_id": r.site_id, "gene_name": r.gene_name, "gene_id": r.gene_id,
                     "r_20": r20, "n_20": n20, "r_50": r50, "n_50": n50, "r_hicov": rhi, "n_hicov": nhi, "median_cov": float(thr), "r_partial_cov": rcov,
                     "rho_level_cov": r.rho_cov, "fdr_published": r.fdr})
R = pd.DataFrame(rows)
keep50 = (R.n_50 >= a.n_min) & (np.sign(R.r_50) == np.sign(R.r_20)) & (R.r_50.abs() >= 0.8 * R.r_20.abs())
keepcov = (np.sign(R.r_partial_cov) == np.sign(R.r_20)) & (R.r_partial_cov.abs() >= 0.8 * R.r_20.abs())
R["coverage_robust"] = np.where(R.n_50 >= a.n_min, keep50 & keepcov, keepcov)
R["note"] = np.where(R.n_50 < a.n_min, "r_50 not evaluable (n<10)", "")
R.to_csv(out / "cis_coverage_stratified.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print("tested candidate x group rows:", len(R), "coverage-robust:", int(R.coverage_robust.sum()))
print(R.groupby(["cset", "coverage_robust"]).size().to_string())
sig = R[R.fdr_published < 0.05]
print("\namong published FDR<0.05 edges:", len(sig), "coverage-robust:", int(sig.coverage_robust.sum()))
print(R[R.coverage_robust].sort_values("r_20", key=abs, ascending=False)[["cancer", "group", "gene_name", "site_id", "r_20", "r_50", "r_hicov", "r_partial_cov", "rho_level_cov", "median_cov"]].head(25).round(3).to_string(index=False))
